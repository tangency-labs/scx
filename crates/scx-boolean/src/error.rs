// Written for solidcorex. Apache-2.0.
//! [`BooleanError`]: why a Boolean did not finish, by [`ErrorKind`].
//!
//! No variant carries a solver status number. Each names the operand and the entity it
//! failed at: ids are per operand, so an id alone does not say which body it is in.

use core::fmt;

use scx_bodyq::BodyqError;
use scx_brep::{EdgeId, Entity, FaceId, Operand, RegionId, VertexId};
use scx_mass::{MassError, MassUnsupported};
use scx_num::budget::{Exhausted, Stopped};
use scx_num::error::ErrorKind;
use scx_ssi::SsiError;
use scx_surface::{SurfaceError, SurfaceKind};

use crate::given::Fact;
use crate::imprint_curves::{CutRefusal, CutUnsupported};
use crate::interference::{InterferenceRefusal, InterferenceUnsupported};
use crate::section::{SectionRefusal, SectionUnsupported};
use crate::split::{SplitRefusal, SplitUnsupported};
use crate::trim::TrimRefusal;
use crate::trim_dropped::{DroppedRefusal, DroppedUnsupported};

/// Why a Boolean did not finish.
///
/// `PartialEq` only: an [`SsiPair`](BooleanUnsupported::SsiPair) cause names a point.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum BooleanError {
    /// The operands are not ones a Boolean takes.
    Refused(BooleanRefusal),
    /// The operands are valid and this method cannot answer for them yet.
    Unsupported(BooleanUnsupported),
    /// The budget ran out.
    Exhausted {
        /// The budget's limit.
        limit: u64,
    },
    /// The stop flag was set.
    Cancelled,
    /// The method failed on valid operands: a bug.
    Defect(BooleanDefect),
}

/// Why the operands were refused. Each is checkable before the call.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum BooleanRefusal {
    /// Two vertices of one operand lie within coincidence of each other where the other
    /// operand meets them: the body breaks vertex clearance there (the 11-27 merged-points
    /// row, read per operand as 72 §12.4 row 4 rules). The lower id first.
    VerticesWithinCoincidence {
        /// The operand.
        operand: Operand,
        /// The two vertices.
        vertices: [VertexId; 2],
    },
    /// Two vertices of the other operand, farther apart than coincidence, were joined through
    /// a chain of contacts, and splitting the chain at them (PT62) would cut `at` of this
    /// operand twice within its coincidence: one vertex at two places, or two points of one
    /// edge or face within the reach of each other. A sliver no body holds.
    ChainCutTwice {
        /// The operand.
        operand: Operand,
        /// The entity.
        at: Entity,
    },
    /// A contact of a chain of the other operand's vertices (PT62) lies on face `at` of this
    /// operand, and every vertex of the chain is proved farther from `at`'s surface than
    /// their coincidence (the pin's incidence test, #20780): no vertex can hold the contact.
    ChainContactUnplaced {
        /// The operand.
        operand: Operand,
        /// The face.
        at: Entity,
    },
    /// Contacts within coincidence of each other chain into one merged point whose places
    /// (each contact's vertex, else the midpoint of its two members; tangent hits left out)
    /// spread farther apart than twice the largest coincidence among them: no one place holds
    /// them (Brett's 12-10 sub-resolution ruling, clause (f): components are taken once from
    /// the input positions, and a spread past a small multiple of the resolution is refused,
    /// not chained, PF2789). `at` names the two contacts farthest apart, each by its vertex,
    /// else its `a` member, with its operand.
    SpreadPastCoincidence {
        /// The two contacts' entities, each with its operand.
        at: [(Operand, Entity); 2],
    },
    /// Lens or strip collapses in a chain (PF2204, PF2672) would move one edge of the result
    /// farther in total than twice the coincidence of the edges it takes the place of (clause
    /// (f) of Brett's 12-10 sub-resolution ruling, PF2789): each collapse alone moves it by
    /// less than that coincidence, but the chain would carry its geometry to a place no
    /// entity within the resolution of where it started holds. `faces` are the operand faces
    /// (`a`'s, then `b`'s) of the collapse that would pass the cap.
    CollapsedPastResolution {
        /// `a`'s face, then `b`'s.
        faces: [FaceId; 2],
    },
    /// The operand was finished under another resolution than the operation's document:
    /// it belongs to another document (72 §12.4 row 4: one operation, one document).
    OtherDocument {
        /// The operand.
        operand: Operand,
    },
    /// A face of a planar Boolean's operand that is not a plane within the resolution of
    /// the operands' common plane.
    NotCoplanarSheet {
        /// The operand.
        operand: Operand,
        /// The face.
        face: FaceId,
    },
    /// A face of a planar Boolean's operand whose loops are not a region of the plane
    /// (they cross, touch, or leave a hole outside).
    BadProfile {
        /// The operand.
        operand: Operand,
        /// The face.
        face: FaceId,
    },
    /// The operands' faces `faces` (`a`'s, then `b`'s) meet tangentially within coincidence,
    /// yet their exact surfaces cross or stand apart there, and the operation makes the sliver
    /// between them solid with void on both sides: the result holds a solid thinner than the
    /// document's resolution, which no body of that resolution represents (two balls
    /// overlapping by 1e-6 under a 1e-5 resolution, intersected; or, along a tangent line, a
    /// tube bored 1e-6 from its wall, whose wall would close into an edge of four fins,
    /// `PF506`). Also a section of the faces proved off a crease edge it follows, which would
    /// stand beside the crease and bound with it a strip of the crease's face thinner than
    /// the resolution (the both-hands thread's end plane 1.37e-6 above the flanks' crease,
    /// `PF2954`). A finer document's resolution builds it (CO8, 74 §77).
    ThinnerThanResolution {
        /// `a`'s face, then `b`'s.
        faces: [FaceId; 2],
    },
    /// The result needs an edge no longer than the document's resolution allows: a solid whose thickness is the resolution within rounding (two
    /// blocks whose faces stand the resolution apart, the first less the second, `PF1574`),
    /// whose edges across it come out a hair under. No body of that resolution holds it; a
    /// finer document's resolution builds it.
    ShorterThanResolution,
    /// A piece of `operand`'s face `face` lies within coincidence of the other operand's
    /// face `against` at every point the classification tried across it, though stage 4
    /// did not find the two faces coincident: the wall or gap between them is thinner than
    /// the document's resolution over the piece, and no point of it can be placed in or
    /// out of the other operand (a cylinder bored to a wall at the resolution). A finer
    /// document's resolution places it (CO7, 74 CO7 as built).
    ThinWall {
        /// The operand whose face the piece is of.
        operand: Operand,
        /// The operand's face.
        face: FaceId,
        /// The other operand's face it lies within coincidence of.
        against: FaceId,
    },
    /// A tangent hit of `edge` with an edge of this operand that ends at `vertex`, `edge`
    /// already touching `vertex`, the piece between them within coincidence of `edge`, and
    /// the angle between the two edges proved nonzero neither at the vertex nor at the hit:
    /// both may be tangent, and the other edge does not part from the first past the hit (the
    /// two run along each other), so whether the hit is the vertex's own touch (one point) or
    /// a tangency of its own (two) is not decided (PF1229, PF1793).
    TouchUndecided {
        /// The operand of the vertex.
        operand: Operand,
        /// The vertex.
        vertex: VertexId,
        /// The other operand's edge.
        edge: EdgeId,
    },
    /// A [`merge`](crate::merge) of no operands: there are no cells to select.
    NoOperands,
    /// A [`merge`](crate::merge) of more operands than a [`Membership`](crate::Membership)
    /// holds (64).
    TooManyOperands {
        /// How many were given.
        count: usize,
    },
    /// A fact stated to [`boolean_given`](crate::boolean_given) is not so: the Boolean's
    /// own test of it disagrees, or it names an entity its operand does not have.
    FalseFact {
        /// The fact.
        fact: Fact,
    },
    /// Curves given to [`imprint_curves`](crate::imprint_curves) that cannot be imprinted on
    /// the face.
    Cut(CutRefusal),
    /// A section ([`section`](crate::section), [`face_section`](crate::face_section)) asked
    /// of a face the body does not have.
    Section(SectionRefusal),
    /// A [`split`](crate::split) of a body that is not solids, by a sheet that is not one or
    /// does not divide the body.
    Split(SplitRefusal),
    /// An [`interference`](crate::interference) refused.
    Interference(InterferenceRefusal),
    /// A [`trim`](crate::trim) of a sheet by a sheet that does not cut it, or with a point
    /// that picks no region for sure.
    Trim(TrimRefusal),
    /// Curves given to [`trim_by_dropped_curves`](crate::trim_by_dropped_curves) that cannot
    /// be dropped onto the body or bound nothing on it.
    Dropped(DroppedRefusal),
}

/// The stage that refused a NURBS or procedural face or edge
/// ([`BooleanUnsupported::Nurbs`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum NurbsSite {
    /// The point-in-face test of a face bounded by a NURBS edge.
    PointInFace,
    /// An edge's hits on a face's surface (the edge's or the surface's NURBS read).
    EdgeSurface,
    /// A point's foot on a face's surface (an inversion) that the surface did not answer.
    SurfaceFoot,
    /// A cut curve's image on a face's surface that the surface did not answer.
    CurveOnSurface,
    /// A new face's loops written over a NURBS edge.
    Imprint,
    /// A procedural face whose net cannot stand for it in the face-face stage.
    Traced,
    /// A cell's side read by a body query on the other operand.
    Classify,
    /// A point's foot on a curved NURBS edge that owes a proof.
    EdgeFoot,
    /// A kept region's side read by a body query in the trim.
    Trim,
    /// A search on a NURBS edge's curve (a foot, an inversion or a certificate) that failed.
    CurveSearch,
    /// A later stage's defect after a point was placed on a curved NURBS edge.
    AfterFoot,
    /// Work past a sampled range on a NURBS edge that ran out of budget.
    Ranged,
    /// A coincident piece on a net read round a cylinder (stage 4's `reading`) with a side
    /// that is no iso line of the cylinder: its image in the net's uv is curved, so it has
    /// no polygon there; or a coincident pair on such a net that cannot be walked where no
    /// lattice point lies inside both faces (PF2538), so the region is not placed.
    RoundOverlap,
    /// The strip between a section and a seam beside it (`seam_strip`): a surface's foot,
    /// box or normals over a ball about the section.
    SeamStrip,
}

impl NurbsSite {
    /// A word for the stage.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::PointInFace => "point in face",
            Self::EdgeSurface => "edge on surface",
            Self::SurfaceFoot => "surface foot",
            Self::CurveOnSurface => "curve on surface",
            Self::Imprint => "imprint",
            Self::Traced => "traced face",
            Self::Classify => "classify",
            Self::EdgeFoot => "edge foot",
            Self::Trim => "trim",
            Self::CurveSearch => "curve search",
            Self::AfterFoot => "after a foot",
            Self::Ranged => "past a sampled range",
            Self::RoundOverlap => "round overlap",
            Self::SeamStrip => "seam strip",
        }
    }
}

/// What this method does not answer yet.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum BooleanUnsupported {
    /// A stated [`Fact::TangentAlong`] or [`Fact::CrossesAlong`] of a kind stage 4 has no
    /// proof for (row AR-24, SD7): a support that is not a plane, or a face that is not a
    /// NURBS net whose end span across at the rim is a Bézier piece, of degree 2 or more
    /// across for a tangent contact (1 or more for a crossing).
    TangentFact {
        /// The fact.
        fact: Fact,
    },
    /// A NURBS or procedural face or edge where the operands meet that a stage cannot read
    /// yet: a procedural face in stage 4, a NURBS face or edge in the stages after it (BO23
    /// sends NURBS faces to the general intersector).
    Nurbs {
        /// The operand.
        operand: Operand,
        /// The face or edge.
        at: Entity,
        /// The stage that could not read it.
        site: NurbsSite,
    },
    /// A pair of analytic faces whose surfaces meet in a curve with no closed form here
    /// (72 §5.2, a quartic say): step 5's marcher answers it. The faces are `a`'s, then
    /// `b`'s, and so are the kinds.
    SsiPair {
        /// `a`'s face.
        a: FaceId,
        /// `b`'s face.
        b: FaceId,
        /// The two surfaces' kinds.
        kinds: [SurfaceKind; 2],
        /// Why the intersector did not answer, and where: one of its refusals (kind
        /// `Unsupported`), never its budget or stop, which are
        /// [`BooleanError::Exhausted`] and [`BooleanError::Cancelled`]
        /// ([`BooleanError::of_ssi`]).
        cause: SsiError,
    },
    /// A face whose new loops need a pcurve with no exact form here (a fitted one, say:
    /// two spheres' circle on either sphere): step 5's fitter writes it.
    Pcurve {
        /// The operand.
        operand: Operand,
        /// The face.
        face: FaceId,
    },
    /// A place the build or a query does not order (BO25 names them; the result's walls,
    /// laminas, pinches and touches inside a face are built):
    /// - two of the result's faces leaving an edge of three or more fins in one direction
    ///   (tangent along it) whose bends tie within their slack (BO22 orders the rest by
    ///   bend); or one with no direction there (no normal at the edge's midpoint);
    /// - a tangent line or circle that ends inside a kept face where the other side is kept
    ///   too (BO22: it would be lost, the face's trace drops it as a dangling cut);
    /// - a touch inside a face whose point the face's region test puts on a piece's
    ///   boundary rather than inside one piece;
    /// - a point classification of an operand that met an edge or vertex where more than
    ///   two regions meet (scx-bodyq's own `NonManifold`);
    /// - a built result with an edge of more than two fins, refused by [`manifold`] for a
    ///   caller that cannot take one (`BO31c`).
    ///
    /// [`manifold`]: crate::manifold
    NonManifold {
        /// The result's edge, or the operand's entity the classification met.
        at: Entity,
    },
    /// Kept stretches of an operand's wires, joined to each other, end at vertices of two
    /// different face shells of the result: the two shells would become one, which the
    /// result's shells do not record (PF1294; a wire at one face shell's vertex joins it).
    WireInFaceShell {
        /// The operand whose wires these are.
        operand: Operand,
        /// The result's shell the second join met.
        shell: scx_brep::ShellId,
    },
    /// A face of a horn torus that the other operand cuts: its pole is one vertex with a
    /// collapsed edge at each end of the face's `v` range (two lobes meeting), and the cut
    /// face's trace keeps one collapsed edge per vertex. The trace would need the vertex's
    /// star in two sheets of the face's uv.
    HornPole {
        /// The operand.
        operand: Operand,
        /// The face.
        face: FaceId,
    },
    /// A loop traced on a face whose turn in uv the certified signed area does not show
    /// (a sliver whose area is within its enclosures' width, a loop that does not close in
    /// uv): whether it is a piece's outer loop or a hole, which a sampled polygon would
    /// guess (research 80, EC2).
    LoopSense {
        /// The operand.
        operand: Operand,
        /// The face.
        face: FaceId,
    },
    /// An edge of a planar Boolean's operand that is not a line, a circle, an ellipse or a
    /// free-form (NURBS) edge read exactly as one line, arc or cubic (`edge_segment`).
    PlanarEdge {
        /// The operand.
        operand: Operand,
        /// The edge.
        edge: EdgeId,
    },
    /// A planar Boolean the certified arithmetic cannot settle: crossings closer than the
    /// resolution, a point on an operand's boundary the other's pieces do not name, or a
    /// result whose loops are no region (a hole touching its outer loop at a point).
    PlanarUndecided,
    /// A measured or stated bound that is no accuracy (NaN or infinite): no record can
    /// state it, and none is claimed exact in its place (PF1570).
    Unbounded,
    /// Curves given to [`imprint_curves`](crate::imprint_curves) that wait for the fitter or
    /// for crossings on curved faces.
    Cut(CutUnsupported),
    /// A section ([`section`](crate::section), [`face_section`](crate::face_section)) this
    /// method does not answer yet.
    Section(SectionUnsupported),
    /// A [`split`](crate::split) this method does not answer yet.
    Split(SplitUnsupported),
    /// An [`interference`](crate::interference) this method does not answer yet.
    Interference(InterferenceUnsupported),
    /// Two or more of the result's surfaces enclose each other in a way the shell
    /// placement does not decide: more than one outer surface with a cavity among them.
    Nesting,
    /// Faces that touch where an edge of one dips across the other by less than the
    /// coincidence, so close to a third surface that their section leaves the touch beside
    /// it, more than the coincidence from the touch's merged point but within it of the edge,
    /// where the edge's dip from the point to there is not proved within the coincidence of
    /// the face (proved, the point records the spread and the piece ends there, 60 §3.1).
    /// `a`'s face, then `b`'s.
    TouchSpread {
        /// The faces.
        faces: [FaceId; 2],
    },
    /// A section that passes a pole of one of its faces' surfaces (a sphere's, a cone's
    /// apex, a closed torus's) within the pole zone, the use's reach plus the edge's, but
    /// not through the pole's vertex: the body's check reads every point of a pcurve that
    /// near the pole as at the pole, so the section must end at a pole vertex there, and
    /// its pcurve could then leave its edge by up to the pass distance, more than its use's
    /// reach, which the Boolean does not raise (BO24). `a`'s face, then `b`'s.
    SectionBesidePole {
        /// The faces.
        faces: [FaceId; 2],
    },
    /// An open section whose two ends meet within the reach (a loop, as the pin joins a run
    /// whose end lies within `tol` of its start) that cannot be closed: its NURBS curve over
    /// its span could not be cut out and clamped (PF1741). Never read as two stubs and
    /// dropped. `a`'s face, then `b`'s.
    LoopNotClosed {
        /// The faces.
        faces: [FaceId; 2],
    },
    /// An edge from a pole vertex that lies within coincidence of the other operand's face
    /// (a merged point at the pole) and meets that face again beyond the pole zone, lying
    /// within coincidence of it between the two (BO32d): the edge runs along the face from
    /// the pole, a contact the stages read as two points with a section crossing between
    /// them, where it is a lying piece that ends at the pole. Building it needs that piece
    /// read as lying, through the pole's star. The operand and its edge.
    PoleEdgeAlong {
        /// The operand.
        operand: Operand,
        /// The edge.
        edge: EdgeId,
    },
    /// A mass query the build needs of the result that scx-mass does not answer yet: a
    /// shell's volume sign, which places it among the regions, beside a traced edge say
    /// (73 §27). The cause is scx-mass's own; its ids are the unfinished result's.
    Mass(MassUnsupported),
    /// Curves given to [`trim_by_dropped_curves`](crate::trim_by_dropped_curves) whose drop
    /// waits for a fitter or was not proved.
    Dropped(DroppedUnsupported),
}

/// The method's own failure on valid operands.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum BooleanDefect {
    /// A face of a finished operand with no box: it reaches infinity or cannot be enclosed.
    NoFaceBox {
        /// The operand.
        operand: Operand,
        /// The face.
        face: FaceId,
    },
    /// A face whose uv region has no box.
    NoUvBox {
        /// The operand.
        operand: Operand,
        /// The face.
        face: FaceId,
    },
    /// A surface refused an inversion or an intersection it should take.
    Surface {
        /// The operand.
        operand: Operand,
        /// The face.
        face: FaceId,
    },
    /// A face's boundary test could not place a uv point where an edge of the other
    /// operand meets it.
    UvUndecided {
        /// The operand.
        operand: Operand,
        /// The face.
        face: FaceId,
    },
    /// An edge of the other operand meets the face `Near` its boundary, yet no edge or
    /// vertex of the face lies within coincidence there: on a valid body the face's
    /// accuracy covers its boundary, so this is a bug in the boundary test or the hit.
    NearWithoutBoundary {
        /// The operand.
        operand: Operand,
        /// The face.
        face: FaceId,
    },
    /// A sub-span of an intersection curve or of a lying edge that no sample decides against
    /// the face: every sample stayed near its boundary with no edge of it within
    /// coincidence, after every refinement.
    UndecidedSpan {
        /// The operand.
        operand: Operand,
        /// The face.
        face: FaceId,
    },
    /// A kept piece of an intersection curve ends at no merged point: the faces' boundaries
    /// cross where stage 2 found no contact. `a`'s face, then `b`'s.
    LooseSection {
        /// The faces.
        faces: [FaceId; 2],
    },
    /// A kept piece of an edge lying on a face of the other operand ends at no merged point.
    LooseSpan {
        /// The edge's operand.
        operand: Operand,
        /// The edge.
        edge: EdgeId,
    },
    /// An edge the method reads is missing from its operand: a bug.
    NoEdge {
        /// The operand.
        operand: Operand,
        /// The edge.
        edge: EdgeId,
    },
    /// The imprint's walk around a cut face's half-edges found no next one, or came back
    /// to a half-edge it had left.
    Trace {
        /// The operand.
        operand: Operand,
        /// The face.
        face: FaceId,
    },
    /// The pcurve writer refused a loop the imprint traced on a face.
    Loops {
        /// The operand.
        operand: Operand,
        /// The face.
        face: FaceId,
    },
    /// A piece of an edge the imprint looked for (by parameter, or along the other
    /// operand's edge) is not there.
    Piece {
        /// The operand.
        operand: Operand,
        /// The edge.
        edge: EdgeId,
    },
    /// The draft refused an entity or a lineage record the imprint wrote, or lost one it
    /// read.
    Draft,
    /// One component of the imprinted faces (faces joined across edges where the operands
    /// do not meet) took two answers: two seeds disagree, or a coincident piece is joined
    /// to one that is not. The lowest face of the component.
    Seeds {
        /// The operand.
        operand: Operand,
        /// The draft's face.
        face: FaceId,
    },
    /// A face's piece the classification could not place against the other operand: no
    /// point inside it, or a point inside it on the other operand's boundary away from any
    /// face coincident with it.
    Classify {
        /// The operand.
        operand: Operand,
        /// The draft's face.
        face: FaceId,
    },
    /// A solid region of the built result whose certified volume is not above the cube of
    /// the resolution: faces and shells round no material (CO8's guard, 74 §77).
    NoVolume {
        /// The result's region.
        region: RegionId,
    },
    /// The selection left no material, but a vertex of an operand shows some remains: a
    /// vertex of `a` strictly outside `b` for a subtraction, one of either operand strictly
    /// inside the other for an intersection (PT63).
    EmptyRefuted {
        /// The operand vertex, `a`'s for a subtraction.
        at: VertexId,
    },
    /// The result's draft did not finish, or an edge of it bounds one face only: the
    /// classification or selection left it open.
    Build,
    /// A body query an [`interference`](crate::interference) reads failed on valid
    /// operands.
    Query(BodyqError),
    /// An [`interference`](crate::interference) lost what its search proved: no witness
    /// for a gap within the coincidence, or no box for a body it found overlapping.
    Interference,
}

impl BooleanError {
    /// This error from a merge's step whose tool (its operand 1) is the merge's `tool`: the
    /// tool's number is the merge's. Operand 0 stays: the merge of the operands before.
    pub(crate) fn at_step(mut self, tool: Operand) -> Self {
        let swap = |o: &mut Operand| {
            if o.raw() == 1 {
                *o = tool;
            }
        };
        match &mut self {
            Self::Refused(
                BooleanRefusal::VerticesWithinCoincidence { operand, .. }
                | BooleanRefusal::ChainCutTwice { operand, .. }
                | BooleanRefusal::ChainContactUnplaced { operand, .. }
                | BooleanRefusal::OtherDocument { operand }
                | BooleanRefusal::NotCoplanarSheet { operand, .. }
                | BooleanRefusal::BadProfile { operand, .. }
                | BooleanRefusal::ThinWall { operand, .. }
                | BooleanRefusal::TouchUndecided { operand, .. },
            )
            | Self::Unsupported(
                BooleanUnsupported::Nurbs { operand, .. }
                | BooleanUnsupported::Pcurve { operand, .. }
                | BooleanUnsupported::HornPole { operand, .. }
                | BooleanUnsupported::WireInFaceShell { operand, .. }
                | BooleanUnsupported::PoleEdgeAlong { operand, .. }
                | BooleanUnsupported::LoopSense { operand, .. }
                | BooleanUnsupported::PlanarEdge { operand, .. },
            )
            | Self::Defect(
                BooleanDefect::NoFaceBox { operand, .. }
                | BooleanDefect::NoUvBox { operand, .. }
                | BooleanDefect::Surface { operand, .. }
                | BooleanDefect::UvUndecided { operand, .. }
                | BooleanDefect::NearWithoutBoundary { operand, .. }
                | BooleanDefect::UndecidedSpan { operand, .. }
                | BooleanDefect::LooseSpan { operand, .. }
                | BooleanDefect::NoEdge { operand, .. }
                | BooleanDefect::Trace { operand, .. }
                | BooleanDefect::Loops { operand, .. }
                | BooleanDefect::Piece { operand, .. }
                | BooleanDefect::Seeds { operand, .. }
                | BooleanDefect::Classify { operand, .. },
            ) => swap(operand),
            Self::Refused(BooleanRefusal::SpreadPastCoincidence { at }) => {
                for (o, _) in at {
                    swap(o);
                }
            }
            _ => {}
        }
        self
    }

    /// The kind.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Refused(_) => ErrorKind::Refused,
            Self::Unsupported(_) => ErrorKind::Unsupported,
            Self::Exhausted { .. } => ErrorKind::Exhausted,
            Self::Cancelled => ErrorKind::Cancelled,
            Self::Defect(_) => ErrorKind::Defect,
        }
    }

    /// A stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Refused(BooleanRefusal::VerticesWithinCoincidence { .. }) => {
                "vertices_within_coincidence"
            }
            Self::Refused(BooleanRefusal::ChainCutTwice { .. }) => "chain_cut_twice",
            Self::Refused(BooleanRefusal::TouchUndecided { .. }) => "touch_undecided",
            Self::Refused(BooleanRefusal::ChainContactUnplaced { .. }) => "chain_contact_unplaced",
            Self::Refused(BooleanRefusal::SpreadPastCoincidence { .. }) => {
                "spread_past_coincidence"
            }
            Self::Refused(BooleanRefusal::CollapsedPastResolution { .. }) => {
                "collapsed_past_resolution"
            }
            Self::Refused(BooleanRefusal::OtherDocument { .. }) => "other_document",
            Self::Refused(BooleanRefusal::NotCoplanarSheet { .. }) => "not_coplanar_sheet",
            Self::Refused(BooleanRefusal::BadProfile { .. }) => "bad_profile",
            Self::Unsupported(BooleanUnsupported::PlanarEdge { .. }) => "planar_edge",
            Self::Unsupported(BooleanUnsupported::PlanarUndecided) => "planar_undecided",
            Self::Unsupported(BooleanUnsupported::Unbounded) => "unbounded",
            Self::Unsupported(BooleanUnsupported::TangentFact { .. }) => "tangent_fact",
            Self::Refused(BooleanRefusal::FalseFact { .. }) => "false_fact",
            Self::Refused(BooleanRefusal::ThinnerThanResolution { .. }) => {
                "thinner_than_resolution"
            }
            Self::Refused(BooleanRefusal::ThinWall { .. }) => "thin_wall",
            Self::Refused(BooleanRefusal::ShorterThanResolution) => "shorter_than_resolution",
            Self::Refused(BooleanRefusal::NoOperands) => "no_operands",
            Self::Refused(BooleanRefusal::TooManyOperands { .. }) => "too_many_operands",
            Self::Refused(BooleanRefusal::Cut(_)) => "cut_refused",
            Self::Unsupported(BooleanUnsupported::Cut(_)) => "cut_unsupported",
            Self::Refused(BooleanRefusal::Section(_)) => "section_refused",
            Self::Unsupported(BooleanUnsupported::Section(_)) => "section_unsupported",
            Self::Refused(BooleanRefusal::Split(_)) => "split_refused",
            Self::Unsupported(BooleanUnsupported::Split(_)) => "split_unsupported",
            Self::Refused(BooleanRefusal::Interference(_)) => "interference_refused",
            Self::Refused(BooleanRefusal::Trim(_)) => "trim_refused",
            Self::Refused(BooleanRefusal::Dropped(_)) => "dropped_refused",
            Self::Unsupported(BooleanUnsupported::Dropped(_)) => "dropped_unsupported",
            Self::Unsupported(BooleanUnsupported::Interference(_)) => "interference_unsupported",
            Self::Unsupported(BooleanUnsupported::Nurbs { .. }) => "nurbs",
            Self::Unsupported(BooleanUnsupported::SsiPair { .. }) => "ssi_pair",
            Self::Unsupported(BooleanUnsupported::NonManifold { .. }) => "non_manifold",
            Self::Unsupported(BooleanUnsupported::Nesting) => "nesting",
            Self::Unsupported(BooleanUnsupported::TouchSpread { .. }) => "touch_spread",
            Self::Unsupported(BooleanUnsupported::SectionBesidePole { .. }) => {
                "section_beside_pole"
            }
            Self::Unsupported(BooleanUnsupported::LoopNotClosed { .. }) => "loop_not_closed",
            Self::Unsupported(BooleanUnsupported::Mass(_)) => "mass_unsupported",
            Self::Unsupported(BooleanUnsupported::Pcurve { .. }) => "no_exact_pcurve",
            Self::Unsupported(BooleanUnsupported::HornPole { .. }) => "horn_pole",
            Self::Unsupported(BooleanUnsupported::WireInFaceShell { .. }) => "wire_in_face_shell",
            Self::Unsupported(BooleanUnsupported::PoleEdgeAlong { .. }) => "pole_edge_along",
            Self::Unsupported(BooleanUnsupported::LoopSense { .. }) => "loop_sense",
            Self::Exhausted { .. } => "exhausted",
            Self::Cancelled => "cancelled",
            Self::Defect(BooleanDefect::NoFaceBox { .. }) => "no_face_box",
            Self::Defect(BooleanDefect::NoUvBox { .. }) => "no_uv_box",
            Self::Defect(BooleanDefect::Surface { .. }) => "surface",
            Self::Defect(BooleanDefect::UvUndecided { .. }) => "uv_undecided",
            Self::Defect(BooleanDefect::NearWithoutBoundary { .. }) => "near_without_boundary",
            Self::Defect(BooleanDefect::UndecidedSpan { .. }) => "undecided_span",
            Self::Defect(BooleanDefect::LooseSection { .. }) => "loose_section",
            Self::Defect(BooleanDefect::LooseSpan { .. }) => "loose_span",
            Self::Defect(BooleanDefect::NoEdge { .. }) => "no_edge",
            Self::Defect(BooleanDefect::Trace { .. }) => "imprint_trace",
            Self::Defect(BooleanDefect::Loops { .. }) => "imprint_loops",
            Self::Defect(BooleanDefect::Piece { .. }) => "imprint_piece",
            Self::Defect(BooleanDefect::Draft) => "imprint_draft",
            Self::Defect(BooleanDefect::Seeds { .. }) => "classify_seeds",
            Self::Defect(BooleanDefect::Classify { .. }) => "classify_point",
            Self::Defect(BooleanDefect::NoVolume { .. }) => "no_volume",
            Self::Defect(BooleanDefect::EmptyRefuted { .. }) => "empty_refuted",
            Self::Defect(BooleanDefect::Build) => "build",
            Self::Defect(BooleanDefect::Query(_)) => "query",
            Self::Defect(BooleanDefect::Interference) => "interference",
        }
    }

    /// The error a surface's inversion or intersection gave at `face` of `operand`.
    pub(crate) const fn of_surface(
        e: SurfaceError,
        operand: Operand,
        face: FaceId,
        site: NurbsSite,
    ) -> Self {
        match e {
            SurfaceError::Exhausted(x) => Self::of_budget(x),
            SurfaceError::Stopped => Self::Cancelled,
            SurfaceError::NurbsIntersection | SurfaceError::Undecided { .. } => {
                Self::Unsupported(BooleanUnsupported::Nurbs {
                    operand,
                    at: Entity::Face(face),
                    site,
                })
            }
            _ => Self::Defect(BooleanDefect::Surface { operand, face }),
        }
    }

    /// The error the intersector gave for faces `a` and `b`, of these kinds: its budget
    /// and stop as the Boolean's own, a refusal as [`BooleanUnsupported::SsiPair`] with it
    /// as the cause.
    pub(crate) const fn of_ssi(
        cause: SsiError,
        a: FaceId,
        b: FaceId,
        kinds: [SurfaceKind; 2],
    ) -> Self {
        match cause {
            SsiError::Budget(e) => Self::of_budget(e),
            SsiError::Stopped => Self::Cancelled,
            _ => Self::Unsupported(BooleanUnsupported::SsiPair { a, b, kinds, cause }),
        }
    }

    /// The budget's exhaustion.
    pub(crate) const fn of_budget(e: Exhausted) -> Self {
        Self::Exhausted { limit: e.limit }
    }
}

impl From<Exhausted> for BooleanError {
    fn from(e: Exhausted) -> Self {
        Self::of_budget(e)
    }
}

impl From<Stopped> for BooleanError {
    fn from(_: Stopped) -> Self {
        Self::Cancelled
    }
}

impl fmt::Display for BooleanError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match *self {
            Self::Refused(BooleanRefusal::VerticesWithinCoincidence {
                operand,
                vertices: [v, w],
            }) => write!(f, "{operand}: {v} and {w} lie within coincidence"),
            Self::Refused(BooleanRefusal::ChainCutTwice { operand, at }) => {
                write!(f, "{operand}: {at}: cut twice within coincidence by a split chain")
            }
            Self::Refused(BooleanRefusal::TouchUndecided {
                operand,
                vertex,
                edge,
            }) => write!(
                f,
                "{operand}: {vertex}: a tangent hit of the other operand's {edge} beside it is not decided as its touch or apart"
            ),
            Self::Refused(BooleanRefusal::ChainContactUnplaced { operand, at }) => {
                write!(f, "{operand}: {at}: no vertex of a split chain lies on its surface")
            }
            Self::Refused(BooleanRefusal::SpreadPastCoincidence {
                at: [(o, x), (p, y)],
            }) => write!(
                f,
                "{o}: {x} and {p}: {y} are one merged point only through a chain spread past twice their coincidence"
            ),
            Self::Refused(BooleanRefusal::CollapsedPastResolution { faces: [fa, fb] }) => write!(
                f,
                "{fa} and {fb}: chained collapses would move an edge past twice its coincidence"
            ),
            Self::Refused(BooleanRefusal::OtherDocument { operand }) => {
                write!(f, "{operand}: finished under another document's resolution")
            }
            Self::Refused(BooleanRefusal::NotCoplanarSheet { operand, face }) => {
                write!(f, "{operand}: {face}: not a plane in the operands' plane")
            }
            Self::Refused(BooleanRefusal::BadProfile { operand, face }) => {
                write!(f, "{operand}: {face}: its loops are not a planar region")
            }
            Self::Unsupported(BooleanUnsupported::PlanarEdge { operand, edge }) => {
                write!(f, "{operand}: {edge}: not read exactly as a line, an arc, an ellipse arc or a cubic")
            }
            Self::Unsupported(BooleanUnsupported::PlanarUndecided) => {
                f.write_str("the planar Boolean's crossings or result cannot be settled")
            }
            Self::Unsupported(BooleanUnsupported::Unbounded) => {
                f.write_str("a measured or stated bound is not finite: no accuracy records it")
            }
            Self::Refused(BooleanRefusal::ThinnerThanResolution { faces: [fa, fb] }) => write!(
                f,
                "{fa} and {fb} meet within the resolution and the result is the solid between them, thinner than it"
            ),
            Self::Refused(BooleanRefusal::ThinWall {
                operand,
                face,
                against,
            }) => write!(
                f,
                "{operand}: {face} lies within the resolution of the other operand's {against} across it: a wall thinner than the resolution"
            ),
            Self::Refused(BooleanRefusal::ShorterThanResolution) => {
                f.write_str("the result needs an edge shorter than the resolution allows")
            }
            Self::Refused(BooleanRefusal::NoOperands) => f.write_str("no operands to merge"),
            Self::Refused(BooleanRefusal::TooManyOperands { count }) => {
                write!(f, "{count} operands: a merge takes at most 64")
            }
            Self::Refused(BooleanRefusal::FalseFact { fact }) => {
                write!(f, "the stated {fact} is not so")
            }
            Self::Unsupported(BooleanUnsupported::TangentFact { fact }) => {
                write!(f, "the stated {fact} has no proof for its surfaces")
            }
            Self::Refused(BooleanRefusal::Cut(c)) => match c {
                CutRefusal::NoCurves => f.write_str("no curve to imprint"),
                CutRefusal::NoFace(face) => write!(f, "{face} is not a face of the body"),
                CutRefusal::OffFace(i) => write!(f, "curve {i} does not lie on the face"),
                CutRefusal::Misses(i) => write!(f, "curve {i} cuts nothing of the face"),
                CutRefusal::Overlap([i, j]) => write!(f, "curves {i} and {j} share a stretch"),
                CutRefusal::Dangles(i) => {
                    write!(f, "curve {i} has an end inside the face that meets nothing")
                }
            },
            Self::Unsupported(BooleanUnsupported::Cut(c)) => match c {
                CutUnsupported::Surface(face) => write!(f, "{face} is procedural"),
                CutUnsupported::Curve(i) => write!(f, "curve {i} is not read on this face"),
                CutUnsupported::Pcurve(i) => {
                    write!(f, "curve {i} has no pcurve in one piece on the face")
                }
                CutUnsupported::Undecided(i) => {
                    write!(f, "where curve {i} meets the face is not decided")
                }
            },
            Self::Refused(BooleanRefusal::Section(SectionRefusal::NoFace(face))) => {
                write!(f, "{face} is not a face of the body")
            }
            Self::Unsupported(BooleanUnsupported::Section(c)) => match c {
                SectionUnsupported::Surface(kind) => {
                    write!(f, "a section by a {kind} is not answered yet")
                }
                SectionUnsupported::Wire => f.write_str("a wire body's section is not answered"),
                SectionUnsupported::Mixed => f.write_str(
                    "a sheet face of a body of solids and sheets lies in the plane and the stitch cannot join it to the solids' section",
                ),
                SectionUnsupported::SheetRegions => {
                    f.write_str("a sheet's section is a wire: it bounds no regions")
                }
            },
            Self::Refused(BooleanRefusal::Split(c)) => match c {
                SplitRefusal::NotSolid => f.write_str("the body to split is not solids"),
                SplitRefusal::NotSheet => f.write_str("the splitting sheet is not a sheet"),
                SplitRefusal::NoFace(face) => write!(f, "{face} is not a face of the sheet"),
                SplitRefusal::Unoriented(face) => {
                    write!(f, "{face} cannot be turned to agree with the facing face")
                }
                SplitRefusal::DoesNotDivide => f.write_str("the sheet does not divide the body"),
                SplitRefusal::NoFaces => f.write_str("no face to split was asked"),
                SplitRefusal::NoTools => f.write_str("no tool to split faces with was given"),
                SplitRefusal::NotBodyFace(face) => write!(f, "{face} is not a face of the body"),
                SplitRefusal::FaceTwice(face) => write!(f, "{face} is asked twice"),
                SplitRefusal::ToolStopsShort { tool, face } => write!(
                    f,
                    "no face is split, and tool {tool} ends inside {face}"
                ),
                SplitRefusal::ToolsOverlap { tools: [p, q], face } => {
                    write!(f, "tools {p} and {q} cut {face} along part of one stretch")
                }
            },
            Self::Unsupported(BooleanUnsupported::Split(c)) => match c {
                SplitUnsupported::Surface(kind) => {
                    write!(f, "a split by a {kind} is not answered yet")
                }
                SplitUnsupported::Crossing { tools: [p, q], face } => write!(
                    f,
                    "tools {p} and {q} may cross on {face}, where crossings are not computed yet"
                ),
            },
            Self::Refused(BooleanRefusal::Interference(c)) => match c {
                InterferenceRefusal::NotSolid(operand) => {
                    write!(f, "{operand}: no solid region to interfere")
                }
            },
            Self::Refused(BooleanRefusal::Trim(c)) => match c {
                TrimRefusal::NotSheet(operand) => write!(f, "{operand}: not a sheet"),
                TrimRefusal::NoPicks => f.write_str("no point to keep a region by"),
                TrimRefusal::NotFinite(i) => write!(f, "point {i} is not finite"),
                TrimRefusal::DoesNotCut => f.write_str("the tool does not cut the sheet"),
                TrimRefusal::AmbiguousPick(i) => write!(
                    f,
                    "point {i} is as near one region as another: pick inside the region to keep"
                ),
            },
            Self::Refused(BooleanRefusal::Dropped(c)) => match c {
                DroppedRefusal::NoChains => f.write_str("no chain of curves to drop"),
                DroppedRefusal::EmptyChain(i) => write!(f, "chain {i} has no curve"),
                DroppedRefusal::Unbounded(s) => write!(
                    f,
                    "chain {} curve {}: a line to drop needs an interval",
                    s.chain, s.curve
                ),
                DroppedRefusal::LandsNowhere(s) => write!(
                    f,
                    "chain {} curve {} comes near no face of the body",
                    s.chain, s.curve
                ),
                DroppedRefusal::DoesNotCut(i) => {
                    write!(f, "chain {i} bounds nothing on any face of the body")
                }
                DroppedRefusal::Overlap([p, q]) => write!(
                    f,
                    "chain {} curve {} and chain {} curve {} share a stretch",
                    p.chain, p.curve, q.chain, q.curve
                ),
                DroppedRefusal::OnAxis(s) => write!(
                    f,
                    "chain {} curve {} lies on the axis of a face's surface",
                    s.chain, s.curve
                ),
                DroppedRefusal::Unrepresentable(s) => write!(
                    f,
                    "chain {} curve {}: its drop is not representable",
                    s.chain, s.curve
                ),
            },
            Self::Unsupported(BooleanUnsupported::Dropped(c)) => match c {
                DroppedUnsupported::NeedsFitter {
                    source,
                    face,
                    curve,
                    surface,
                } => write!(
                    f,
                    "chain {} curve {} dropped onto {face} ({surface}): a {curve} has no closed drop",
                    source.chain, source.curve
                ),
                DroppedUnsupported::Unproven {
                    source,
                    face,
                    bound,
                } => write!(
                    f,
                    "chain {} curve {} dropped onto {face}: the fitted drop is not proved within \
                     the approximation tolerance (bound {bound} mm)",
                    source.chain, source.curve
                ),
            },
            Self::Unsupported(BooleanUnsupported::Interference(c)) => match c {
                InterferenceUnsupported::AtCoincidence { gap } => write!(
                    f,
                    "the gap [{}, {}] mm is the coincidence to within the floating point",
                    gap.lower(),
                    gap.upper()
                ),
                InterferenceUnsupported::Unsettled { a, b, why } => write!(
                    f,
                    "operand 0 {a} and operand 1 {b} may lie flush and it is not settled: {why}"
                ),
                InterferenceUnsupported::Query(u) => write!(f, "{}", BodyqError::Unsupported(u)),
            },
            Self::Unsupported(BooleanUnsupported::Nurbs { operand, at, site }) => {
                let site = site.name();
                write!(f, "{operand}: {at}: NURBS geometry is not intersected yet ({site})")
            }
            Self::Unsupported(BooleanUnsupported::SsiPair {
                a,
                b,
                kinds: [ka, kb],
                cause,
            }) => write!(
                f,
                "operand 0 {a} ({ka}) and operand 1 {b} ({kb}) meet in no closed form yet: {cause}"
            ),
            Self::Unsupported(BooleanUnsupported::Pcurve { operand, face }) => {
                write!(f, "{operand}: {face}: a new loop needs a fitted pcurve")
            }
            Self::Unsupported(BooleanUnsupported::NonManifold { at }) => {
                write!(f, "{at}: a non-manifold result is not built yet")
            }
            Self::Unsupported(BooleanUnsupported::WireInFaceShell { operand, shell }) => write!(
                f,
                "{operand}: wires join {shell} to another face shell"
            ),
            Self::Unsupported(BooleanUnsupported::HornPole { operand, face }) => write!(
                f,
                "{operand}: {face}: a horn torus's face cut across its pole is not built yet"
            ),
            Self::Unsupported(BooleanUnsupported::PoleEdgeAlong { operand, edge }) => write!(
                f,
                "{operand}: {edge}: an edge running from a pole along the other face within coincidence is not built yet"
            ),
            Self::Unsupported(BooleanUnsupported::LoopSense { operand, face }) => write!(
                f,
                "{operand}: {face}: a traced loop's turn in uv does not show in its certified area"
            ),
            Self::Unsupported(BooleanUnsupported::Nesting) => {
                f.write_str("the result's surfaces nest in a way not placed yet")
            }
            Self::Unsupported(BooleanUnsupported::TouchSpread { faces: [a, b] }) => write!(
                f,
                "operand 0 {a} and operand 1 {b}: a touch spread over more than the coincidence is not built yet"
            ),
            Self::Unsupported(BooleanUnsupported::SectionBesidePole { faces: [a, b] }) => write!(
                f,
                "operand 0 {a} and operand 1 {b}: a section passing a pole within the pole zone, not through it, is not built yet"
            ),
            Self::Unsupported(BooleanUnsupported::LoopNotClosed { faces: [a, b] }) => write!(
                f,
                "operand 0 {a} and operand 1 {b}: a section whose ends meet could not be closed as a loop"
            ),
            Self::Unsupported(BooleanUnsupported::Mass(cause)) => write!(
                f,
                "the result's mass query is not answered yet: {}",
                MassError::Unsupported(cause)
            ),
            Self::Exhausted { limit } => write!(f, "the budget of {limit} ran out"),
            Self::Cancelled => f.write_str("stopped"),
            Self::Defect(BooleanDefect::NoFaceBox { operand, face }) => {
                write!(f, "{operand}: {face}: no box")
            }
            Self::Defect(BooleanDefect::NoUvBox { operand, face }) => {
                write!(f, "{operand}: {face}: no uv box")
            }
            Self::Defect(BooleanDefect::Surface { operand, face }) => {
                write!(f, "{operand}: {face}: the surface refused a query")
            }
            Self::Defect(BooleanDefect::UvUndecided { operand, face }) => {
                write!(
                    f,
                    "{operand}: {face}: the boundary test could not place a hit"
                )
            }
            Self::Defect(BooleanDefect::NearWithoutBoundary { operand, face }) => {
                write!(
                    f,
                    "{operand}: {face}: a hit near the boundary with no edge there"
                )
            }
            Self::Defect(BooleanDefect::UndecidedSpan { operand, face }) => {
                write!(
                    f,
                    "{operand}: {face}: no sample decides a span near the boundary"
                )
            }
            Self::Defect(BooleanDefect::LooseSection { faces: [a, b] }) => {
                write!(f, "a section of {a} and {b} ends at no merged point")
            }
            Self::Defect(BooleanDefect::LooseSpan { operand, edge }) => {
                write!(
                    f,
                    "{operand}: {edge}: a lying piece ends at no merged point"
                )
            }
            Self::Defect(BooleanDefect::NoEdge { operand, edge }) => {
                write!(f, "{operand}: {edge}: missing")
            }
            Self::Defect(BooleanDefect::Trace { operand, face }) => {
                write!(f, "{operand}: {face}: the imprint's walk lost its way")
            }
            Self::Defect(BooleanDefect::Loops { operand, face }) => {
                write!(
                    f,
                    "{operand}: {face}: the pcurve writer refused a traced loop"
                )
            }
            Self::Defect(BooleanDefect::Piece { operand, edge }) => {
                write!(f, "{operand}: {edge}: a piece the imprint needs is missing")
            }
            Self::Defect(BooleanDefect::Draft) => {
                f.write_str("the draft refused or lost an entity the imprint wrote")
            }
            Self::Defect(BooleanDefect::Seeds { operand, face }) => {
                write!(f, "{operand}: {face}: a component took two answers")
            }
            Self::Defect(BooleanDefect::Classify { operand, face }) => {
                write!(f, "{operand}: {face}: a piece could not be placed")
            }
            Self::Defect(BooleanDefect::NoVolume { region }) => {
                write!(f, "the result's {region} encloses no volume above the resolution's cube")
            }
            Self::Defect(BooleanDefect::EmptyRefuted { at }) => {
                write!(f, "the result is empty but {at} shows material remains")
            }
            Self::Defect(BooleanDefect::Build) => f.write_str("the result's draft did not close"),
            Self::Defect(BooleanDefect::Query(e)) => write!(f, "a body query failed: {e}"),
            Self::Defect(BooleanDefect::Interference) => {
                f.write_str("the interference lost a witness or box its search proved")
            }
        }
    }
}

impl core::error::Error for BooleanError {}
