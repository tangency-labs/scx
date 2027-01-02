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
use scx_num::units::Length;
use scx_num::vector3d::Point3;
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
    /// `PF2954`). Also where the result cannot be established to be as thick as the resolution there: a
    /// plate that ends exactly the resolution past a strip's edge, or a region beside a strip that
    /// another face may cut short (`PF11324`). A finer document's resolution builds it (CO8, 74 §77).
    ThinnerThanResolution {
        /// `a`'s face, then `b`'s.
        faces: [FaceId; 2],
    },
    /// The result needs an edge no longer than the document's resolution allows: a solid whose thickness is the resolution within rounding (two
    /// blocks whose faces stand the resolution apart, the first less the second, `PF1574`),
    /// whose edges across it come out a hair under; or a slim cone's tip past a face by more
    /// than the resolution, whose section by the face lies within it of the cone's own seam, or
    /// within half of it of the cone's axis (PF8957). No body of that resolution holds it; a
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
    /// A new face's loops over a NURBS edge, lost by the walk or refused by the pcurve writer:
    /// the defect, held here.
    Imprint(BooleanDefect),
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
    /// A later stage's defect, held here, after a point was placed on a curved NURBS edge.
    AfterFoot(BooleanDefect),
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
            Self::Imprint(_) => "imprint",
            Self::Traced => "traced face",
            Self::Classify => "classify",
            Self::EdgeFoot => "edge foot",
            Self::Trim => "trim",
            Self::CurveSearch => "curve search",
            Self::AfterFoot(_) => "after a foot",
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
    /// A stated [`Fact::TangentAlong`] or [`Fact::CrossesAlong`] stage 4 does not prove
    /// (row AR-24, SD7): a support that is not a plane, a face that is not a NURBS net whose
    /// end span across at the rim is a Bézier piece, of degree 2 or more across for a
    /// tangent contact (1 or more for a crossing), or a net whose rows off the plane are not
    /// strictly on one side, or whose strip off the rim is past the bar. None of these
    /// refutes the fact (PF2753).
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
    /// A wire edge is longer than its closed curve's period, and the other operand crosses it, or
    /// bounds a part of it, at a place it passes more than once: cut there, its passes would be
    /// edges lying on each other, which no valid body holds (PF7263).
    WireTurns {
        /// The wire's operand.
        operand: Operand,
        /// The wire edge.
        edge: EdgeId,
    },
    /// Two pieces of one operand, solids or whole sheets, touch and share nothing there, and the boxes
    /// of both meet the other operand's. Such an operand is taken a piece at a time; not yet in a cut,
    /// an intersection or a split where a piece stands in a hollow of another, nor in a union with
    /// sheets.
    TouchingPieces {
        /// The operand.
        operand: Operand,
        /// A face of each piece, not always the ones that touch.
        faces: [FaceId; 2],
        /// The internal error the operation ended in with the operand taken whole, which may have
        /// another reason; `None` where a piece could not be put into the space it stands in.
        cause: Option<BooleanDefect>,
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
    /// PF6219: a sphere's pole between two faces of the other operand, on its either side,
    /// more than the reach apart but nearer to one of them than half the resolution, or not
    /// proved farther (a wall square to no axis): the rim on that face passes the pole nearer
    /// than pcurves are written to, so it has none of its own beside it. The pole's operand
    /// and the pole.
    PoleBetweenFaces {
        /// The operand.
        operand: Operand,
        /// The pole.
        vertex: VertexId,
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
    /// The operands touch at a point where the result keeps both, and the point is not proved
    /// one both boundaries can share (PF7363): what touches does not surely leave the other's
    /// face there, or the face's kept pieces do not surely hold it inside one of them. Built
    /// as they are, two parts of the result would meet at a point neither holds.
    TouchUnshared {
        /// `a`'s entity at the touch, then `b`'s.
        on: [Entity; 2],
        /// The point.
        at: Point3,
    },
    /// A trim's or a sheet split's tool stays near the target beside a line they share, and
    /// neither that it goes past the target by more than their coincidence nor that it does
    /// not is proved, so the line is neither a cut nor a touch for sure (PF6582). The
    /// target's face, then the tool's, and the middle of that line.
    TouchDepth {
        /// The faces.
        faces: [FaceId; 2],
        /// A point of the line.
        at: Point3,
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
    /// A crossing of two faces of solids that neither can be split along (PF8419): on each it has
    /// an end no other crossing or edge reaches. It goes on past that end, so a piece or a join of
    /// it was missed. Never dropped, which would leave both faces whole and read each as wholly in
    /// or out of the other solid. `a`'s face, then `b`'s.
    OpenSection {
        /// The faces.
        faces: [FaceId; 2],
    },
    /// A difference whose result has an edge known too loosely (PF12521): to a thousand times the resolution or more,
    /// which the full check finds faulty, or so that it may run along another edge of its faces, read at a few
    /// places. Asked only where a crossing within the resolution of a corner was left out. It is no fault of the
    /// operands.
    EdgeTooLoose {
        /// The middle of the edge.
        at: Point3,
        /// What the edge is recorded to.
        accuracy: Length,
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
        /// The writer's reason, by its stable name ([`scx_brep::PcurveWriteError::name`]).
        cause: &'static str,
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
    /// The search for how far a draft edge stands off a face it was written on failed inside.
    EdgeGap {
        /// The draft's edge.
        edge: EdgeId,
        /// The search's own reason.
        cause: &'static str,
    },
    /// One component of the imprinted faces (faces joined across edges where the operands
    /// do not meet) took two answers: two seeds disagree, or a coincident piece is joined
    /// to one that is not. The lowest face of the component, by the operand's face it was cut
    /// from (`PF3597`).
    Seeds {
        /// The operand.
        operand: Operand,
        /// The operand's face.
        face: FaceId,
    },
    /// A face's piece the classification could not place against the other operand: no
    /// point inside it, or a point inside it on the other operand's boundary away from any
    /// face coincident with it. The piece, by the operand's face it was cut from (`PF3597`).
    Classify {
        /// The operand.
        operand: Operand,
        /// The operand's face.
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
                | BooleanUnsupported::PoleBetweenFaces { operand, .. }
                | BooleanUnsupported::WireTurns { operand, .. }
                | BooleanUnsupported::TouchingPieces { operand, .. }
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

    /// The operands' entities this error names, each with the operand whose body holds it, in
    /// [`loci`](scx_brep::Located::loci)'s order (row `PF5779`: a viewer marks them on the
    /// operand drawn). Ids are per operand, so [`loci`](scx_brep::Located::loci) alone does
    /// not say which body an entity is in; this does, wherever the variant does: an
    /// `operand` field, `a`'s then `b`'s for a pair of faces (operands 0 and 1), the other
    /// operand for the face or edge a variant names as the other's.
    ///
    /// Only for an error of a Boolean of the caller's two operands, operand 0 `a` and 1 `b`
    /// ([`crate::boolean_marked`] says which errors are): a step's error ([`Self::at_step`],
    /// a union taken a part at a time) names ids of bodies built on the way (t2 1218zzHC).
    ///
    /// Left out: entities no operand holds (a result's edge, shell or region), those whose
    /// variant does not say which operand holds them ([`BooleanUnsupported::NonManifold`],
    /// [`BooleanDefect::EmptyRefuted`]), and those of the errors of other operations this
    /// one carries (imprint, section, split, interference, trim, dropped curves, mass,
    /// queries).
    #[must_use]
    pub(crate) fn operand_entities(&self) -> Vec<(Operand, Entity)> {
        let (a, b) = (Operand::from_raw(0), Operand::from_raw(1));
        let other = |o: Operand| if o == a { b } else { a };
        let pair = |f: [FaceId; 2]| vec![(a, f[0].into()), (b, f[1].into())];
        match self {
            Self::Refused(r) => match r {
                BooleanRefusal::VerticesWithinCoincidence { operand, vertices } => {
                    vertices.iter().map(|v| (*operand, (*v).into())).collect()
                }
                BooleanRefusal::ChainCutTwice { operand, at }
                | BooleanRefusal::ChainContactUnplaced { operand, at } => vec![(*operand, *at)],
                BooleanRefusal::SpreadPastCoincidence { at } => at.to_vec(),
                BooleanRefusal::CollapsedPastResolution { faces }
                | BooleanRefusal::ThinnerThanResolution { faces } => pair(*faces),
                BooleanRefusal::NotCoplanarSheet { operand, face }
                | BooleanRefusal::BadProfile { operand, face } => vec![(*operand, (*face).into())],
                BooleanRefusal::ThinWall {
                    operand,
                    face,
                    against,
                } => vec![
                    (*operand, (*face).into()),
                    (other(*operand), (*against).into()),
                ],
                BooleanRefusal::TouchUndecided {
                    operand,
                    vertex,
                    edge,
                } => vec![
                    (*operand, (*vertex).into()),
                    (other(*operand), (*edge).into()),
                ],
                BooleanRefusal::FalseFact { fact } => fact_entities(fact),
                BooleanRefusal::OtherDocument { .. }
                | BooleanRefusal::ShorterThanResolution
                | BooleanRefusal::NoOperands
                | BooleanRefusal::TooManyOperands { .. }
                | BooleanRefusal::Cut(_)
                | BooleanRefusal::Section(_)
                | BooleanRefusal::Split(_)
                | BooleanRefusal::Interference(_)
                | BooleanRefusal::Trim(_)
                | BooleanRefusal::Dropped(_) => Vec::new(),
            },
            Self::Unsupported(u) => match u {
                BooleanUnsupported::TangentFact { fact } => fact_entities(fact),
                BooleanUnsupported::Nurbs { operand, at, .. } => vec![(*operand, *at)],
                BooleanUnsupported::SsiPair { a: fa, b: fb, .. } => pair([*fa, *fb]),
                BooleanUnsupported::Pcurve { operand, face, .. }
                | BooleanUnsupported::HornPole { operand, face, .. }
                | BooleanUnsupported::LoopSense { operand, face, .. } => {
                    vec![(*operand, (*face).into())]
                }
                BooleanUnsupported::PlanarEdge { operand, edge, .. }
                | BooleanUnsupported::WireTurns { operand, edge }
                | BooleanUnsupported::PoleEdgeAlong { operand, edge, .. } => {
                    vec![(*operand, (*edge).into())]
                }
                BooleanUnsupported::TouchingPieces { operand, faces, .. } => {
                    faces.iter().map(|f| (*operand, (*f).into())).collect()
                }
                BooleanUnsupported::PoleBetweenFaces { operand, vertex } => {
                    vec![(*operand, (*vertex).into())]
                }
                BooleanUnsupported::TouchUnshared { on: [x, y], .. } => {
                    vec![(Operand::from_raw(0), *x), (Operand::from_raw(1), *y)]
                }
                BooleanUnsupported::TouchSpread { faces }
                | BooleanUnsupported::TouchDepth { faces, .. }
                | BooleanUnsupported::SectionBesidePole { faces }
                | BooleanUnsupported::LoopNotClosed { faces }
                | BooleanUnsupported::OpenSection { faces } => pair(*faces),
                BooleanUnsupported::NonManifold { .. }
                | BooleanUnsupported::EdgeTooLoose { .. }
                | BooleanUnsupported::PlanarUndecided
                | BooleanUnsupported::Unbounded
                | BooleanUnsupported::Cut(_)
                | BooleanUnsupported::Section(_)
                | BooleanUnsupported::Split(_)
                | BooleanUnsupported::Interference(_)
                | BooleanUnsupported::Nesting
                | BooleanUnsupported::Mass(_)
                | BooleanUnsupported::Dropped(_) => Vec::new(),
            },
            Self::Defect(d) => match d {
                BooleanDefect::NoFaceBox { operand, face }
                | BooleanDefect::NoUvBox { operand, face }
                | BooleanDefect::Surface { operand, face, .. }
                | BooleanDefect::UvUndecided { operand, face }
                | BooleanDefect::NearWithoutBoundary { operand, face }
                | BooleanDefect::UndecidedSpan { operand, face }
                | BooleanDefect::Trace { operand, face, .. }
                | BooleanDefect::Loops { operand, face, .. }
                | BooleanDefect::Seeds { operand, face, .. }
                | BooleanDefect::Classify { operand, face, .. } => {
                    vec![(*operand, (*face).into())]
                }
                BooleanDefect::LooseSpan { operand, edge }
                | BooleanDefect::NoEdge { operand, edge }
                | BooleanDefect::Piece { operand, edge, .. } => vec![(*operand, (*edge).into())],
                BooleanDefect::LooseSection { faces } => pair(*faces),
                BooleanDefect::Draft
                | BooleanDefect::EdgeGap { .. }
                | BooleanDefect::NoVolume { .. }
                | BooleanDefect::EmptyRefuted { .. }
                | BooleanDefect::Build
                | BooleanDefect::Query(_)
                | BooleanDefect::Interference => Vec::new(),
            },
            Self::Exhausted { .. } | Self::Cancelled => Vec::new(),
        }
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
            Self::Refused(BooleanRefusal::Trim(TrimRefusal::OnlyTouches)) => "trim_only_touches",
            Self::Refused(BooleanRefusal::Trim(_)) => "trim_refused",
            Self::Refused(BooleanRefusal::Dropped(_)) => "dropped_refused",
            Self::Unsupported(BooleanUnsupported::Dropped(_)) => "dropped_unsupported",
            Self::Unsupported(BooleanUnsupported::Interference(_)) => "interference_unsupported",
            Self::Unsupported(BooleanUnsupported::Nurbs { .. }) => "nurbs",
            Self::Unsupported(BooleanUnsupported::SsiPair { .. }) => "ssi_pair",
            Self::Unsupported(BooleanUnsupported::NonManifold { .. }) => "non_manifold",
            Self::Unsupported(BooleanUnsupported::Nesting) => "nesting",
            Self::Unsupported(BooleanUnsupported::TouchSpread { .. }) => "touch_spread",
            Self::Unsupported(BooleanUnsupported::TouchDepth { .. }) => "touch_depth",
            Self::Unsupported(BooleanUnsupported::TouchUnshared { .. }) => "touch_unshared",
            Self::Unsupported(BooleanUnsupported::SectionBesidePole { .. }) => {
                "section_beside_pole"
            }
            Self::Unsupported(BooleanUnsupported::LoopNotClosed { .. }) => "loop_not_closed",
            Self::Unsupported(BooleanUnsupported::OpenSection { .. }) => "open_section",
            Self::Unsupported(BooleanUnsupported::EdgeTooLoose { .. }) => "edge_too_loose",
            Self::Unsupported(BooleanUnsupported::Mass(_)) => "mass_unsupported",
            Self::Unsupported(BooleanUnsupported::Pcurve { .. }) => "no_exact_pcurve",
            Self::Unsupported(BooleanUnsupported::HornPole { .. }) => "horn_pole",
            Self::Unsupported(BooleanUnsupported::PoleBetweenFaces { .. }) => "pole_between_faces",
            Self::Unsupported(BooleanUnsupported::WireTurns { .. }) => "wire_turns",
            Self::Unsupported(BooleanUnsupported::TouchingPieces { .. }) => "touching_pieces",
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
            Self::Defect(BooleanDefect::EdgeGap { .. }) => "edge_gap",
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

    /// The error of a step on a part of an operation's budget, as the operation's: what runs out of
    /// the part ran out of `limit`.
    pub(crate) const fn of_limit(self, limit: u64) -> Self {
        match self {
            Self::Exhausted { .. } => Self::Exhausted { limit },
            other => other,
        }
    }
}

/// The entities `fact` names, each with its operand: `a` operand 0's and `b` operand 1's; an
/// edge and its own face the stated operand's, the face it lies on the other's.
fn fact_entities(fact: &Fact) -> Vec<(Operand, Entity)> {
    let (a, b) = (Operand::from_raw(0), Operand::from_raw(1));
    let other = |o: Operand| if o == a { b } else { a };
    match *fact {
        Fact::FaceOnFace { a: fa, b: fb } | Fact::OneCut { a: fa, b: fb } => {
            vec![(a, fa.into()), (b, fb.into())]
        }
        Fact::SameEdge { a: ea, b: eb } => vec![(a, ea.into()), (b, eb.into())],
        Fact::EdgeOnFace {
            operand,
            edge,
            face,
        } => vec![(operand, edge.into()), (other(operand), face.into())],
        Fact::TangentAlong {
            operand,
            edge,
            own,
            face,
            ..
        }
        | Fact::CrossesAlong {
            operand,
            edge,
            own,
            face,
        } => vec![
            (operand, edge.into()),
            (operand, own.into()),
            (other(operand), face.into()),
        ],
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
                "{fa} and {fb} pass each other within the resolution (0.00001 mm unless set finer): the result would be, or be joined across there by, a skin of solid thinner than that, or one that cannot be established to be as thick; a thinner one counts as absent; move them apart, or through each other, by at least that much"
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
                SplitRefusal::NotCarried(why) => write!(f, "{why}"),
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
                TrimRefusal::OnlyTouches => {
                    f.write_str("the tool only touches the sheet, without passing through it")
                }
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
                    "the gap [{}, {}] mm is too near the coincidence to tell on which side of it",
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
                let name = site.name();
                write!(f, "{operand}: {at}: NURBS geometry is not intersected yet ({name}")?;
                if let NurbsSite::AfterFoot(d) | NurbsSite::Imprint(d) = site {
                    write!(f, ": {}", Self::Defect(d))?;
                }
                f.write_str(")")
            }
            Self::Unsupported(BooleanUnsupported::SsiPair {
                a,
                b,
                kinds: [ka, kb],
                cause,
            }) => write!(
                f,
                "operand 0 {a} ({ka}) and operand 1 {b} ({kb}) were not intersected: {cause}"
            ),
            Self::Unsupported(BooleanUnsupported::Pcurve { operand, face }) => {
                write!(f, "{operand}: {face}: a new loop needs a fitted pcurve")
            }
            Self::Unsupported(BooleanUnsupported::NonManifold { at }) => {
                write!(f, "{at}: a non-manifold result is not built yet")
            }
            Self::Unsupported(BooleanUnsupported::WireTurns { operand, edge }) => write!(
                f,
                "{operand}: {edge}: a wire that goes more than once round its closed curve is cut \
                 at a place it passes more than once"
            ),
            Self::Unsupported(BooleanUnsupported::TouchingPieces {
                operand,
                faces: [a, b],
                cause,
            }) => {
                write!(
                    f,
                    "{operand}: the piece with {a} and the piece with {b} touch without sharing \
                     anything, and they cannot be worked on one at a time here"
                )?;
                match cause {
                    Some(cause) => write!(f, " ({})", Self::Defect(cause)),
                    None => Ok(()),
                }
            }
            Self::Unsupported(BooleanUnsupported::HornPole { operand, face }) => write!(
                f,
                "{operand}: {face}: a horn torus's face cut across its pole is not built yet"
            ),
            Self::Unsupported(BooleanUnsupported::PoleBetweenFaces { operand, vertex }) => write!(
                f,
                "{operand}: {vertex}: a pole between two faces of the other operand, not clear of both, is not built yet"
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
            Self::Unsupported(BooleanUnsupported::TouchDepth { faces: [a, b], at }) => write!(
                f,
                "operand 0 {a} and operand 1 {b}: how far the tool dips past the target at ({}, {}, {}) is not proved",
                at.x, at.y, at.z
            ),
            Self::Unsupported(BooleanUnsupported::TouchUnshared { on: [a, b], at }) => write!(
                f,
                "operand 0 {a} and operand 1 {b} touch at ({}, {}, {}), and the result cannot share the point",
                at.x, at.y, at.z
            ),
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
            Self::Unsupported(BooleanUnsupported::OpenSection { faces: [a, b] }) => write!(
                f,
                "operand 0 {a} and operand 1 {b}: a section between them ends where nothing goes on from it"
            ),
            Self::Unsupported(BooleanUnsupported::EdgeTooLoose { at, accuracy }) => write!(
                f,
                "an edge of the result at ({}, {}, {}) is only known to {} mm",
                at.x,
                at.y,
                at.z,
                accuracy.mm()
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
            Self::Defect(BooleanDefect::Loops {
                operand,
                face,
                cause,
            }) => {
                write!(
                    f,
                    "{operand}: {face}: the pcurve writer refused a traced loop ({cause})"
                )
            }
            Self::Defect(BooleanDefect::Piece { operand, edge }) => {
                write!(f, "{operand}: {edge}: a piece the imprint needs is missing")
            }
            Self::Defect(BooleanDefect::Draft) => {
                f.write_str("the draft refused or lost an entity the imprint wrote")
            }
            Self::Defect(BooleanDefect::EdgeGap { edge, cause }) => {
                write!(f, "the draft's {edge}: how far it stands off a face was not found ({cause})")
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

impl scx_brep::Located for BooleanDefect {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::NoFaceBox { face, .. }
            | Self::NoUvBox { face, .. }
            | Self::Surface { face, .. }
            | Self::UvUndecided { face, .. }
            | Self::NearWithoutBoundary { face, .. }
            | Self::UndecidedSpan { face, .. }
            | Self::Trace { face, .. }
            | Self::Loops { face, .. }
            | Self::Seeds { face, .. }
            | Self::Classify { face, .. } => face.loci(),
            Self::LooseSection { faces } => faces.loci(),
            Self::LooseSpan { edge, .. } | Self::NoEdge { edge, .. } | Self::Piece { edge, .. } => {
                edge.loci()
            }
            Self::EmptyRefuted { at } => at.loci(),
            Self::Query(c0) => c0.loci(),
            // the draft's edge is no entity of either operand
            Self::Draft
            | Self::EdgeGap { .. }
            | Self::NoVolume { .. }
            | Self::Build
            | Self::Interference => Vec::new(),
        }
    }
}

impl scx_brep::Located for BooleanError {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::Refused(c0) => c0.loci(),
            Self::Unsupported(c0) => c0.loci(),
            Self::Defect(c0) => c0.loci(),
            Self::Exhausted { .. } | Self::Cancelled => Vec::new(),
        }
    }
}

impl scx_brep::Located for BooleanRefusal {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::VerticesWithinCoincidence { vertices, .. } => vertices.loci(),
            Self::ChainCutTwice { at, .. } | Self::ChainContactUnplaced { at, .. } => at.loci(),
            Self::SpreadPastCoincidence { at } => at.loci(),
            Self::CollapsedPastResolution { faces } | Self::ThinnerThanResolution { faces } => {
                faces.loci()
            }
            Self::NotCoplanarSheet { face, .. } | Self::BadProfile { face, .. } => face.loci(),
            Self::ThinWall { face, against, .. } => [face.loci(), against.loci()].concat(),
            Self::TouchUndecided { vertex, edge, .. } => [vertex.loci(), edge.loci()].concat(),
            Self::FalseFact { fact } => fact.loci(),
            Self::Cut(c0) => c0.loci(),
            Self::Section(c0) => c0.loci(),
            Self::Split(c0) => c0.loci(),
            Self::OtherDocument { .. }
            | Self::ShorterThanResolution
            | Self::NoOperands
            | Self::TooManyOperands { .. }
            | Self::Interference(..)
            | Self::Trim(..)
            | Self::Dropped(..) => Vec::new(),
        }
    }
}

impl scx_brep::Located for BooleanUnsupported {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::TangentFact { fact } => fact.loci(),
            Self::Nurbs { at, .. } | Self::NonManifold { at } => at.loci(),
            Self::SsiPair { a, b, cause, .. } => [a.loci(), b.loci(), cause.at().loci()].concat(),
            Self::Pcurve { face, .. }
            | Self::HornPole { face, .. }
            | Self::LoopSense { face, .. } => face.loci(),
            Self::PlanarEdge { edge, .. }
            | Self::PoleEdgeAlong { edge, .. }
            | Self::WireTurns { edge, .. } => edge.loci(),
            Self::PoleBetweenFaces { vertex, .. } => vertex.loci(),
            Self::Cut(c0) => c0.loci(),
            Self::Split(c0) => c0.loci(),
            Self::Interference(c0) => c0.loci(),
            Self::TouchUnshared { on, .. } => on.iter().flat_map(scx_brep::Located::loci).collect(),
            Self::TouchingPieces { faces, .. }
            | Self::TouchSpread { faces }
            | Self::TouchDepth { faces, .. }
            | Self::SectionBesidePole { faces }
            | Self::LoopNotClosed { faces }
            | Self::OpenSection { faces } => faces.loci(),
            Self::EdgeTooLoose { at, .. } => at.loci(),
            Self::Mass(c0) => c0.loci(),
            Self::Dropped(c0) => c0.loci(),
            Self::PlanarUndecided | Self::Unbounded | Self::Section(..) | Self::Nesting => {
                Vec::new()
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Each entity comes with the operand whose body holds it: the stated operand's own, the
    /// other operand's for the face or edge a variant names as the other's, operands 0 and 1
    /// for a pair of faces (row `PF5779`).
    #[test]
    fn each_entity_comes_with_its_operand() {
        let (a, b) = (Operand::from_raw(0), Operand::from_raw(1));
        let (f, g) = (FaceId::from_raw(3), FaceId::from_raw(7));
        let wall = BooleanError::Refused(BooleanRefusal::ThinWall {
            operand: b,
            face: f,
            against: g,
        });
        assert_eq!(
            wall.operand_entities(),
            vec![(b, Entity::Face(f)), (a, Entity::Face(g))]
        );
        let thin = BooleanError::Refused(BooleanRefusal::ThinnerThanResolution { faces: [f, g] });
        assert_eq!(
            thin.operand_entities(),
            vec![(a, Entity::Face(f)), (b, Entity::Face(g))]
        );
        let edge = EdgeId::from_raw(5);
        let fact = BooleanError::Unsupported(BooleanUnsupported::TangentFact {
            fact: Fact::TangentAlong {
                operand: a,
                edge,
                own: f,
                face: g,
                order: 1,
            },
        });
        assert_eq!(
            fact.operand_entities(),
            vec![
                (a, Entity::Edge(edge)),
                (a, Entity::Face(f)),
                (b, Entity::Face(g))
            ]
        );
        // the same entities as the loci, in their order
        for e in [wall, thin, fact] {
            let loci: Vec<scx_brep::Locus> = e
                .operand_entities()
                .into_iter()
                .map(|(_, x)| scx_brep::Locus::Entity(x))
                .collect();
            assert_eq!(scx_brep::Located::loci(&e), loci);
        }
    }
}
