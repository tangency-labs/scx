// Written for solidcorex. Apache-2.0.
//! [`check`]: the full validity check's result types and the part of it that is built so far
//! (research 74 §3, task CF1): [`Scope`], [`Finding`] and [`Findings`].
//!
//! `check` reads a finished body and never writes it (04 row 215's principle: a check never
//! changes the body it checks). Its answer is a list of typed [`Finding`]s, each naming its
//! entity and the measured amount where there is one; nothing is numbered, and nothing
//! unknown passes or fails: what a method cannot decide is listed apart in
//! [`Findings::undecided`].
//!
//! **What `check` adds to what a finished body already has.** `Draft::finish` proves the
//! records consistent and the ends, uses and pcurves within their own samples, and
//! [`contract`](crate::contract) proves closed, oriented and manifold-edge. Of that `check`
//! repeats only the orientation, under [`Scope::Full`] (finish estimates it). It adds, through the pass `contract` shares ([`pinched`](crate::structure)):
//!
//! - [`Finding::VertexNotManifold`]: the faces round a vertex are in more than one piece;
//! - [`Finding::NotSolid`]: a solid region's shell has a face with material on both sides;
//! - [`Findings::class`]: [`Class`], whether the body is a solid, a sheet or a mix. A sheet
//!   is valid input (an importer's open shell), so the class is a fact, not a defect;
//!
//! and, by certified gaps on the geometry (research 74 §28, task `CF2a`; [`crate::gaps`]):
//!
//! - [`Finding::EdgeOffFace`], [`Finding::PcurveOffEdge`], [`Finding::VertexOffEdge`]: an
//!   edge further from a face's surface than its reach, a use's lift further from its edge
//!   than its bound, an edge's end further from its vertex than the two reaches;
//! - [`Finding::DegenerateEdge`]: an edge whose whole curve spans no more than its reach;
//! - [`Finding::WideVertex`], [`Finding::WideEdge`]: under [`Scope::Full`] and
//!   [`Scope::Feature`], a vertex's accuracy past twice and an edge's at or past
//!   [`MAX_ACCURACY_RATIO`](scx_num::consts::MAX_ACCURACY_RATIO) times the resolution (a
//!   vertex from once to twice it is held by its clearance instead);
//! - [`Finding::LooseEdge`]: under [`Scope::Full`] and [`Scope::Feature`], an edge whose
//!   recorded accuracy is past the resolution but short of that limit, and whose curve ends
//!   off its vertex past the zone and the vertex's record (`PF3406`);
//!
//! and, by vertex pairs ([`crate::clearance`], RP1):
//!
//! - [`Finding::VerticesWithinCoincidence`]: two vertices within the larger of their reaches;
//! - [`Finding::EdgesWithinCoincidence`]: two edges of the same two vertices, each within the
//!   wider of their reaches of the other (`PF1801`, `PF2816`);
//! - [`Finding::EdgeAlongChain`]: an edge and a chain of two edges joined at a vertex, from
//!   its one vertex to its other, each within coincidence of the other (`PF2767`);
//!
//! and, by the records alone ([`odd_surfaces`](crate::structure), `PF1801`):
//!
//! - [`Finding::OddEuler`]: a closed surface of the body with an odd Euler count.
//!
//! A gap finding is made only on a lower bound past its allowance (74 R2); a bracket that
//! straddles it, a search that ran out of its share of the budget (R6) and a procedural
//! surface are listed in [`Findings::undecided`], never passed and never failed.
//!
//! and, under [`Scope::Full`] alone, by face pairs ([`crate::cross`], `CF3`):
//!
//! - [`Finding::FacesCross`]: two faces whose intersection runs into both further than
//!   coincidence, by the closed forms on analytic pairs and by the general intersector's
//!   certified branches on the rest (`CF4`); a pair the general intersector refuses is
//!   [`Undecided::SsiRefused`] with its cause, and a pair folded onto each other along a
//!   shared edge with tied bends is [`Undecided::FacesTangent`];
//! - [`Finding::ShellsTouch`]: two faces of shells apart meet (at a point, along a curve, or
//!   crossing within coincidence) where no vertex or edge they share holds it (`PF1120`).
//!
//! and, under [`Scope::Full`] and [`Scope::Feature`], by the edges round each face
//! ([`crate::loops`], `PF776`):
//!
//! - [`Finding::LoopsCross`]: two edges of a face cross away from a vertex they share, proved
//!   deeper than the sum of their reaches;
//! - [`Finding::EdgesOverlap`]: two edges of a face lie along each other within the
//!   wider of their reaches, with a vertex of one in the other's middle. Edges that lie along each other from one
//!   shared vertex to another may be a line the solid touches itself along, and are
//!   [`Undecided::LoopsCross`] with [`Why::Contact`].
//!
//! and, by the radial order along the whole edge ([`crate::radial`], `CF2c`):
//!
//! - [`Finding::RadialOrder`]: two consecutive faces round an edge pass through each other
//!   somewhere along it, with the parameter bracketed; a tie at the middle among three or
//!   more fins, a piece the certificate cannot close and a spent share are
//!   [`Undecided::RadialOrder`].
//!
//! and by balls and tubes past the ratio limit ([`crate::tube`], PT30, the edge half of the
//! plan's `CF2b`):
//!
//! - [`Finding::TubeNotClear`]: a vertex ball or an edge tube at or past the ratio limit
//!   reaches a face or an edge it does not bound.
//!
//! and by the health of each NURBS face's surface ([`crate::health`], PT35, the pin's
//! `SmBSplineSurface::AssertValid`):
//!
//! - [`Finding::SurfaceFlaw`]: the surface is a point or a curve, has an internal pole or a
//!   degenerate control row, or its net doubles back. These are the pin's sampled tests,
//!   not proved bounds, and say so in their `basis`. An offset surface whose sides run
//!   together, or cross, no farther from a seam edge of its face than that edge records has
//!   none there (`PF7493`).
//!
//! and by the nesting of each face's loops ([`crate::nest_loops`], the pin's face test 37):
//!
//! - [`Finding::LoopNotNested`]: an inner loop lies outside the outer loop or on it, or
//!   inside another inner loop, at its sample point. Certified containment; a containment
//!   the enclosures leave open passes, as the pin's unknown containment does.
//! - [`Undecided::LoopContact`]: under [`Scope::Full`], two loops of a plane face whose
//!   edges, two with no vertex in common, could not be proved a resolution apart, even where
//!   neither crosses the other. Exactly the resolution is apart.
//!
//! and, under [`Scope::Full`] and [`Scope::Feature`], by the NURBS faces that fold
//! ([`crate::fold`], `PF3003`, `PF7027`, not in the pin):
//!
//! - [`Finding::FaceFolds`]: a face covers one disc wider than the zone
//!   twice, by two sheets turned opposite ways, inside its trims. Proved;
//!   [`Undecided::FaceFolds`] where the search settles neither that nor its absence, or for a
//!   blend's face [`Owed::BlendFaceFold`] in [`Findings::unchecked`]. A curved face
//!   with neither is one whose search ended with none found, no proof that it does not fold.
//!
//! by the walls drawn to a point between their ends ([`crate::pinched_walls`], `PF7679`, not in the pin):
//!
//! - [`Finding::FacePinched`]: a slice right round the wall is one point, with wall on both sides
//!   and no vertex there. Asked of walls whose slices are one shape scaled.
//!
//! and, under [`Scope::Full`] and [`Scope::Feature`], by the edges a face uses twice
//! ([`crate::slits`], `PF3668`, not in the pin):
//!
//! - [`Finding::Slit`]: the two pcurves of an edge a face uses twice are not a period apart:
//!   the edge is a slit into the face, not its seam. Exact.
//!
//! and, under [`Scope::Full`] and [`Scope::Feature`], by the shape of each NURBS UV trim on
//! its face ([`crate::trims`], `R10K1`, tests 11 and 13 of the pin's
//! `SmBSplineCurve::AssertValid`):
//!
//! - [`Finding::TrimShape`]: the trim is slow or turns sharply where it is read, and the
//!   certified bound on its image does not clear it. A plane conic uses the body's zone
//!   on its spatial image, with a reading at the proved failure.
//!
//! and, under [`Scope::Full`] and [`Scope::Feature`], by the shape of each edge's NURBS curve
//! in space ([`crate::curves`], `PF1882`, the pin's `BSplineCurve::assert_valid_on_edge` on every
//! edge's curve):
//!
//! - [`Finding::CurveShape`]: a shape test fails. For an ellipse or a regular rational
//!   quadratic, the radius test reads the used arc against the body's zone (#743).
//!   [`Undecided::CurveShape`] where none is proved to fail and one is not decided.
//!
//! and, under [`Scope::Full`], by the way each shell faces ([`crate::outward`], `PF9299`):
//!
//! - [`Finding::InsideOut`]: a certified ray shows the shell turned the wrong way for its region;
//! - [`Finding::ShellMisplaced`]: a shell is proved on the wrong side of another of its region.

use std::collections::BTreeSet;

use crate::knee::Knee;
use crate::left::Left;
use scx_brep::op::{Cx, Warning, WarningKind};
use scx_brep::{
    Brep, CrossProof, CrossWhy, EdgeId, EdgeShape, Entity, FaceId, Fin, ShellId, Since, UseProof,
    VertexId,
};
use scx_curve::{PropertyError, ShapeTest, Undecided as CurveUndecided};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, BoundSite, DecisionSite, Licence, Owed, Unproved};
use scx_num::interval::Ivl;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_nurbs::NurbsError;
use scx_ssi::SsiError;
use scx_ssi::general::March;
use scx_surface::{Bracket, Flaw};

use crate::carried;
use crate::clearance;
use crate::cross::{self, Touching};
use crate::curves;
use crate::edited::Edited;
use crate::error::CheckError;
use crate::fold;
use crate::gaps::{self, Found};
use crate::health;
use crate::loops;
use crate::nest_loops;
use crate::outward;
use crate::pair_debt::PairDebt;
use crate::pinched_walls;
use crate::radial;
use crate::slits;
use crate::structure::{Class, classify, odd_surfaces, pinched};
use crate::trims;
use crate::tube;

/// How much of the check to run. Every scope runs the structure part and the gaps; the
/// scopes differ in what they hold a body to.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
#[non_exhaustive]
pub enum Scope {
    /// Structure, gaps against the recorded accuracies, vertex clearance and radial order:
    /// the default at import. An accuracy past the ratio limit is not a defect of imported
    /// data (09 §6: it is a recorded raise with a warning, and clearance is what holds it),
    /// so no
    /// [`Finding::WideVertex`] or [`Finding::WideEdge`] is made: each vertex and edge past it
    /// is asked for clearance ([`Finding::TubeNotClear`]).
    #[default]
    Import,
    /// As [`Scope::Import`], for a body a stitch produced. The pin's `ValidityScope::Stitched`
    /// excuses a gap past half a vertex's tolerance up to the sum of the two zones; here every
    /// allowance already is that sum (09 §3: distances add), so the two scopes ask the same
    /// gaps, and the clearance the pin then proves is the tube clearance of
    /// [`Finding::TubeNotClear`].
    Stitched,
    /// Everything: as [`Scope::Import`], the ratio limit of results of our own operations
    /// ([`Finding::WideVertex`] past twice it, a vertex from once to twice it held by its
    /// clearance; [`Finding::WideEdge`]), an edge's record bridging its curve's end
    /// ([`Finding::LooseEdge`], `PF3406`), faces crossing ([`Finding::FacesCross`], `CF3`),
    /// a face's own edges crossing ([`Finding::LoopsCross`], [`Finding::EdgesOverlap`], `PF776`)
    /// and different loops of a plane face coming together ([`Undecided::LoopContact`]),
    /// the shape of the NURBS UV trims ([`Finding::TrimShape`], `R10K1`) and of the edges'
    /// NURBS curves ([`Finding::CurveShape`], `PF1882`), a NURBS face folding over
    /// itself ([`Finding::FaceFolds`], `PF3003`) or drawn to a point ([`Finding::FacePinched`],
    /// `PF7679`), an edge a face uses twice that is a
    /// slit, not a seam ([`Finding::Slit`], `PF3668`), and a shell that faces the wrong way
    /// ([`Finding::InsideOut`]) or lies on the wrong side of another
    /// ([`Finding::ShellMisplaced`], `PF9299`).
    Full,
    /// A result checked after each feature (PF2573, ruled 12-09 `PF2570 CHECK SCOPE`): every
    /// test of [`Scope::Full`] but the face pairs and the shells' sides, so no [`Finding::FacesCross`] or
    /// [`Finding::ShellsTouch`] is asked and no pair is left undecided
    /// ([`Undecided::SsiRefused`], [`Undecided::FacesCross`], [`Undecided::FacesTangent`]).
    ///
    /// It matches or exceeds the pin's `CheckLevel::All` (`solidcore-ops` `check`, its
    /// `AssertLevel::Level2`): the pin asks no face-pair question at any level (upstream's
    /// coincident-topology report is commented out there), and every test it does ask has a
    /// counterpart here, most of them certified where the pin samples: the gaps of edges and
    /// vertices to their faces (its edge test 13 and vertex report 1, sampled at 20 points),
    /// a face's own edges crossing (its face test 38: [`Finding::LoopsCross`],
    /// [`Finding::EdgesOverlap`]), coincident vertices and edges (its face tests 32 to 34),
    /// the radial order along the whole edge (its edgeuse tests 9, 10 and 27, at a sector),
    /// and the surface, trim and curve shape tests. The ratio limit
    /// ([`Finding::WideVertex`], [`Finding::WideEdge`]) is held as under [`Scope::Full`].
    ///
    /// What it leaves to [`Scope::Full`]: whether two faces of the body cross, whether
    /// two shells touch, whether two loops of a plane face stay apart, and the certified side
    /// of each shell (`Draft::finish` estimates it).
    /// The face and shell pairs cost 91% to 99.9% of [`Scope::Full`] on result bodies (12-09
    /// census, PF2570: [`Scope::Full`] 42x to 1510x the pin's `All` on the loft-shell results,
    /// this scope 0.2x to 16x), so a caller that must know them (an export, an explicit
    /// validation, a test about crossing) asks [`Scope::Full`].
    ///
    /// A caller that holds the body the feature started from asks [`check_edit`]: the same
    /// questions, with the gaps asked only of the edges the feature changed (`PF2822`).
    ///
    /// In a cx that does not prove ([`Proofs::Defer`](scx_num::cert::Proofs::Defer),
    /// [`Proofs::Sample`](scx_num::cert::Proofs::Sample)) the pairs it leaves unasked are
    /// owed: each face of such a pair is listed in [`Findings::unchecked`] as
    /// [`Owed::CrossPairs`] (row `PF3765`). Under Prove they are not listed; a caller that
    /// must know them asks [`Scope::Full`], as [`check_feature`] does under Prove.
    Feature,
}

impl Scope {
    /// Whether the body is a result of our own operations, held to the ratio limit and to
    /// the shape tests of its loops, trims and curves: [`Scope::Full`] and [`Scope::Feature`].
    pub(crate) const fn own_result(self) -> bool {
        matches!(self, Self::Full | Self::Feature)
    }

    /// Whether the face pairs are asked ([`Finding::FacesCross`], [`Finding::ShellsTouch`]):
    /// [`Scope::Full`] alone.
    pub(crate) const fn face_pairs(self) -> bool {
        matches!(self, Self::Full)
    }
}

/// A defect of a body, with the entity it is at. Distances are millimetres; a gap's
/// [`Bracket`] holds the true value and its lower bound is past `allowed`.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum Finding {
    /// The faces round the vertex are in more than one piece (see [`pinched`]).
    VertexNotManifold {
        /// The vertex.
        vertex: VertexId,
        /// The pieces, at least two.
        pieces: usize,
    },
    /// The shell bounds a solid region and has a face with material on its other side too.
    NotSolid {
        /// The shell.
        shell: ShellId,
    },
    /// Under [`Scope::Full`]: the shell faces the wrong way (`PF9299`, [`crate::outward`]). It
    /// bounds the outside and shows another region to infinity, or it is of a solid or a void
    /// all of whose shells show that region itself. Proved by a ray from outside the shell.
    InsideOut {
        /// The shell.
        shell: ShellId,
    },
    /// Under [`Scope::Full`]: the shell is proved to lie on the wrong side of another shell of
    /// its region (`PF9299`, [`crate::outward`]): a cavity outside its solid's skin, a lump
    /// inside another.
    ShellMisplaced {
        /// The shell.
        shell: ShellId,
    },
    /// The edge's curve strays from the face's surface (the kind's whole surface, which the
    /// face lies on) by more than the edge's reach: the edge cannot lie on the face.
    EdgeOffFace {
        /// The edge.
        edge: EdgeId,
        /// The face.
        face: FaceId,
        /// The largest distance of the curve from the surface.
        gap: Bracket,
        /// The edge's reach (its accuracy, at least the resolution's zone).
        allowed: Length,
    },
    /// A use's image on its face strays from its edge by more than the use's bound: for a
    /// curve edge the pcurve's lift against the curve at the same parameter, for a collapsed
    /// edge the lift against the vertex (allowed the use's, the edge's and the vertex's
    /// reaches together).
    PcurveOffEdge {
        /// The edge.
        edge: EdgeId,
        /// The use, by its fin.
        fin: Fin,
        /// The largest distance.
        gap: Bracket,
        /// The allowance.
        allowed: Length,
    },
    /// The edge's curve ends further from its vertex than the edge's and the vertex's reaches
    /// together.
    VertexOffEdge {
        /// The vertex.
        vertex: VertexId,
        /// The edge.
        edge: EdgeId,
        /// The edge's parameter at that end.
        at: f64,
        /// The distance.
        gap: Bracket,
        /// The allowance.
        allowed: Length,
    },
    /// The edge's whole curve lies within its own reach of a point: no two of its points are
    /// further apart than the reach, so the edge is smaller than its accuracy (74 Q5, a
    /// feature below the resolution).
    DegenerateEdge {
        /// The edge.
        edge: EdgeId,
        /// The curve's diameter (its largest distance between two points).
        extent: Bracket,
        /// The edge's reach.
        allowed: Length,
    },
    /// Under [`Scope::Full`]: the vertex's accuracy is past twice the validity limit (the
    /// pin's Test #82 with `GROWTH_PAST_RATIO`), too wide for clearance to excuse.
    WideVertex {
        /// The vertex.
        vertex: VertexId,
        /// Its accuracy.
        accuracy: Length,
        /// The limit, twice [`MAX_ACCURACY_RATIO`](scx_num::consts::MAX_ACCURACY_RATIO) times
        /// the resolution.
        limit: Length,
    },
    /// Under [`Scope::Full`]: the edge's accuracy is at or past the validity limit.
    WideEdge {
        /// The edge.
        edge: EdgeId,
        /// Its accuracy.
        accuracy: Length,
        /// The limit.
        limit: Length,
    },
    /// Under [`Scope::Full`] and [`Scope::Feature`]: the edge's recorded accuracy is past the
    /// resolution (and short of the validity limit, past which it is [`Finding::WideEdge`]),
    /// and an end of its curve stands off its vertex past the zone and the vertex's record,
    /// row `PF3406`. An edge's record past the zone is legitimate as its construction's
    /// bound (a blend traced to its tolerance, a section through nets, 09 §3), but a curve
    /// that does not run to its vertex is a gap, and a record wide enough to reach across it
    /// is a raise a constructed edge may not make (09 §6): it would excuse every gap the
    /// check reads against the edge (the gaps' allowances add the edge's reach). Such an
    /// edge is built to its vertex or its gap recorded; it never passes silently. An edge an
    /// operation carries from an operand as it was (kept, or trimmed) inherits the operand's
    /// finding (`scx-rig`'s `inherited`).
    LooseEdge {
        /// The edge.
        edge: EdgeId,
        /// Its accuracy.
        accuracy: Length,
        /// The resolution's zone.
        zone: Length,
    },
    /// Two vertices lie within coincidence of each other (74 §3.3, 04's merged-points rule):
    /// their distance is within the larger of their reaches, so they are one point that the
    /// body holds twice. A stitch refuses the same pair. Every scope asks it.
    VerticesWithinCoincidence {
        /// The lower vertex.
        a: VertexId,
        /// The higher vertex.
        b: VertexId,
        /// Their distance; its upper bound is within `allowed`.
        distance: Bracket,
        /// The larger of the two reaches.
        allowed: Length,
    },
    /// Two edges with the same two vertices lie within coincidence of each other (row
    /// `PF1801`, the edge half of 74 §3.3's clearance): each is within the wider of the two
    /// reaches of the other along its whole length (the certified one-sided Hausdorff
    /// distance both ways), so they are one edge that the body holds twice, as two
    /// vertices within coincidence are one point (the wider reach since `PF2816`; the sum
    /// before). Every scope asks it.
    EdgesWithinCoincidence {
        /// The lower edge.
        a: EdgeId,
        /// The higher edge.
        b: EdgeId,
        /// The larger of the two one-sided distances; its upper bound is within `allowed`.
        gap: Bracket,
        /// The wider of the two reaches.
        allowed: Length,
    },
    /// An edge and a chain of two other edges joined at a vertex,
    /// from the edge's one vertex to its other, lie within coincidence of each other (row
    /// `PF2767`): each point of the edge within the allowance of the chain and each point of
    /// the chain within it of the edge (certified one-sided Hausdorff distances), so they
    /// are one edge that the body holds twice, the second copy split at a vertex (a seam's
    /// end, PF2763's open lens) proved further than the allowance from both of its ends. [`Finding::EdgesWithinCoincidence`] for a chain of one.
    /// Every scope asks it.
    EdgeAlongChain {
        /// The edge.
        edge: EdgeId,
        /// The chain, from the edge's first vertex (its start) to its last.
        chain: [EdgeId; 2],
        /// The largest of the one-sided distances; its upper bound is within `allowed`.
        gap: Bracket,
        /// The wider of the edge's reach and the narrower of the chain's two.
        allowed: Length,
    },
    /// The closed surface through `face` has an odd Euler count (row `PF1801`): no closed
    /// orientable surface has one. Every scope asks it; the contract does not (a walk over
    /// every use, over a fifth of a contract on the generated bodies, for a record no
    /// finished body has been seen to hold).
    OddEuler {
        /// The surface's lowest face.
        face: FaceId,
        /// Its vertices (once per piece of each one's link on it), edges with a curve, faces
        /// and loops.
        counts: [usize; 4],
    },
    /// A vertex ball or an edge tube wide past the ratio limit reaches an entity it does
    /// not bound (74 §3.3, 09 §6.3; [`crate::tube`]): their distance is within the sum of
    /// the two reaches. Under [`Scope::Full`] only vertices are asked (an edge past the
    /// limit is [`Finding::WideEdge`]).
    TubeNotClear {
        /// The vertex or edge whose ball or tube reaches.
        entity: Entity,
        /// The face or edge it reaches.
        reaches: Entity,
        /// Their distance; its upper bound is within `allowed`.
        distance: Bracket,
        /// The two reaches, summed.
        allowed: Length,
    },
    /// Under [`Scope::Full`]: two faces of the body cross (74 §3.3, `CF3`). Their
    /// intersection runs into both faces further than coincidence: `depth` is how far a
    /// point of the crossing lies from the nearer of the two faces' boundaries, and its
    /// lower bound is past `allowed`. Where the surfaces are one surface within
    /// coincidence, it is how far a boundary of one face runs inside the other.
    FacesCross {
        /// The lower face.
        a: FaceId,
        /// The higher face.
        b: FaceId,
        /// A point of the crossing whose depth is at least `depth`'s lower bound.
        witness: Point3,
        /// The crossing's depth.
        depth: Bracket,
        /// Coincidence for the pair (`scx_num::units::coincident` of the resolution and
        /// the two faces' accuracies): the tolerance their intersection is found to.
        allowed: Length,
    },
    /// Under [`Scope::Full`]: two faces of shells that share neither of them meet where no
    /// vertex or edge of the body holds the contact (`PF1120`, [`crate::cross`]). Faces that
    /// share no vertex: the least distance between them, each closed and trimmed, is within
    /// `allowed` (`PF6524`). Faces that share one: a point of their intersection, a tangent
    /// curve or point of contact included, lies within `allowed` of both faces and further than
    /// that past the reach of every vertex the two share. Shells of one body meet only on
    /// topology they share (a point loop's vertex, a vertex of two regions, BO25); a void
    /// touching its solid's skin inside a face, at a point or along a curve, is a pinch no
    /// record holds.
    ShellsTouch {
        /// The lower face.
        a: FaceId,
        /// The higher face.
        b: FaceId,
        /// A point of the contact: of the lower face, within `allowed` of the other, where
        /// the two share no vertex.
        witness: Point3,
        /// Coincidence for the pair, as [`Finding::FacesCross`]'s.
        allowed: Length,
    },
    /// The face's inner loop `inner` (an index into its loops) does not lie inside its outer
    /// loop, or lies inside its inner loop `within` (the pin's face test 37,
    /// [`crate::nest_loops`]): at the loop's sample point, the middle of its first use with a
    /// pcurve. `within` is `None` where the loop is outside the outer loop or on it.
    LoopNotNested {
        /// The face.
        face: FaceId,
        /// The inner loop, by its index in the face's loops.
        inner: usize,
        /// The other inner loop it lies inside, by index; `None` for the outer loop.
        within: Option<usize>,
    },
    /// Under [`Scope::Full`] and [`Scope::Feature`]: the NURBS face folds over itself
    /// (`PF3003`, `PF6936`, [`crate::fold`]): one disc wider than the zone is covered by two
    /// sheets turned opposite ways, inside the trims. Proved, rounding counted; `at` is not
    /// part of the proof.
    /// That a curved face is not listed proves nothing: its search ended and found none.
    FaceFolds {
        /// The face.
        face: FaceId,
        /// About where the two sheets are, in uv: rounded diagnostic locations. Either may
        /// fall on the fold line or on a boundary, so nothing is to be concluded from the
        /// surface there.
        at: [Point2; 2],
    },
    /// Under [`Scope::Full`] and [`Scope::Feature`]: the NURBS face is drawn to one point between
    /// its ends and comes out the other side, and so are the faces beside it, right round (row
    /// `PF7679`, [`crate::pinched_walls`]): the wall is two cones on one tip there, not one sheet. One
    /// finding for each such face and place.
    FacePinched {
        /// The face.
        face: FaceId,
        /// The point.
        at: Point3,
    },
    /// Under [`Scope::Full`] and [`Scope::Feature`]: the face uses `edge` twice, no other face
    /// uses it (four fins or more are a contact, the radial pass's), and the two
    /// pcurves are not a period apart, a slit, not a seam (row `PF3668`, [`crate::slits`]):
    /// at the edge's middle their uv offset along each direction is certified under half
    /// that direction's period (or its domain's width; any offset where the direction is
    /// unbounded), so the face lies on both sides of the edge. Exact up to rounding.
    Slit {
        /// The face.
        face: FaceId,
        /// The edge it uses twice.
        edge: EdgeId,
        /// The second use's uv minus the first's at the edge's middle, `[u, v]`, enclosed.
        offset: [Ivl; 2],
    },
    /// Under [`Scope::Full`]: two edges of the face cross (`PF776`, [`crate::loops`]): the
    /// boundary passes through itself or through another loop, away from a vertex the two
    /// share. `depth` is how far past the other each of the two runs on both sides of the
    /// crossing, and its lower bound is past `allowed`. `a == b` for an edge that crosses
    /// itself.
    LoopsCross {
        /// The face.
        face: FaceId,
        /// The lower edge.
        a: EdgeId,
        /// The higher edge.
        b: EdgeId,
        /// A point at the crossing.
        witness: Point3,
        /// The crossing's depth.
        depth: Bracket,
        /// The two edges' reaches, summed.
        allowed: Length,
    },
    /// Under [`Scope::Full`]: two edges of the face lie along each other (`PF776`,
    /// [`crate::loops`]) over a run longer than ten times `allowed`, and at an end of the run
    /// only one of them has a vertex: a spike, or a loop that runs along another unsplit.
    EdgesOverlap {
        /// The face.
        face: FaceId,
        /// The lower edge.
        a: EdgeId,
        /// The higher edge.
        b: EdgeId,
        /// The run's ends.
        ends: [Point3; 2],
        /// The run's length.
        length: Bracket,
        /// The largest distance of one edge from the other over the run; its upper bound is
        /// within `allowed`.
        gap: Bracket,
        /// The wider of the two edges' reaches.
        allowed: Length,
    },
    /// Two consecutive faces round the edge pass through each other along it (74 §3.3,
    /// `CF2c`): the angle between the directions they leave the edge in crosses zero inside
    /// `at`, a bracket on the edge's parameter, while it is clear of zero at the middle.
    /// `fins` is `None` when the order was found wrong without such a change: `at` is then one
    /// place where it is wrong. That is the middle where the order is one all along the
    /// edge or was read there, not always where the faces were seen apart; and it may be off
    /// the middle where faces tangent along the edge change their order along it.
    RadialOrder {
        /// The edge.
        edge: EdgeId,
        /// The two fins, in the edge's order.
        fins: Option<[Fin; 2]>,
        /// The bracket on the parameter where the order changes.
        at: Ivl,
    },
    /// The face's NURBS surface is unfit to carry a face (row `PT35`, the pin's
    /// `SmBSplineSurface::AssertValid` run on each face's surface): a point, a curve, an
    /// internal pole, a degenerate control row or a control net that doubles back
    /// ([`scx_surface::nurbs_health`]). Unlike the gap findings this verdict is not a proved
    /// bound: it is the pin's tolerance and turn-angle tests, so `basis` is
    /// [`Basis::Sampled`], owed [`Owed::SurfaceHealth`](scx_num::cert::Owed::SurfaceHealth).
    SurfaceFlaw {
        /// The face.
        face: FaceId,
        /// What is wrong with its surface.
        flaw: Flaw,
        /// How far the verdict is proved.
        basis: Basis,
    },
    /// A UV trim of the face moves too slowly or turns too sharply where it is read, and
    /// the certified bound on its image on the face's surface does not clear it (row
    /// `R10K1`, tests 11 and 13 of the pin's `SmBSplineCurve::AssertValid` run on each edge
    /// use's trim under [`Scope::Full`]). [`Basis::Measured`] gives the radius at a proved
    /// failure on a plane conic. Other readings are [`Basis::Sampled`], owed
    /// [`Owed::TrimShape`](scx_num::cert::Owed::TrimShape).
    TrimShape {
        /// The face.
        face: FaceId,
        /// The edge the trim is a use of.
        edge: EdgeId,
        /// Which test it fails.
        fault: TrimFault,
        /// The trim's parameter at the worst reading.
        at: f64,
        /// The speed or radius read there, in `(u, v)` or the mapped trim's units.
        value: f64,
        /// The tolerance it is below.
        tol: f64,
        /// How far the verdict is proved.
        basis: Basis,
    },
    /// An exact conic has radius below the body resolution, or a NURBS edge fails a shape test
    /// (`BSplineCurve::assert_valid_on_edge`, which its body check runs on every edge's curve;
    /// [`crate::curves`], under [`Scope::Full`]): its end knots, coincident end or span
    /// control points, a kink or a stop at an inner knot, a least of the speed or a radius of
    /// curvature below the curve's tolerance. Proved: the readings are certified searches.
    CurveShape {
        /// The edge.
        edge: EdgeId,
        /// The test, with the pin's number ([`ShapeTest::pin_test`]).
        test: ShapeTest,
        /// The curve's parameter near the failure (its start for a test of the whole curve).
        at: f64,
    },
}

impl Finding {
    /// The entities the finding is at: the first it names, and the second where it names
    /// two (a pair of faces, an edge and its face, ...), as the findings are sorted by.
    #[must_use]
    pub fn sites(&self) -> (Entity, Option<Entity>) {
        let (_, first, second, _, _) = gaps::finding_key(self);
        (first, second)
    }
}

impl Undecided {
    /// The entities the question is at, as [`Finding::sites`] gives a finding's.
    #[must_use]
    pub fn sites(&self) -> (Entity, Option<Entity>) {
        let (_, first, second, _, _) = gaps::undecided_key(self);
        (first, second)
    }

    /// Whether its reading ran out of its share of the budget (a curve's shape test,
    /// [`ShapeOpen::Exhausted`], or a gap, crossing, order or clearance, [`Why::Exhausted`]):
    /// undecided for want of budget, not for the geometry.
    #[must_use]
    pub fn ran_short(&self) -> bool {
        match self {
            Self::CurveShape { open, .. } => *open == ShapeOpen::Exhausted,
            Self::EdgeOffFace { why, .. }
            | Self::PcurveOffEdge { why, .. }
            | Self::VertexOffEdge { why, .. }
            | Self::DegenerateEdge { why, .. }
            | Self::EdgesWithinCoincidence { why, .. }
            | Self::EdgeAlongChain { why, .. }
            | Self::VerticesWithinCoincidence { why, .. }
            | Self::TubeNotClear { why, .. }
            | Self::FacesCross { why, .. }
            | Self::ShellsTouch { why, .. }
            | Self::LoopsCross { why, .. }
            | Self::LoopContact { why, .. }
            | Self::RadialOrder { why, .. }
            | Self::InsideOut { why, .. }
            | Self::ShellMisplaced { why, .. } => *why == Why::Exhausted,
            _ => false,
        }
    }
}

/// Why an edge curve's shape is undecided ([`Undecided::CurveShape`]).
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum ShapeOpen {
    /// No test is proved to fail, and this one (the first such) could not be decided.
    Test {
        /// The test.
        test: ShapeTest,
        /// Why.
        why: CurveUndecided,
    },
    /// The edge's share of the budget ran out (74 R6).
    Exhausted,
    /// A property search refused the curve.
    Refused(PropertyError),
    /// The piece of the curve over the edge's interval could not be cut (an interval past
    /// the curve's domain, which the gaps report).
    Piece(NurbsError),
    /// The curve turns a corner at `at` ([`ShapeTest::Kink`]) near a full knot line of one of
    /// its faces, and neither that the two faces turn there so nor that they do not is proved. No
    /// other test fails.
    Corner {
        /// The curve's parameter.
        at: f64,
    },
}

/// Which shape test a UV trim fails ([`Finding::TrimShape`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum TrimFault {
    /// Test 11: the trim's speed in `(u, v)` is below the tolerance away from its ends, and
    /// its image's speed on the surface is not proved to clear the mapped tolerance.
    Slow,
    /// Test 13: the radius of curvature of the trim mapped by its surface's metric is below
    /// the tolerance outside its zero-speed end stretches, and its image's radius on the
    /// surface is not proved to clear it.
    Sharp,
}

/// Why a gap is undecided.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum Why {
    /// The item's share of the caller's budget ran out (74 R6): more budget may settle it.
    Exhausted,
    /// A search reached a limit of its own (the work one pair of faces may spend, the pieces
    /// an edge or a pair is cut into, the branches a solve takes) with budget left: more
    /// budget does not settle it.
    Ceiling,
    /// The pieces that keep the bracket open cannot be cut finer in floating point.
    Precision,
    /// The bracket closed to within [`gaps::NEAR`] of the allowance and still holds it: the
    /// gap is the allowance, to that width.
    AtAllowance,
    /// The enclosure the method uses cannot be made tighter by its own cuts (a degenerate
    /// edge's box pairs over its fixed pieces).
    Enclosure,
    /// Two faces leave an edge in one direction (within their spread): the order is past
    /// first order and no enclosure of the bends is built.
    Tangent,
    /// Two edges of a face lie along each other from one vertex they share to another: a
    /// line the solid touches itself along, or two sides of a face of no width there. The
    /// records are the same for both.
    Contact,
    /// The check could not separate the faces at their shared corner: their geometry there (the
    /// tangent plane, the curvatures over a ball round it and the edges' directions) does not
    /// prove they meet only at it (row `PF1213`). They may be tangent there; that is not proved.
    TangentCorner {
        /// The vertex.
        vertex: VertexId,
    },
}

impl core::fmt::Display for Why {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        f.write_str(match self {
            Self::Exhausted => "the budget ran out",
            Self::Ceiling => "the search reached its own limit with budget left",
            Self::Precision => "the pieces that keep the bracket open cannot be cut finer",
            Self::AtAllowance => "the gap is the allowance, to the width the bracket closed to",
            Self::Enclosure => "the enclosure cannot be made tighter by its own cuts",
            Self::Tangent => "two faces leave the edge in one direction",
            Self::Contact => "the edges lie along each other from one shared vertex to another",
            Self::TangentCorner { .. } => {
                "the check could not separate the faces at their shared corner"
            }
        })
    }
}

/// A question the check could not decide: the bracket reached, the allowance and why.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum Undecided {
    /// As [`Finding::EdgeOffFace`], undecided.
    EdgeOffFace {
        /// The edge.
        edge: EdgeId,
        /// The face.
        face: FaceId,
        /// The curve's distance from the surface, as far as it was bounded.
        gap: Bracket,
        /// The allowance.
        allowed: Length,
        /// Why.
        why: Why,
    },
    /// As [`Finding::PcurveOffEdge`], undecided.
    PcurveOffEdge {
        /// The edge.
        edge: EdgeId,
        /// The use, by its fin.
        fin: Fin,
        /// The bracket reached.
        gap: Bracket,
        /// The allowance.
        allowed: Length,
        /// Why.
        why: Why,
    },
    /// As [`Finding::VertexOffEdge`], undecided.
    VertexOffEdge {
        /// The vertex.
        vertex: VertexId,
        /// The edge.
        edge: EdgeId,
        /// The edge's parameter at that end.
        at: f64,
        /// The bracket.
        gap: Bracket,
        /// The allowance.
        allowed: Length,
        /// Why.
        why: Why,
    },
    /// As [`Finding::DegenerateEdge`], undecided.
    DegenerateEdge {
        /// The edge.
        edge: EdgeId,
        /// The bracket on the diameter.
        extent: Bracket,
        /// The allowance.
        allowed: Length,
        /// Why.
        why: Why,
    },
    /// A curve's gap to the whole of a procedural surface other than a blend's (which is
    /// exactly its NURBS net and takes the NURBS gaps), whose arm is not built
    /// ([`GapError::Procedural`](scx_surface::GapError::Procedural)); a pcurve's gap reads
    /// the net widened by its bound and is decided.
    Procedural {
        /// The edge.
        edge: EdgeId,
        /// The face.
        face: FaceId,
    },
    /// As [`Finding::EdgesWithinCoincidence`], undecided: a one-sided distance's bracket
    /// holds the allowance, or its search ended first (the bracket then is what it reached).
    EdgesWithinCoincidence {
        /// The lower edge.
        a: EdgeId,
        /// The higher edge.
        b: EdgeId,
        /// The bracket.
        gap: Bracket,
        /// The allowance.
        allowed: Length,
        /// Why.
        why: Why,
    },
    /// As [`Finding::EdgeAlongChain`], undecided: a one-sided distance's bracket holds the
    /// allowance, or its search ended first (the bracket then is what it reached).
    EdgeAlongChain {
        /// The edge.
        edge: EdgeId,
        /// The chain, from the edge's start.
        chain: [EdgeId; 2],
        /// The bracket.
        gap: Bracket,
        /// The allowance.
        allowed: Length,
        /// Why.
        why: Why,
    },
    /// As [`Finding::VerticesWithinCoincidence`], undecided: the distance's bracket holds
    /// the allowance.
    VerticesWithinCoincidence {
        /// The lower vertex.
        a: VertexId,
        /// The higher vertex.
        b: VertexId,
        /// The bracket.
        distance: Bracket,
        /// The allowance.
        allowed: Length,
        /// Why.
        why: Why,
    },
    /// As [`Finding::TubeNotClear`], undecided: no search proved the ball or tube clear
    /// of the entity or within it (a box that cannot be had, a piece too small to cut, the
    /// pair cap or the budget, or a neighbourhood that could not be told).
    TubeNotClear {
        /// The vertex or edge.
        entity: Entity,
        /// The face or edge.
        reaches: Entity,
        /// The bracket reached.
        distance: Bracket,
        /// The allowance.
        allowed: Length,
        /// Why.
        why: Why,
    },
    /// The geometry cannot be enclosed over the edge (a value overflows).
    NotFinite {
        /// The edge.
        edge: EdgeId,
        /// The face, where the gap was to one.
        face: Option<FaceId>,
    },
    /// As [`Finding::FacesCross`], undecided: the depth's bracket holds the allowance,
    /// or a face's boundary could not be enclosed ([`Why::Enclosure`], `depth` then
    /// `[0, inf)`).
    ///
    /// An entry is about places of the pair, not about the pair as a whole. Where two NURBS faces
    /// meet at a shallow contact that is not proved to cross, and are proved to cross at another
    /// place, the pair is here and in [`Findings::list`]: both are true. Where the other place is
    /// left open too, the pair is here twice.
    FacesCross {
        /// The lower face.
        a: FaceId,
        /// The higher face.
        b: FaceId,
        /// The bracket reached.
        depth: Bracket,
        /// The allowance.
        allowed: Length,
        /// Why.
        why: Why,
    },
    /// As [`Finding::ShellsTouch`], undecided: a contact within the allowance's band of the
    /// threshold, a boundary that could not be enclosed or a spent share.
    ShellsTouch {
        /// The lower face.
        a: FaceId,
        /// The higher face.
        b: FaceId,
        /// The allowance.
        allowed: Length,
        /// Why.
        why: Why,
    },
    /// Two faces whose boxes meet and whose intersection has no closed form, which the
    /// general intersector refused (`CF4`): a region it could not resolve, a march that
    /// stalled, a contact it has not built, a span it could not certify, or a procedural
    /// face. Whether they cross is not known.
    SsiRefused {
        /// The lower face.
        a: FaceId,
        /// The higher face.
        b: FaceId,
        /// The intersector's refusal (never its budget or its stop: those are
        /// [`Why::Exhausted`] and [`CheckError::Cancelled`]). Nor any refusal of a pair that
        /// lost a proof to the work it was granted: that pair is [`Undecided::FacesCross`] with
        /// [`Why::Exhausted`], or [`Why::Ceiling`] where the caller's share was the larger.
        cause: SsiError,
    },
    /// Two faces that share `edge` and leave it in one direction with bends that tie (the
    /// contact classifier's fold, 72 §14.37): which lies where near the edge is not known.
    FacesTangent {
        /// The lower face.
        a: FaceId,
        /// The higher face.
        b: FaceId,
        /// The edge.
        edge: EdgeId,
    },
    /// As [`Finding::LoopsCross`] and [`Finding::EdgesOverlap`], undecided: one entry for a
    /// pair of edges, with the first place that could not be told.
    LoopsCross {
        /// The face.
        face: FaceId,
        /// The lower edge.
        a: EdgeId,
        /// The higher edge.
        b: EdgeId,
        /// A point of `a` near the place.
        near: Point3,
        /// The two edges' reaches, summed.
        allowed: Length,
        /// Why.
        why: Why,
    },
    /// Under [`Scope::Full`], two edges of different loops of a plane face, with no
    /// vertex in common, that could not be proved at least a resolution apart.
    LoopContact {
        /// The face.
        face: FaceId,
        /// Indices in the face's loops, in the order of `edges`.
        loops: [usize; 2],
        /// The two edges, lower id first.
        edges: [EdgeId; 2],
        /// Why the separation could not be proved.
        why: Why,
    },
    /// As [`Finding::RadialOrder`], undecided over `at`: a piece the certificate could not
    /// close ([`Why::Precision`]), a spent share ([`Why::Exhausted`]), a geometry it could
    /// not enclose ([`Why::Enclosure`], `at` the whole interval) or faces tangent at the
    /// middle among three or more fins ([`Why::Tangent`], `at` the whole interval).
    RadialOrder {
        /// The edge.
        edge: EdgeId,
        /// The piece left.
        at: Ivl,
        /// Why.
        why: Why,
    },
    /// As [`Finding::FaceFolds`], undecided: the search proved neither that two sheets of the
    /// face lie over each other nor that one of its orientations is nowhere wider than the
    /// zone. A face drawn to a point between two wide halves turned opposite ways ends here, and a curved
    /// face whose search is not over at its work limit. A blend's face is not listed here: it
    /// owes [`Owed::BlendFaceFold`] in [`Findings::unchecked`].
    FaceFolds {
        /// The face.
        face: FaceId,
    },
    /// As [`Finding::InsideOut`], undecided: the budget ran out.
    InsideOut {
        /// The shell.
        shell: ShellId,
        /// Why.
        why: Why,
    },
    /// As [`Finding::ShellMisplaced`], undecided: the budget ran out.
    ShellMisplaced {
        /// The shell.
        shell: ShellId,
        /// Why.
        why: Why,
    },
    /// As [`Finding::CurveShape`], undecided.
    CurveShape {
        /// The edge.
        edge: EdgeId,
        /// Why.
        open: ShapeOpen,
    },
}

/// Runs `f` on a fresh budget of `cx`'s settings and notes the work it charged on
/// `cx.scratch` ([`Scratch::note_charged`](scx_brep::op::Scratch::note_charged)) however it
/// ends, so a caller metering its own budget across the check ([`Cx::metered`]) is charged
/// what the check spent, as for any operation (row `PF3426`).
fn charged<R>(cx: &mut Cx<'_>, f: impl FnOnce(&mut Cx<'_>, &mut Budget) -> R) -> R {
    let mut budget = cx.budget();
    let found = f(cx, &mut budget);
    cx.scratch.note_charged(budget.used());
    found
}

/// The work a check spent, in budget units.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
#[non_exhaustive]
pub struct Spent {
    /// The units charged. Not a budget that suffices for a [`check`]: each pair of faces is granted its
    /// share of what is left, so a check given this many units can leave pairs undecided that this one
    /// settled. It is one for [`faces_cross`].
    pub work: u64,
}

/// The faces' touch beside a vertex where one of them vanishes, read as a touch and not as
/// one surface (`cross` module doc, "A face vanishing at the vertex", rows `PF2606`,
/// `PF5286`): the vanishing blend's run from the vertex, every point of it proved within the
/// allowance of one of its supports on its own net, taken out of the pair's asks. Listed so
/// a reader sees the reading was taken.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub struct VanishingTouch {
    /// The lower face of the pair.
    pub a: FaceId,
    /// The higher face of the pair.
    pub b: FaceId,
    /// The vertex the face vanishes at.
    pub vertex: VertexId,
}

/// What [`check`] found.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub struct Findings {
    /// The defects, by kind and then id: the same list on every run.
    pub list: Vec<Finding>,
    /// The faults the body had before the edit and the edit left as they were or only trimmed, by
    /// kind and then id (row PF12554, 09 §6): [`Finding::WideEdge`], [`Finding::LooseEdge`],
    /// [`Finding::WideVertex`] and [`Finding::CurveShape`] on what the body before the edit has too,
    /// no wider there now. A warning, not a reason to refuse the edit. Filled only by a check that is
    /// given the body before the edit ([`check_edit`], [`check_since`], [`check_feature`]); every
    /// other check has them in [`Findings::list`].
    pub carried: Vec<Finding>,
    /// What could not be decided, by kind and then id. A body with any is not known to be
    /// clean; its length is the count of items left undecided (74 R6).
    /// A pair of faces can have entries here and in [`Findings::list`]
    /// ([`Undecided::FacesCross`]).
    pub undecided: Vec<Undecided>,
    /// What the body is made of.
    pub class: Class,
    /// The work spent.
    pub spent: Spent,
    /// The radius readings of tests 13 and 14 passed over as the definition's own knee where
    /// two faces cross nearly tangent ([`Knee`], PF2147): proved by the edge's certificate and
    /// the faces' closed forms, not defects. Empty outside [`Scope::Full`] and [`shapes`].
    /// The turns of tests 8, 13 and 14 that a crossing makes on a crease of one of its faces are
    /// here too, with the radius 0 (row PF11407).
    pub knees: Vec<Knee>,
    /// The shared regions read as a touch at a vanishing face's vertex ([`VanishingTouch`]),
    /// by pair. Empty outside the face pairs.
    pub vanishing_touches: Vec<VanishingTouch>,
    /// The gaps taken unproved from a [`Basis::Deferred`] record, by entity and then the
    /// proof each owes (the pin's `unchecked_faces`): only a check of an operation's own
    /// result ([`Scope::Feature`], [`Scope::Full`]) in a [`Cx`] under
    /// [`Proofs::Defer`](scx_num::cert::Proofs::Defer) takes one, where the record's accuracy
    /// is within the question's allowance and a screen sees no more than it (row `PF3242`).
    /// Empty under [`Proofs::Prove`](scx_num::cert::Proofs::Prove) and in every other scope.
    /// Such a check also lists each edge or vertex whose own record the operation marked
    /// [`Basis::Deferred`] (a face's skipped fit proof, `Cx::defer_at`, which no question of
    /// the check proves; row `PF3341`). Such a body is valid as far as the check went but not
    /// proved ([`Findings::is_proved`]). Under every mode, every scope, each edge or vertex
    /// whose record is [`Basis::Decided`](scx_num::cert::Basis::Decided) (a sampled
    /// decision's, research 105 §5.2) is listed too: accepted and checked as usual, not proved.
    /// A check at [`Scope::Feature`] in a cx that does not prove also lists each face of a
    /// face pair it left unasked, owing [`Owed::CrossPairs`] (row `PF3765`): whether those
    /// faces cross is not known, and never taken as checked. A check under
    /// [`Proofs::Sample`](scx_num::cert::Proofs::Sample) lists so each face of a pair it asked
    /// and could not settle (row `PF4322`), where Prove and Defer leave it in
    /// [`Findings::undecided`].
    /// Under Prove [`check_edit`] and [`check_since`] list so each edge they left unasked whose radial order the
    /// check of the body before left open, owing [`Owed::RadialOrderAtPoint`]. Where that check's result was not
    /// handed over, the outside region owes [`Owed::BaseOrdersNotGiven`], in one entry for all.
    /// Each face of a wall and a plane read as touching along tangent curves alone, where a meeting
    /// beside them is not ruled out, is listed in every mode and every scope that asks the pair,
    /// owing [`Owed::BesideTangent`] (row `PF7402`).
    /// Each edge whose curve's or trims' radius reading was passed as a true knee
    /// ([`Findings::knees`]) on a [`Basis::Sampled`] record owing `Owed::TracedSpan` (row
    /// PF3845), or at a crease's corner `Owed::ScxRetry` (row PF11407), is listed too: its accuracy is a
    /// sampled deviation, not a bound.
    /// In every mode, each blend's face whose search for folds was left open owes
    /// [`Owed::BlendFaceFold`] (row PF7199), and so does each that [`check_edit`] and
    /// [`check_since`] did not ask, the edit having left it as it was (row PF9283). Each face on an
    /// offset of a pole read by estimate owes [`Owed::LegacyPole`] (row PF7215): the rest is checked
    /// of the surface as it is defined. Under [`Scope::Full`] each shell too thin for a ray to tell
    /// which way it faces, or which side of another it lies on, owes [`Owed::ShellFacing`] (row
    /// PF9299).
    pub unchecked: Vec<(Entity, Owed)>,
    /// Whether a question ran out of its share of the budget that `undecided` does not say it
    /// of ([`Findings::ran_short`]).
    pub(crate) short: bool,
    /// Whether these are of a check of the whole of a result ([`Scope::Full`], [`Scope::Feature`]), which asks the
    /// radial orders and the pairs of edges, vertices and loops: only such a one says of a body that none is open
    /// ([`orders_left`]).
    own: bool,
    /// The faces whose pairs with others the check says nothing of, in id order: every other pair was asked, or is
    /// listed as open, wrong or owed. `None` where no pair was a question of it. Kept apart from `own`, as
    /// [`Scope::Feature`] asks the orders and no pair ([`Findings::leaves_pair`]).
    unpaired: Option<Vec<FaceId>>,
}

impl Findings {
    /// Whether nothing was found, a fault from before the edit included ([`Findings::carried`]),
    /// and nothing is undecided, among what the check proved. Under
    /// [`Proofs::Defer`](scx_num::cert::Proofs::Defer) it does not exclude a defect under a use
    /// listed in [`Findings::unchecked`]: that use's gap was taken as its record states, so a
    /// fault the operation's own sampler missed there (defer-review-1 measured 100+ zones) is
    /// reported clean. A caller that needs the body proved (an export, a reader of another's
    /// body) asks [`Findings::is_proved`] of a check at [`Scope::Full`], or checks again so under Prove.
    #[must_use]
    pub fn is_clean(&self) -> bool {
        self.list.is_empty() && self.carried.is_empty() && self.undecided.is_empty()
    }

    /// Whether the body is clean ([`Findings::is_clean`]) with nothing taken unproved
    /// ([`Findings::unchecked`] empty), of what the check asked under its scope and no more.
    ///
    /// [`check`] and [`check_edit`] under [`Scope::Feature`] ask no pair of faces, so a body whose faces cross can be
    /// proved there, with nothing in the result to say that the pairs were left out. A reader that needs the whole
    /// body proved (an export) asks this of a [`check`] at [`Scope::Full`].
    #[must_use]
    pub fn is_proved(&self) -> bool {
        self.is_clean() && self.unchecked.is_empty()
    }

    /// Whether a question ran out of its share of the budget ([`Undecided::ran_short`]), one
    /// a cx under `Proofs::Sample` files as owed and not as undecided (a pair of faces, an
    /// edge against itself) among them, and one open first for its geometry. A gap or a shape the pin's samples then answered is
    /// not: it has its answer.
    #[must_use]
    pub fn ran_short(&self) -> bool {
        self.short || self.undecided.iter().any(Undecided::ran_short)
    }

    /// Whether these say of all that [`Scope::Feature`] asks what is open, so that a check of an edit can go by them.
    fn is_given(&self) -> bool {
        self.own && (self.unchecked.iter()).all(|x| x.1 != Owed::BaseOrdersNotGiven)
    }

    /// The faces listed as owing a pair, in id order.
    fn pairs_owed(&self) -> BTreeSet<FaceId> {
        let owed = PAIRS_OWED.deferred();
        let of = |x: &(Entity, Owed)| match x.0 {
            Entity::Face(f) if Some(x.1) == owed => Some(f),
            _ => None,
        };
        self.unchecked.iter().filter_map(of).collect()
    }

    /// Whether every pair of faces is known to be clear: none unasked, wrong or undecided, and no debt that speaks of
    /// one ([`PairDebt`]).
    fn clears_pairs(&self) -> bool {
        self.unpaired.as_ref().is_some_and(Vec::is_empty)
            && !(self.unchecked.iter())
                .any(|x| matches!(x.0, Entity::Face(_)) && PairDebt::of(x.1).is_some())
            && !(self.list.iter().chain(&self.carried)).any(|f| f.pair().is_some())
            && !self.undecided.iter().any(|u| u.pair().is_some())
    }

    /// Whether the pair `(a, b)` is one these leave without an answer, `owed` being [`Findings::pairs_owed`].
    /// A pair found wrong or undecided has its own entry and is not one.
    fn leaves_pair(&self, owed: &BTreeSet<FaceId>, (a, b): FacePair) -> bool {
        let Some(out) = &self.unpaired else {
            return true;
        };
        (owed.contains(&a) && owed.contains(&b))
            || [a, b].iter().any(|f| out.binary_search(f).is_ok())
    }
}

impl Finding {
    /// The two faces of a fault between faces.
    pub(crate) const fn pair(&self) -> Option<FacePair> {
        match *self {
            Self::FacesCross { a, b, .. } | Self::ShellsTouch { a, b, .. } => Some((a, b)),
            _ => None,
        }
    }
}

impl Undecided {
    /// The two faces of an open question between faces.
    pub(crate) const fn pair(&self) -> Option<FacePair> {
        match *self {
            Self::FacesCross { a, b, .. }
            | Self::ShellsTouch { a, b, .. }
            | Self::SsiRefused { a, b, .. }
            | Self::FacesTangent { a, b, .. } => Some((a, b)),
            _ => None,
        }
    }
}

/// Only the faces-crossing part of [`check`] at [`Scope::Full`]: the pairs of faces that pass
/// through each other ([`Finding::FacesCross`], [`Undecided::FacesCross`]), with the body's
/// class. For a caller that reads nothing else (an offset's gate, whose result's gaps are its
/// own closed forms): the structure, gap, clearance and radial parts are not run. Reads only.
///
/// The work is charged to a fresh budget of `cx`'s settings. Unlike in [`check`], no pair's part of it
/// depends on what is left, so the work told ([`Findings::spent`]) is the budget to do it again on, and
/// one unit less is too few (row `PF13293`).
///
/// # Errors
///
/// [`CheckError::Exhausted`] when the budget runs out, whatever was found before;
/// [`CheckError::Cancelled`] when `cx.stop` is set. Neither says anything about the body.
pub fn faces_cross(body: &Brep, cx: &mut Cx<'_>) -> Result<Findings, CheckError> {
    cx.stop.check().map_err(|_| CheckError::Cancelled)?;
    charged(cx, |cx, budget| {
        let (class, _) = classify(body);
        let crossed = cross::run_pairs_gated(
            body,
            &cross::pairs(body),
            gaps::Lifts::SEARCHED,
            budget,
            cx.stop,
        )?;
        let mut list = crossed.list;
        let mut undecided = crossed.undecided;
        list.sort_by_key(gaps::finding_key);
        undecided.sort_by_key(gaps::undecided_key);
        Ok(Findings {
            list,
            carried: Vec::new(),
            undecided,
            class,
            spent: Spent {
                work: budget.used(),
            },
            knees: Vec::new(),
            vanishing_touches: crossed.touches,
            unchecked: listed(crossed.owed),
            short: false,
            own: false,
            unpaired: None,
        })
    })
}

/// [`faces_cross`] on the pairs of `body` that are not two faces of `kept`: for a caller that
/// carries some faces over unchanged (surface and loops) from a body already known to have no
/// two faces passing through each other, so that only pairs with a new or changed face can
/// cross (an offset's shell, whose outer faces are its input's). The pairs are
/// [`faces_cross`]'s (boxes meeting, the lower id first), less those two kept faces make;
/// which pairs are asked is decided from `kept` before any is. Reads only; the work is
/// charged to a fresh budget of `cx`'s settings as [`faces_cross`] charges it.
///
/// # Errors
///
/// As [`faces_cross`].
pub fn faces_cross_new(
    body: &Brep,
    kept: &BTreeSet<FaceId>,
    cx: &mut Cx<'_>,
) -> Result<Findings, CheckError> {
    cx.stop.check().map_err(|_| CheckError::Cancelled)?;
    charged(cx, |cx, budget| {
        let (class, _) = classify(body);
        let pairs: Vec<(FaceId, FaceId)> = cross::pairs(body)
            .into_iter()
            .filter(|(a, b)| !(kept.contains(a) && kept.contains(b)))
            .collect();
        let crossed = cross::run_pairs_gated(body, &pairs, gaps::Lifts::SEARCHED, budget, cx.stop)?;
        let mut list = crossed.list;
        let mut undecided = crossed.undecided;
        list.sort_by_key(gaps::finding_key);
        undecided.sort_by_key(gaps::undecided_key);
        Ok(Findings {
            list,
            carried: Vec::new(),
            undecided,
            class,
            spent: Spent {
                work: budget.used(),
            },
            knees: Vec::new(),
            vanishing_touches: crossed.touches,
            unchecked: listed(crossed.owed),
            short: false,
            own: false,
            unpaired: None,
        })
    })
}

/// The face pairs of `body` [`faces_cross_since`] asks: [`faces_cross`]'s pairs (boxes
/// meeting, the lower id first) with at least one face the edit from `base` could have moved
/// ([`Brep::changed_since`]: a face that differs, or a face at an edge or at the edges of a
/// vertex that differs). Every pair, as [`faces_cross`]'s, when the two bodies have different
/// resolutions. Decided from the records before any pair is asked.
#[must_use]
pub fn pairs_since(body: &Brep, base: &Brep) -> Vec<(FaceId, FaceId)> {
    split_since(body, body.changed_since(base).as_ref(), false).0
}

/// Those of [`pairs_since`]'s pairs `keep` answers for, for a caller that pays and may stop: no list of
/// the others is made. `keep` is asked in either order of the two faces, and twice of two faces the edit
/// both moved.
///
/// `pay` is told how many units are read next, before they are: what the compare of the two bodies' records
/// reads ([`Brep::changed_since_by`]), then, where a face could have moved, the boxes of the body
/// ([`Brep::read_boxes_by`]), each such face with its uses, each box its search comes to, and so each pair,
/// before `keep` is asked of it. The sum is the same whether or not earlier reads have filled any of it.
///
/// # Errors
///
/// The one `pay` gives, which ends the search.
pub fn pairs_since_by<E>(
    body: &Brep,
    base: &Brep,
    mut pay: impl FnMut(usize) -> Result<(), E>,
    keep: impl FnMut(scx_brep::Face<'_>, scx_brep::Face<'_>) -> bool,
) -> Result<Vec<(FaceId, FaceId)>, E> {
    match body.changed_since_by(base, &mut pay)? {
        None => {
            body.read_boxes_by(&mut pay)?;
            cross::pairs_at_by(body, body.faces(), pay, keep)
        }
        Some(since) => {
            let moved = crate::touched_faces_by(body, &since, &mut pay)?;
            if moved.is_empty() {
                return Ok(Vec::new());
            }
            body.read_boxes_by(&mut pay)?;
            let faces = moved.into_iter().filter_map(|id| body.face(id));
            cross::pairs_at_by(body, faces, pay, keep)
        }
    }
}

/// The faces of `body` the edit from `base` could have moved, in id order: a face that
/// differs ([`Brep::changed_since`]), or one at an edge or at the edges of a vertex that
/// differs. Every other face is `base`'s, its loops and the records round them bit for bit.
/// Every face when the two bodies have different resolutions. Each of [`pairs_since`]'s
/// pairs has one of these.
#[must_use]
pub fn faces_since(body: &Brep, base: &Brep) -> Vec<FaceId> {
    match body.changed_since(base) {
        Some(since) => crate::touched_faces(body, &since),
        None => body.faces().map(scx_brep::Face::id).collect(),
    }
}

/// A proved check only needs pairs touching a changed face. Where
/// skipped pairs must be reported as owed, partition the full set.
fn split_since(body: &Brep, since: Option<&Since>, owes: bool) -> (Vec<FacePair>, Vec<FacePair>) {
    let Some(since) = since else {
        return (cross::pairs(body), Vec::new());
    };
    let moved = crate::touched_faces(body, since);
    if !owes {
        let faces = moved.into_iter().filter_map(|id| body.face(id));
        return (cross::pairs_at(body, faces), Vec::new());
    }
    let moved: BTreeSet<_> = moved.into_iter().collect();
    cross::pairs(body)
        .into_iter()
        .partition(|(a, b)| moved.contains(a) || moved.contains(b))
}

/// The face-pair part of [`check`] at [`Scope::Full`] ([`Finding::FacesCross`],
/// [`Finding::ShellsTouch`] and their undecided), on the pairs an edit from `base` could have
/// changed ([`pairs_since`]): each face that differs from `base`'s, or sits at an edge or
/// vertex that differs, against every face its box meets. A pair of two faces the edit left
/// as they were is `base`'s pair, so it crosses in `body` only if it crossed in `base`; that is
/// not asked again, as [`contract_since`](crate::contract_since) does not read again what
/// `base` passed. Reads only; the work is charged to a fresh budget of `cx`'s settings as
/// [`faces_cross`] charges it.
///
/// # Errors
///
/// As [`faces_cross`].
pub fn faces_cross_since(
    body: &Brep,
    base: &Brep,
    cx: &mut Cx<'_>,
) -> Result<Findings, CheckError> {
    cx.stop.check().map_err(|_| CheckError::Cancelled)?;
    charged(cx, |cx, budget| {
        let (class, _) = classify(body);
        let pairs = pairs_since(body, base);
        let crossed = cross::run_pairs(body, &pairs, Touching::ShellsApart, budget, cx.stop)?;
        let mut list = crossed.list;
        let mut undecided = crossed.undecided;
        list.sort_by_key(gaps::finding_key);
        undecided.sort_by_key(gaps::undecided_key);
        Ok(Findings {
            list,
            carried: Vec::new(),
            undecided,
            class,
            spent: Spent {
                work: budget.used(),
            },
            knees: Vec::new(),
            vanishing_touches: crossed.touches,
            unchecked: listed(crossed.owed),
            short: false,
            own: false,
            unpaired: None,
        })
    })
}

/// [`faces_cross`] on the pairs of `body` in `pairs` (each asked the lower id first) and no
/// other: for a caller that chose them up front ([`pairs_since`], less the pairs its own
/// construction decided). Reads only; the work is charged to a fresh budget of `cx`'s
/// settings as [`faces_cross`] charges it.
///
/// # Errors
///
/// As [`faces_cross`].
pub fn faces_cross_of(
    body: &Brep,
    pairs: &BTreeSet<FacePair>,
    cx: &mut Cx<'_>,
) -> Result<Findings, CheckError> {
    faces_cross_of_capped(body, pairs, cross::PAIR_WORK, cx)
}

/// [`faces_cross_of`] with the most work one pair may spend given: for the tests, which reach
/// that limit on bodies whose pairs take far less than the check's own.
///
/// # Errors
///
/// As [`faces_cross_of`].
#[doc(hidden)]
pub fn faces_cross_of_capped(
    body: &Brep,
    pairs: &BTreeSet<FacePair>,
    cap: u64,
    cx: &mut Cx<'_>,
) -> Result<Findings, CheckError> {
    cx.stop.check().map_err(|_| CheckError::Cancelled)?;
    charged(cx, |cx, budget| {
        let (class, _) = classify(body);
        let pairs: Vec<FacePair> = pairs.iter().copied().collect();
        let crossed = cross::run_pairs_capped(
            body,
            &pairs,
            Touching::Unasked,
            March::PROVED,
            gaps::Lifts::SEARCHED,
            cross::Room::Shared { cap },
            budget,
            cx.stop,
        )?;
        let mut list = crossed.list;
        let mut undecided = crossed.undecided;
        list.sort_by_key(gaps::finding_key);
        undecided.sort_by_key(gaps::undecided_key);
        Ok(Findings {
            list,
            carried: Vec::new(),
            undecided,
            class,
            spent: Spent {
                work: budget.used(),
            },
            knees: Vec::new(),
            vanishing_touches: crossed.touches,
            unchecked: listed(crossed.owed),
            short: false,
            own: false,
            unpaired: None,
        })
    })
}

/// [`faces_cross`] on the pairs of `body` that `keep` takes (boxes meeting, the lower id
/// first), with each band's trims read at the pin's trim samples: the sampled arm of the
/// decision site `GateLiftSampled` (row `PF4905`, an offset's gate under `Proofs::Sample`).
/// Where a band along a shared edge measures how far a face's trim lies from the edge (its
/// records under the use's allowance), a costly use (a NURBS curve, or a NURBS or procedural
/// surface) takes the pin's `sampled_trim_gap` reading, doubled, where within the allowance,
/// in place of the certified search; any other use is searched as [`faces_cross`] searches it.
/// So a crossing found or missed is what those samples allow. Which pairs are asked is decided
/// by `keep` before any is. Reads only; the work is charged to a fresh budget of `cx`'s
/// settings as [`faces_cross`] charges it.
///
/// # Errors
///
/// As [`faces_cross`].
pub fn faces_cross_lifted(
    body: &Brep,
    keep: impl Fn(FaceId, FaceId) -> bool,
    lic: &Licence<'_>,
    cx: &mut Cx<'_>,
) -> Result<Unproved<Findings>, CheckError> {
    cx.stop.check().map_err(|_| CheckError::Cancelled)?;
    let lifts = gaps::Lifts::sampled(lic);
    let found = charged(cx, |cx, budget| {
        let (class, _) = classify(body);
        let pairs: Vec<(FaceId, FaceId)> = cross::pairs(body)
            .into_iter()
            .filter(|&(a, b)| keep(a, b))
            .collect();
        let crossed = cross::run_pairs_gated(body, &pairs, lifts, budget, cx.stop)?;
        let mut list = crossed.list;
        let mut undecided = crossed.undecided;
        list.sort_by_key(gaps::finding_key);
        undecided.sort_by_key(gaps::undecided_key);
        Ok(Findings {
            list,
            carried: Vec::new(),
            undecided,
            class,
            spent: Spent {
                work: budget.used(),
            },
            knees: Vec::new(),
            vanishing_touches: crossed.touches,
            unchecked: listed(crossed.owed),
            short: false,
            own: false,
            unpaired: None,
        })
    })?;
    Ok(lic.unproved(found))
}

/// Whether [`faces_cross_lifted`] reads any use of `body` by samples: a curve edge that is a
/// NURBS curve, or used by a NURBS or procedural face. Decided from the geometry alone, before
/// anything is asked: a caller's fork takes its sampled arm only where it can differ.
#[must_use]
pub fn lifts_by_samples(body: &Brep) -> bool {
    gaps::lifts_by_samples(body)
}

/// [`faces_cross`] on the pairs of `body` that are not in `decided`: for a caller that has
/// already decided some pairs by its own construction before building the body (a thickened
/// sheet's two layers of one surface, proved apart by its sweep, row `PF1465`). The pairs are
/// [`faces_cross`]'s (boxes meeting, the lower id first) less those `decided` names, in
/// either order; which pairs are asked is decided from `decided` before any is. Reads only;
/// the work is charged to a fresh budget of `cx`'s settings as [`faces_cross`] charges it.
///
/// # Errors
///
/// As [`faces_cross`].
pub fn faces_cross_except(
    body: &Brep,
    decided: &BTreeSet<(FaceId, FaceId)>,
    cx: &mut Cx<'_>,
) -> Result<Findings, CheckError> {
    cx.stop.check().map_err(|_| CheckError::Cancelled)?;
    charged(cx, |cx, budget| {
        let (class, _) = classify(body);
        let pairs: Vec<(FaceId, FaceId)> = cross::pairs(body)
            .into_iter()
            .filter(|&(a, b)| !decided.contains(&(a, b)) && !decided.contains(&(b, a)))
            .collect();
        let crossed = cross::run_pairs_gated(body, &pairs, gaps::Lifts::SEARCHED, budget, cx.stop)?;
        let mut list = crossed.list;
        let mut undecided = crossed.undecided;
        list.sort_by_key(gaps::finding_key);
        undecided.sort_by_key(gaps::undecided_key);
        Ok(Findings {
            list,
            carried: Vec::new(),
            undecided,
            class,
            spent: Spent {
                work: budget.used(),
            },
            knees: Vec::new(),
            vanishing_touches: crossed.touches,
            unchecked: listed(crossed.owed),
            short: false,
            own: false,
            unpaired: None,
        })
    })
}

/// Only the part of [`check`] at [`Scope::Full`] that asks each face whether its own edges
/// cross or lie along each other ([`Finding::LoopsCross`], [`Finding::EdgesOverlap`],
/// [`Undecided::LoopsCross`]), with the body's class. Reads only; the work is charged to a
/// fresh budget of `cx`'s settings.
///
/// # Errors
///
/// As [`faces_cross`].
pub fn loops_cross(body: &Brep, cx: &mut Cx<'_>) -> Result<Findings, CheckError> {
    cx.stop.check().map_err(|_| CheckError::Cancelled)?;
    charged(cx, |cx, budget| {
        let (class, _) = classify(body);
        let Found {
            mut list,
            mut undecided,
            short,
            ..
        } = loops::run(body, None, None, budget, cx.stop)?;
        list.sort_by_key(gaps::finding_key);
        undecided.sort_by_key(gaps::undecided_key);
        Ok(Findings {
            list,
            carried: Vec::new(),
            undecided,
            class,
            spent: Spent {
                work: budget.used(),
            },
            knees: Vec::new(),
            vanishing_touches: Vec::new(),
            unchecked: Vec::new(),
            short,
            own: false,
            unpaired: None,
        })
    })
}

/// Only the faces-crossing part of [`check`] at [`Scope::Full`], and only for the pairs
/// given (each asked once, the lower id first, as [`faces_cross`] asks it): for a caller that
/// knows which faces are new (a blend's room check, research 80 row `BL40`). The findings
/// are [`Finding::FacesCross`] and the undecided [`Undecided::FacesCross`], in
/// [`faces_cross`]'s order; a pair naming a face the body lacks is skipped. Reads only.
///
/// The work is charged to `budget`, shared over the pairs as [`check`] shares it.
///
/// # Errors
///
/// [`CheckError::Exhausted`] when the budget runs out, [`CheckError::Cancelled`] when `stop`
/// is set. Neither says anything about the body.
pub fn faces_cross_pairs(
    body: &Brep,
    pairs: &[(FaceId, FaceId)],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Vec<Finding>, Vec<Undecided>), CheckError> {
    faces_cross_pairs_marched(body, pairs, March::PROVED, budget, stop)
}

/// [`faces_cross_pairs`] with the general intersector's march `march`: the same answer under
/// [`March::PROVED`]. Under [`March::sampled`] (made only with a fork's licence) each branch
/// it traces is taken by the pin's span test instead of proved, so a finding or its absence is
/// what those samples read: the caller's fork marks what it decides from it (a blend's room
/// check under `Proofs::Sample`, decision site `RoomCross`, row `PF3871`).
///
/// # Errors
///
/// As [`faces_cross_pairs`].
pub fn faces_cross_pairs_marched(
    body: &Brep,
    pairs: &[(FaceId, FaceId)],
    march: March,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Vec<Finding>, Vec<Undecided>), CheckError> {
    pairs_asked(body, pairs, Touching::Unasked, march, budget, stop)
}

/// [`faces_touch_pairs`] with no pair granted over `cap` units: a pair that would take more is
/// left undecided ([`Why::Ceiling`]), whatever is left of `budget`. For a caller that has the body
/// either way and says what was left open.
///
/// Each pair given costs a unit before any is asked, one naming a face the body lacks too, and `stop` is
/// polled at each: the list is read through once for its faces.
///
/// # Errors
///
/// As [`faces_cross_pairs`]; [`CheckError::Exhausted`] where `budget` does not pay for the list.
pub fn faces_touch_pairs_within(
    body: &Brep,
    pairs: &[(FaceId, FaceId)],
    cap: u64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Vec<Finding>, Vec<Undecided>), CheckError> {
    stop.check().map_err(|_| CheckError::Cancelled)?;
    let (touch, march, lifts) = (Touching::Any, March::PROVED, gaps::Lifts::SEARCHED);
    let room = cross::Room::Shared {
        cap: cap.min(cross::PAIR_WORK),
    };
    let mut asked = Vec::new();
    for &(a, b) in pairs {
        stop.check().map_err(|_| CheckError::Cancelled)?;
        budget
            .charge(1)
            .map_err(|e| CheckError::Exhausted { limit: e.limit })?;
        if body.face(a).is_some() && body.face(b).is_some() {
            asked.push((a, b));
        }
    }
    let found = cross::run_pairs_capped(body, &asked, touch, march, lifts, room, budget, stop)?;
    Ok(in_order(found))
}

/// What [`faces_cross_each`] says: the findings, the undecided, and the faces that owe a pair taken on
/// samples by what they owe.
pub type CrossedEach = (Vec<Finding>, Vec<Undecided>, Vec<(Entity, Owed)>);

/// [`faces_cross_pairs`] of `pairs` with `each` units for every one of them, whatever is left of
/// `budget`: a pair that would take more is left undecided ([`Why::Ceiling`]), and one the budget
/// does not pay for ends the ask. So the answer is the same on every budget it comes out on. For a
/// caller that reports its work as the budget to do it again on.
///
/// `budget` pays, all as it goes, for each pair: a unit to copy it from the set, where `stop` is
/// polled too; a unit to make its faces ready; and, coming to it, the loops, uses and poles of its two
/// faces, a unit for every 64 pairs of their uses, and the work its search did. A pair naming a face
/// the body lacks costs the two units alone. With the findings and the undecided come the faces a pair of which
/// was taken on samples, by what they owe ([`Findings::unchecked`]).
///
/// # Errors
///
/// [`CheckError::Exhausted`] where `budget` ran out, whatever was found before;
/// [`CheckError::Cancelled`] when `stop` is set.
pub fn faces_cross_each(
    body: &Brep,
    pairs: &BTreeSet<FacePair>,
    each: u64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<CrossedEach, CheckError> {
    stop.check().map_err(|_| CheckError::Cancelled)?;
    let (touch, march, lifts) = (Touching::Unasked, March::PROVED, gaps::Lifts::SEARCHED);
    let room = cross::Room::Each(each.min(cross::PAIR_WORK));
    let mut asked = Vec::new();
    for &pair in pairs {
        stop.check().map_err(|_| CheckError::Cancelled)?;
        budget
            .charge(1)
            .map_err(|e| CheckError::Exhausted { limit: e.limit })?;
        asked.push(pair);
    }
    let mut found = cross::run_pairs_capped(body, &asked, touch, march, lifts, room, budget, stop)?;
    let owed = listed(std::mem::take(&mut found.owed));
    let (list, undecided) = in_order(found);
    Ok((list, undecided, owed))
}

/// The findings and the undecided of `found`, each in [`faces_cross`]'s order.
fn in_order(found: Found) -> (Vec<Finding>, Vec<Undecided>) {
    let (mut list, mut undecided) = (found.list, found.undecided);
    list.sort_by_key(gaps::finding_key);
    undecided.sort_by_key(gaps::undecided_key);
    (list, undecided)
}

/// The findings and the undecided of the given pairs, each in [`faces_cross`]'s order.
fn pairs_asked(
    body: &Brep,
    pairs: &[(FaceId, FaceId)],
    touch: Touching,
    march: March,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Vec<Finding>, Vec<Undecided>), CheckError> {
    stop.check().map_err(|_| CheckError::Cancelled)?;
    let crossed = cross::run_pairs_marched(body, pairs, touch, march, budget, stop)?;
    Ok(in_order(crossed))
}

/// [`faces_cross_pairs`], and of each pair that shares no edge and does not cross, whether it
/// touches where no vertex the two share holds it, whatever their shells: the test [`check`]
/// makes of shells apart ([`Finding::ShellsTouch`], [`Undecided::ShellsTouch`]). For a caller
/// joining bodies, to which faces that meet only on the boundary of one tell that one runs into
/// the other (a sheet down through an edge of a solid, row `PF6547`).
///
/// A pair that shares an edge is asked only whether it crosses: a contact of the two elsewhere,
/// along another edge of one of them, is not looked for.
///
/// # Errors
///
/// As [`faces_cross_pairs`].
pub fn faces_touch_pairs(
    body: &Brep,
    pairs: &[(FaceId, FaceId)],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Vec<Finding>, Vec<Undecided>), CheckError> {
    pairs_asked(body, pairs, Touching::Any, March::PROVED, budget, stop)
}

/// Checks `body` over `scope`. Reads only: the body and the document are as they were. In
/// `cx.scratch` the check notes the work it charged, as an operation's is
/// ([`Findings::spent`]; row `PF3426`), so a caller metering its own budget ([`Cx::metered`])
/// is charged it and can bound or cancel the check as any operation (row `PF3380`: the
/// shared corners' pole reads charge one unit a cell and piece and poll the stop too), and
/// keeps memo entries (row `PF4571`, the pin's incremental check): each NURBS or procedural
/// surface's health verdict, by its record bits. A later check in the same scratch that meets
/// the same surface (kept by an operation, renumbered, copied, in this body or a later one)
/// reads the verdict back and charges its recorded work, so the findings, the work spent and
/// where a short budget stops are the same warm or cold. A caller checking each feature of a
/// history keeps one scratch across the features
/// ([`Scratch::end_pass`](scx_brep::op::Scratch::end_pass) per rebuild).
///
/// The work is charged to a fresh budget of `cx`'s settings: one unit per edge use for the
/// structure, one per vertex and one per vertex pair tested for clearance, one per piece pair
/// a ball or tube past the ratio limit is searched over, then each edge in id order gets an equal share of what is left for its gaps
/// (74 R6), one unit per point evaluated; an edge that spends its share is listed as
/// undecided with what it reached, and its unspent share passes to the edges after it.
/// The radial order then shares what is left the same way over the edges with two fins or
/// more, one unit per fin's normal enclosed over a piece. The loops' nesting
/// charges one unit per containment it asks. Under [`Scope::Full`] the face
/// pairs, then the faces' own edges, then the edges' NURBS curves share what is left in
/// turn (the UV trims charge one unit per reading between the last two); [`Scope::Feature`]
/// skips the face pairs and runs the rest so.
///
/// # Errors
///
/// [`CheckError::Exhausted`] when the budget runs out in the structure part,
/// [`CheckError::Cancelled`] when `cx.stop` is set. Neither says anything about the body.
pub fn check(body: &Brep, cx: &mut Cx<'_>, scope: Scope) -> Result<Findings, CheckError> {
    check_proved(body, &[], cx, scope)
}

/// The proofs an operation deferred onto an edge's or a vertex's own record
/// ([`Basis::Deferred`]), by entity: a face- or body-level deferral (`Cx::defer_at`, a fitted
/// net's distance from the exact surface it stands for, `Owed::OffsetFit`, `Owed::FitWithin`)
/// goes on the first free edge's record (`Brep::owe`), and no question of the check proves
/// it (an edge's own gap is proved whatever its basis, so it says nothing of the face's fit).
/// A check of the operation's own result under `Proofs::Defer` lists them in
/// [`Findings::unchecked`] beside the use gaps it took as stated (row `PF3341`): the same
/// entities `scx_brep::op::deferred` lists for own records. Under [`Scope::Feature`] with a
/// base, only on the edges the edit changed (`only`) and their ends, as the gaps are scoped.
fn own_deferrals(body: &Brep, only: Option<&[EdgeId]>) -> Vec<(Entity, Owed)> {
    let mut out = Vec::new();
    let mut ends: BTreeSet<VertexId> = BTreeSet::new();
    for e in body.edges() {
        if only.is_some_and(|only| !only.contains(&e.id())) {
            continue;
        }
        let owed = e
            .accuracy()
            .into_iter()
            .flat_map(|r| r.basis.debts().deferred());
        out.extend(owed.map(|owed| (Entity::Edge(e.id()), owed)));
        ends.insert(e.start().id());
        ends.insert(e.end().id());
    }
    for v in body.vertices() {
        if only.is_some() && !ends.contains(&v.id()) {
            continue;
        }
        let owed = v
            .accuracy()
            .into_iter()
            .flat_map(|r| r.basis.debts().deferred());
        out.extend(owed.map(|owed| (Entity::Vertex(v.id()), owed)));
    }
    out
}

/// What `body` owes of the pairs a local edit before this one left undecided ([`Owed::EditPairs`]), where `base`
/// owed it already: none of them is asked again for an edit elsewhere, and none is proved by that. The debt stays on
/// the body through its edits ([`Brep::noted`]).
fn pairs_left(body: &Brep, base: &Brep) -> Vec<(Entity, Owed)> {
    let is_owed = |b: &Brep| b.noted().iter().any(|n| n.owes() == Some(Owed::EditPairs));
    if !is_owed(base) || !is_owed(body) {
        return Vec::new();
    }
    let of = |w: Warning| match w.kind {
        WarningKind::Sampled { owed } if owed == Owed::EditPairs => Some((w.entity, owed)),
        _ => None,
    };
    let all = scx_brep::op::marked(Vec::new(), body);
    all.into_iter().filter_map(of).collect()
}

/// What a check that proves owes of the radial orders of `body`'s curve edges with two fins or more that are not in
/// `asked` in id order ([`Owed::RadialOrderAtPoint`]). With `earlier`, what the check of the body before found, each
/// of those edges whose order was left open there: undecided, owed or wrong. A check that does not prove lists every
/// such edge itself ([`radial::run`]).
///
/// Without `earlier` nobody can say what was open of all that is left unasked, and the outside region owes that in
/// one entry ([`Owed::BaseOrdersNotGiven`]). So it does where `earlier` has that entry itself, or is of a check that
/// did not ask it all ([`Findings::own`]). A check that does not prove has that entry only where it lists no edge:
/// on a body of loose sheets. There is none where the edit made or changed every edge.
// perf: one pass over the edges, no geometry, paid for before it ([`checked`])
fn orders_left(
    body: &Brep,
    asked: &[EdgeId],
    earlier: Option<&Findings>,
    proves: bool,
    stop: &Stop,
) -> Result<Vec<(Entity, Owed)>, CheckError> {
    stop.check().map_err(|_| CheckError::Cancelled)?;
    let Some(owed) = ORDER_OWED.deferred() else {
        return Ok(Vec::new());
    };
    let is_left = |e: &scx_brep::Edge<'_>| asked.binary_search(&e.id()).is_err();
    // every face has an edge, so none is left alone either
    if !body.edges().any(|e| is_left(&e)) {
        return Ok(Vec::new());
    }
    let left: Vec<EdgeId> = (body.edges())
        .filter(|e| e.fins().len() >= 2 && matches!(e.shape(), EdgeShape::Curve { .. }))
        .filter(is_left)
        .map(scx_brep::Edge::id)
        .collect();
    let mut open: BTreeSet<EdgeId> = BTreeSet::new();
    let handed = earlier.is_some_and(Findings::is_given);
    if let Some(f) = earlier {
        open.extend(f.undecided.iter().filter_map(|u| match u {
            Undecided::RadialOrder { edge, .. } => Some(*edge),
            _ => None,
        }));
        open.extend(f.list.iter().filter_map(|x| match x {
            Finding::RadialOrder { edge, .. } => Some(*edge),
            _ => None,
        }));
        open.extend(f.unchecked.iter().filter_map(|x| match x {
            (Entity::Edge(e), o) if *o == owed => Some(*e),
            _ => None,
        }));
    }
    // a check that does not prove has listed every one of `left`
    let is_listed = !proves && !left.is_empty();
    let mut out: Vec<(Entity, Owed)> = (left.into_iter())
        .filter(|e| proves && open.contains(e))
        .map(|e| (Entity::Edge(e), owed))
        .collect();
    if !handed && !is_listed {
        let outside = body.regions().find(|r| r.is_outside());
        out.extend(outside.map(|r| (Entity::Region(r.id()), Owed::BaseOrdersNotGiven)));
    }
    Ok(out)
}

/// Each face of `body` whose surface is defined on an estimate, with what it owes
/// ([`scx_surface::Surface::rests_on`], row PF7215): what the check proves of it, it proves of the
/// surface so defined.
fn on_estimates(body: &Brep) -> Vec<(Entity, Owed)> {
    body.faces()
        .filter_map(|f| Some((Entity::Face(f.id()), f.surface().rests_on()?)))
        .collect()
}

/// Each face of `unasked`, the face pairs a check at [`Scope::Feature`] did not ask, owing
/// [`Owed::CrossPairs`] (row PF3765): whether it crosses the other face of each such pair is
/// unproved, never taken as checked. The pairs owed are those of [`faces_cross`] whose two
/// faces are both listed and that the check did not ask.
pub(crate) fn owed_pairs(unasked: &[FacePair]) -> Vec<(Entity, Owed)> {
    let Some(owed) = PAIRS_OWED.deferred() else {
        return Vec::new();
    };
    let faces: BTreeSet<FaceId> = unasked.iter().flat_map(|&(a, b)| [a, b]).collect();
    faces.into_iter().map(|f| (Entity::Face(f), owed)).collect()
}

/// What the crossing test's answers owe ([`Findings::unchecked`]), each once, in order.
pub(crate) fn listed(owed: Vec<(FaceId, PairDebt)>) -> Vec<(Entity, Owed)> {
    let at = |(f, debt): (FaceId, PairDebt)| Some((Entity::Face(f), debt.owed()?));
    let mut owed: Vec<_> = owed.into_iter().filter_map(at).collect();
    owed.sort();
    owed.dedup();
    owed
}

/// Each face of a pair the crossing test asked and could not settle, owing
/// [`Owed::CrossPairs`], from `open`, the face pairs' undecided items ([`Undecided::FacesCross`],
/// [`Undecided::ShellsTouch`], [`Undecided::SsiRefused`], [`Undecided::FacesTangent`]), and
/// the items of `open` of any other kind, kept undecided. The face-pair site's Sample arm (row
/// PF4322, Brett 12-15, extending PF3765 from the unasked pairs to the unsettled ones): the
/// pin's check asks no face pair at any level, so under `Proofs::Sample` such a pair is owed,
/// as an unasked one is, rather than undecided. Prove and Defer keep it undecided, and a proved
/// crossing ([`Finding::FacesCross`]) stays a finding in every mode.
// perf: none added; the pairs are asked as under Prove, only their open answers are filed.
fn owed_open_pairs(open: Vec<Undecided>) -> (Vec<(Entity, Owed)>, Vec<Undecided>) {
    let Some(owed) = PAIRS_OWED.deferred() else {
        return (Vec::new(), open);
    };
    let mut faces = BTreeSet::new();
    let mut rest = Vec::new();
    for u in open {
        match u {
            Undecided::FacesCross { a, b, .. }
            | Undecided::ShellsTouch { a, b, .. }
            | Undecided::SsiRefused { a, b, .. }
            | Undecided::FacesTangent { a, b, .. } => faces.extend([a, b]),
            other => rest.push(other),
        }
    }
    let owed = faces.into_iter().map(|f| (Entity::Face(f), owed)).collect();
    (owed, rest)
}

/// The basis of the face pairs a check at [`Scope::Feature`] leaves unasked in a cx that does
/// not prove (row PF3765): a bound site, deferred, owing [`Owed::CrossPairs`], which the
/// face-pair part of [`Scope::Full`] proves later on the body as built. Its kind is what
/// [`Findings::unchecked`] lists each face of such a pair under.
pub const PAIRS_OWED: Basis = Basis::Deferred {
    owed: Owed::CrossPairs,
};

/// The basis of a radial order nobody asked: a bound site, deferred, owing [`Owed::RadialOrderAtPoint`], which
/// [`Scope::Full`] proves later on the body as built.
pub(crate) const ORDER_OWED: Basis = Basis::Deferred {
    owed: Owed::RadialOrderAtPoint,
};

/// How many edges or entries of a list a unit of work pays to look over.
const LOOKS: usize = 64;

/// The gaps alone of [`check`] (the pin's `Bad Gap` tests, `SmBrep::Test #0` to `#4`, as
/// its `heal::bad_gaps` asks them): each edge against its faces, its uses and its vertices
/// and its own extent, and under [`Scope::Full`] the ratio limit, with [`check`]'s
/// allowances and budget shares. No structure, clearance, radial or crossing test is asked,
/// so a caller that only needs the gaps does not pay for those. `class` is the body's.
///
/// # Errors
///
/// [`CheckError::Cancelled`] when `cx.stop` is set; [`CheckError::Exhausted`] is never
/// given (an edge that spends its share is listed as undecided).
pub fn gaps(body: &Brep, cx: &mut Cx<'_>, scope: Scope) -> Result<Findings, CheckError> {
    cx.stop.check().map_err(|_| CheckError::Cancelled)?;
    charged(cx, |cx, budget| {
        let found = gaps::run(
            body,
            scope,
            &[],
            None,
            gaps::DeferredRecords::Prove,
            gaps::OpenGaps::Undecided,
            budget,
            cx.stop,
        )?;
        let (mut list, mut undecided) = (found.list, found.undecided);
        list.sort_by_key(gaps::finding_key);
        undecided.sort_by_key(gaps::undecided_key);
        Ok(Findings {
            list,
            carried: Vec::new(),
            undecided,
            class: classify(body).0,
            spent: Spent {
                work: budget.used(),
            },
            knees: Vec::new(),
            vanishing_touches: Vec::new(),
            unchecked: on_estimates(body),
            short: false,
            own: false,
            unpaired: None,
        })
    })
}

/// The gaps of the edges `edges` alone, as [`gaps`] asks them of each edge under
/// [`Scope::Full`] (against its faces, its uses, its vertices and its own extent; no ratio
/// limit): what an edit of those edges must leave clean, asked without paying for the rest
/// of the body. An id the body does not have is passed over. `class` is the body's.
///
/// # Errors
///
/// As [`gaps`].
pub fn edge_gaps(body: &Brep, edges: &[EdgeId], cx: &mut Cx<'_>) -> Result<Findings, CheckError> {
    cx.stop.check().map_err(|_| CheckError::Cancelled)?;
    charged(cx, |cx, budget| {
        let found = gaps::run_on(body, edges, budget, cx.stop)?;
        let (mut list, mut undecided) = (found.list, found.undecided);
        list.sort_by_key(gaps::finding_key);
        undecided.sort_by_key(gaps::undecided_key);
        Ok(Findings {
            list,
            carried: Vec::new(),
            undecided,
            class: classify(body).0,
            spent: Spent {
                work: budget.used(),
            },
            knees: Vec::new(),
            vanishing_touches: Vec::new(),
            unchecked: Vec::new(),
            short: false,
            own: false,
            unpaired: None,
        })
    })
}

/// The shape tests alone of [`check`]'s [`Scope::Full`] (the pin's curve check, tests 1 to 15
/// of `SmBSplineCurve::AssertValid` on each edge's NURBS curve, [`Finding::CurveShape`], and
/// tests 11 and 13 on each use's NURBS UV trim, [`Finding::TrimShape`]), on the edges
/// `edges` and their uses (every edge where it is empty). Where [`check`] lists an edge
/// curve's first failure, this lists every one the curve check proves
/// ([`ShapeCheck::failures`](scx_curve::ShapeCheck::failures): one per run for tests 12
/// and 14), as the pin's cusp heal reads each failing parameter (`heal::curve_cusps`). The
/// repair reading keeps the size-based radius test on NURBS curves and trims (PF4510).
/// The resolution comparison for exact conics belongs to the body check alone.
/// No gap, structure or crossing test is asked.
/// `class` is the body's.
///
/// A sharp turn where the edge crosses a crease of one of its faces, which [`check`] passes over
/// (row PF11407), is listed here: the cusp heal cuts the edge there.
///
/// # Errors
///
/// [`CheckError::Cancelled`] when `cx.stop` is set; [`CheckError::Exhausted`] is never
/// given (an edge that spends its share is listed as undecided; the trims' readings charge
/// the budget as [`check`]'s do).
pub fn shapes(body: &Brep, edges: &[EdgeId], cx: &mut Cx<'_>) -> Result<Findings, CheckError> {
    cx.stop.check().map_err(|_| CheckError::Cancelled)?;
    charged(cx, |cx, budget| {
        let only = (!edges.is_empty()).then_some(edges);
        let mut knees = Vec::new();
        let mut list = trims::run_on(
            body, cx.scratch, only, None, &mut knees, budget, cx.stop, None,
        )?;
        let proofs = cx.settings.proofs;
        let shaped = curves::run_on(
            body, cx.scratch, only, None, proofs, &mut knees, budget, cx.stop,
        )?;
        list.extend(shaped.list);
        let mut undecided = shaped.undecided;
        list.sort_by_key(gaps::finding_key);
        undecided.sort_by_key(gaps::undecided_key);
        let mut unchecked = crate::knee::sampled_knees(body, &knees);
        // the edges whose tests 12 and 14 the pin's sampled minimiser read (row PF4439)
        unchecked.extend(
            shaped
                .unchecked
                .iter()
                .map(|&(e, owed)| (Entity::Edge(e), owed)),
        );
        unchecked.sort();
        unchecked.dedup();
        Ok(Findings {
            list,
            carried: Vec::new(),
            undecided,
            class: classify(body).0,
            spent: Spent {
                work: budget.used(),
            },
            knees,
            vanishing_touches: Vec::new(),
            unchecked,
            short: false,
            own: false,
            unpaired: None,
        })
    })
}

/// The certified test 14 failures of the edges `edges` (none where it is empty): every
/// [`Finding::CurveShape`] radius failure [`shapes`] lists under
/// [`Proofs::Prove`](scx_num::cert::Proofs::Prove), one a run (the first place the run's
/// radius is proved below the tolerance, the stretch a stopped end clears passed), whatever
/// `cx`'s mode, by edge and then parameter. The cusp heal's one selection of where to cut
/// (row PF5700): under [`Proofs::Sample`](scx_num::cert::Proofs::Sample) [`shapes`] lists the
/// pin's sampled least radius, one an edge, which places no run's cut. An edge whose reading
/// is undecided or spends its share lists nothing. With the failures, the work the reading
/// spent (charged on `cx.scratch` as every check's), for a caller that reports its work to
/// add once (row PF5700).
///
/// # Errors
///
/// [`CheckError::Cancelled`] when `cx.stop` is set.
pub fn radius_failures(
    body: &Brep,
    edges: &[EdgeId],
    cx: &mut Cx<'_>,
) -> Result<(Vec<(EdgeId, f64)>, Spent), CheckError> {
    radius_failures_read(body, edges, cx).map(|(out, spent, _)| (out, spent))
}

/// The failures of [`radius_failures`], its work and whether a share was spent.
type RadiusRead = (Vec<(EdgeId, f64)>, Spent, bool);

/// [`radius_failures`], and whether an edge's reading spent its share of the budget (it lists
/// nothing, as there): a caller that must finish the reading it selected reads that as the
/// budget's end (row `PF6211`), not as an edge with no failure.
///
/// # Errors
///
/// As [`radius_failures`].
pub fn radius_failures_read(
    body: &Brep,
    edges: &[EdgeId],
    cx: &mut Cx<'_>,
) -> Result<RadiusRead, CheckError> {
    cx.stop.check().map_err(|_| CheckError::Cancelled)?;
    if edges.is_empty() {
        return Ok((Vec::new(), Spent::default(), false));
    }
    charged(cx, |cx, budget| {
        let mut knees = Vec::new();
        let shaped = curves::run_on(
            body,
            cx.scratch,
            Some(edges),
            None,
            scx_num::cert::Proofs::Prove,
            &mut knees,
            budget,
            cx.stop,
        )?;
        let mut out: Vec<(EdgeId, f64)> = shaped
            .list
            .iter()
            .filter_map(|f| match *f {
                Finding::CurveShape {
                    edge,
                    test: ShapeTest::Radius,
                    at,
                } => Some((edge, at)),
                _ => None,
            })
            .collect();
        out.sort_by(|a, b| a.0.cmp(&b.0).then(a.1.total_cmp(&b.1)));
        let spent_share = shaped.undecided.iter().any(|u| {
            matches!(
                u,
                Undecided::CurveShape {
                    open: ShapeOpen::Exhausted,
                    ..
                }
            )
        });
        Ok((
            out,
            Spent {
                work: budget.used(),
            },
            spent_share,
        ))
    })
}

/// The trim shape tests of [`shapes`] (tests 11 and 13 of the pin's curve check on a UV trim,
/// [`Finding::TrimShape`]) asked of one pcurve, `trim` over the edge's `interval`, read as
/// the pcurve of the use `u` (the pin's `check_bspline` on a trim candidate with its surface
/// and edge ends, as `heal::curve_cusps::validate_2d_uv_trim_candidate` asks it of each fit
/// before installing it). `trim` need not be `u`'s own pcurve: the edge condition of a
/// zero-speed end and the true knees are read from `u`'s edge and faces as they stand in its
/// body, the readings from `trim` on `u`'s face's surface. Empty when every test passes.
///
/// # Errors
///
/// [`CheckError::Cancelled`] when `stop` is set; [`CheckError::Exhausted`] when the readings
/// spend `budget` (one unit each, as [`check`]'s).
pub fn trim_shape(
    u: scx_brep::Use<'_>,
    trim: &scx_nurbs::NurbsCurve<2>,
    interval: scx_num::extent1d::Extent1d,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Finding>, CheckError> {
    stop.check().map_err(|_| CheckError::Cancelled)?;
    trims::on_use(u, trim, interval, &mut Vec::new(), budget, stop)
}

/// Whether one vertex's ball or one edge's tube, at its recorded reach whatever its width,
/// reaches an entity it does not bound (the pin's `vertex_ball_reaches` and
/// `edge_tube_reaches_trimmed`, which `heal::bad_gaps` asks of each tolerance it grows):
/// [`check`]'s search, asked of `entity` alone. Clean when the ball or tube is proved clear;
/// otherwise one [`Finding::TubeNotClear`] or [`Undecided::TubeNotClear`], at the first
/// entity it is not proved clear of. A face, or an entity the body does not have, is clean.
///
/// # Errors
///
/// As [`gaps`].
pub fn tube_clearance(
    body: &Brep,
    entity: Entity,
    cx: &mut Cx<'_>,
) -> Result<Findings, CheckError> {
    cx.stop.check().map_err(|_| CheckError::Cancelled)?;
    charged(cx, |cx, budget| {
        let found = tube::one(body, entity, budget, cx.stop)?;
        Ok(Findings {
            list: found.list,
            carried: Vec::new(),
            undecided: found.undecided,
            class: classify(body).0,
            spent: Spent {
                work: budget.used(),
            },
            knees: Vec::new(),
            vanishing_touches: Vec::new(),
            unchecked: Vec::new(),
            short: false,
            own: false,
            unpaired: None,
        })
    })
}

/// The vertices' clearance alone of [`check`] at [`Scope::Full`] (the pin's
/// `vertex_ball_reaches` and its coincident vertices, which `heal::bad_gaps` asks before it
/// snaps curve ends, PR #25631): each pair of vertices within coincidence
/// ([`Finding::VerticesWithinCoincidence`]) and each vertex ball [`check`] asks that reaches
/// an entity it does not bound ([`Finding::TubeNotClear`]), with their undecided, as
/// [`check`] finds them. No gap, edge, structure or crossing test is asked. `class` is the
/// body's.
///
/// # Errors
///
/// As [`gaps`].
pub fn vertex_clearance(body: &Brep, cx: &mut Cx<'_>) -> Result<Findings, CheckError> {
    cx.stop.check().map_err(|_| CheckError::Cancelled)?;
    charged(cx, |cx, budget| {
        let clear = clearance::run(body, None, budget, cx.stop)?;
        let balls = tube::balls(body, Scope::Full, budget, cx.stop)?;
        let (mut list, mut undecided) = (clear.list, clear.undecided);
        list.extend(balls.list);
        undecided.extend(balls.undecided);
        list.sort_by_key(gaps::finding_key);
        undecided.sort_by_key(gaps::undecided_key);
        Ok(Findings {
            list,
            carried: Vec::new(),
            undecided,
            class: classify(body).0,
            spent: Spent {
                work: budget.used(),
            },
            knees: Vec::new(),
            vanishing_touches: Vec::new(),
            unchecked: Vec::new(),
            short: false,
            own: false,
            unpaired: None,
        })
    })
}

/// [`check`], taking what the body's builder proved of its uses (`PF107`): under
/// [`Scope::Import`] and [`Scope::Stitched`], a use with no recorded bound whose pcurve,
/// edge curve, interval and surface are exactly those of one of `proved`, with a bound
/// within the zone, is taken as decided, as a recorded certificate is. Any other use is
/// proved as [`check`] proves it.
///
/// # Errors
///
/// As [`check`].
pub fn check_proved(
    body: &Brep,
    proved: &[UseProof],
    cx: &mut Cx<'_>,
    scope: Scope,
) -> Result<Findings, CheckError> {
    checked(body, proved, None, cx, scope)
}

/// [`check`] of `body`, the result of an edit of `base` (an operation's input, the body
/// before the feature), that under [`Scope::Feature`] also asks the face pairs the edit could
/// have changed ([`pairs_since`]) where [`Scope::Full`] asks every pair: whether a face the
/// edit made or moved crosses another face or touches another shell. A pair of two faces the
/// edit left as they were is `base`'s, and is taken as `base` passed it. Of the pairs left, a
/// pair a live proof in `cross` names, and a pair the tube lemma decides from its two
/// surfaces, are taken as decided without being asked ([`pairs_taken`], research 101). Under
/// every other scope it asks what [`check`] asks. Reads only.
///
/// In a cx that does not prove, a pair taken as [`CrossWhy::Inherited`] is not taken: it
/// stands on the operand's own check having passed it, and under Defer and Sample that check
/// ([`check_feature`]) owed its untouched pairs rather than asking them. Such a pair is owed
/// ([`Owed::CrossPairs`]) like the pairs of two untouched faces; [`CrossWhy::Met`] and tube
/// pairs stay taken (row PF3765). [`pairs_taken`] reads the proofs alone and still names it.
///
/// The gaps (an edge against its ends, its uses and its faces) are scoped the same way under
/// [`Scope::Feature`] (row `PF2822`): asked of the edges [`Brep::edges_since`] lists, those
/// whose curve, accuracy, ends, fins, end points or accuracies, or faces' surfaces or own
/// uses differ from `base`'s. Those are everything an edge's gaps read, so every other edge
/// would get `base`'s answer, and is taken as `base` passed it. The ratio limit
/// ([`Finding::WideEdge`], [`Finding::WideVertex`]) is still read of every edge and vertex; one
/// `base` had, on what the edit left alone or only trimmed, is in [`Findings::carried`] and not in
/// [`Findings::list`], and so is a curve's shape (row PF12554, 09 §6). That holds in every scope
/// that asks them.
///
/// Fold checks ([`Finding::FaceFolds`]) are scoped to [`faces_since`]: a face is asked only where
/// it is one of these, as its surface and trims are all a fold reads. Every other face is taken as
/// `base` passed it: a fold `base` had, and a stored net's face `base`'s check left undecided, are
/// not listed again, so a `base` nobody checked is not vouched for. A blend's face is listed as
/// owing [`Owed::BlendFaceFold`] unasked, as the body keeps no record of what `base`'s check left
/// open. [`check_feature`] and [`Scope::Full`] ask every face.
///
/// Two edges of a face are asked whether they cross or lie along each other ([`Finding::LoopsCross`],
/// [`Finding::EdgesOverlap`]) only where one of them has a use in a loop the edit made or changed: every other
/// pair is taken as `base` passed it, and what `base` had or left undecided there is not listed again (issue
/// #2468). An edge against itself is asked on every face. [`check_feature`] and [`Scope::Full`] ask every pair.
///
/// In the same way a loop is asked whether it lies within another ([`Finding::LoopNotNested`]) only where the edit
/// made or changed one of the two, two vertices whether they are one place
/// ([`Finding::VerticesWithinCoincidence`]) only where one of them differs from `base`'s, and two edges, or an edge
/// and a chain of two, whether they lie along each other ([`Finding::EdgesWithinCoincidence`],
/// [`Finding::EdgeAlongChain`]) only where [`Brep::edges_since`] lists one of them.
///
/// What is counted as rounding between two edges or vertices hangs on how far out the whole body stands. Where
/// the edit moves that, every pair of edges and vertices is asked again, and what `base` had there listed. A slit ([`Finding::Slit`]) is
/// asked of the faces a fold is.
///
/// The radial order ([`Finding::RadialOrder`]) is asked of the edges [`Brep::edges_since`] lists, and of an edge of
/// three fins or more on a face the edit touched where two of its faces leave it in one direction: how far from it
/// the other edges of its faces stay says how far out its order can be read. In a cx that
/// does not prove, every other curve edge with two fins or more is listed as owing [`Owed::RadialOrderAtPoint`]
/// without being asked, as `base`'s check owed it too: [`Findings::is_proved`] is not true for an edge nobody
/// looked at. In one that proves, `earlier` says what is left of them. An order that rests on an estimated lens is
/// listed as owing [`Owed::LensBends`] in every mode, asked or not. [`check_feature`] and [`Scope::Full`] ask every
/// edge.
///
/// `earlier` is what the check of `base` itself found, by [`check`], [`check_proved`], [`check_edit`],
/// this function or [`check_feature`]. What it found of a question that is not asked again is `body`'s too, and is listed: a fault in
/// [`Findings::carried`], an open question in [`Findings::undecided`]. That goes for the gaps, the folds, the slits,
/// the loops not nested, and the pairs of a face's edges, of edges, of vertices and of faces, in every cx. What it owes
/// at an edge, a vertex or a face the edit left alone stays owed, and so does a budget that ran short. In a cx that proves, each edge not asked whose radial order was open
/// there (undecided, owed or wrong) is listed as owing [`Owed::RadialOrderAtPoint`], and every other is taken as
/// proved there.
///
/// Without `earlier` one entry, at the outside region, says that what `base` had open was not handed over
/// ([`Owed::BaseOrdersNotGiven`]), and [`Findings::is_proved`] is false; the same where `earlier` has that entry, or
/// is of a check that did not ask all this (under [`Scope::Import`], or one of the gaps alone). So a caller that
/// wants a proved body after an edit hands in the earlier result, and one that checks edit after edit hands on each
/// result to the next. In a cx that does not prove, the edges listed say that already, and the entry stands only
/// where there is none.
///
/// A check that asks no pair of faces ([`check_edit`], and [`check`] under [`Scope::Feature`]) is proved for what it
/// asks, and its result keeps the faces whose pairs are unasked. Handed in here in a cx that proves, the pairs of those
/// faces that the edit left alone are owed ([`Owed::CrossPairs`]), and nothing is proved until a check asks them:
/// [`Scope::Full`], or this function at an edit that touches one of the two faces. So a chain that is to end proved
/// starts at [`Scope::Full`] and goes on by this function. In a cx that proves, a pair in `cross` taken as
/// [`CrossWhy::Inherited`] is asked, unless `earlier` is handed in and clears every pair of faces.
///
/// It is the caller's duty that `earlier` is of `base` as it is handed in. The findings of another body, or of an
/// older state of `base` (a history that was rolled back or took another branch), say nothing about it, and no check
/// can tell: they keep no mark of their body.
///
/// Where `base` has a pair a local edit left undecided ([`Owed::EditPairs`], [`Brep::noted`]), the debt belongs to
/// the feature that made the pair: a later one does not ask it again, and [`Scope::Full`] does and lists it. So
/// that [`Findings::is_proved`] doesn't turn true for a pair nobody asked, `base`'s debt is listed in
/// [`Findings::unchecked`], at the entity it is recorded on or at the outside region.
///
/// A crease ([`Flaw::Crease`](scx_surface::Flaw::Crease)) of a surface `base` has a face on is
/// not listed again, whether or not the edit trimmed the face (row PF11304): it is the surface's
/// alone. A crease on a surface the edit made is, and so is a kink of an edge the edit made.
///
/// A `base` of another resolution scopes nothing. [`check_edit`] is the same check without
/// the face pairs: [`check`]'s questions, the gaps, the folds and the loops' pairs scoped.
///
/// For a caller that holds the body each feature started from: the operation does not check
/// its own result, the caller asks, with the proofs the operation returned.
///
/// # Errors
///
/// As [`check`].
pub fn check_since(
    body: &Brep,
    base: &Brep,
    earlier: Option<&Findings>,
    cross: &[CrossProof],
    cx: &mut Cx<'_>,
    scope: Scope,
) -> Result<Findings, CheckError> {
    checked(
        body,
        &[],
        Some(Edit {
            base,
            earlier,
            pairs: Some(cross),
            every_face: false,
        }),
        cx,
        scope,
    )
}

/// [`check`] of `body`, the result of an edit of `base` (the body the feature started from),
/// asking what [`check`] asks under `scope` and no more, with the gaps, the folds and the loops' pairs
/// scoped as [`check_since`] scopes them (row `PF2822`): under [`Scope::Feature`] an edge's gaps are
/// asked only where [`Brep::edges_since`] lists it, a face's folds only where [`faces_since`]
/// does, two edges of a face, and whether one loop is within another, only where one is in, or is, a loop
/// the edit made or changed, and every other
/// edge, face and pair is taken as `base` passed it. No face pair is asked under
/// [`Scope::Feature`], as [`check`] asks none; that is what sets it apart from [`check_since`],
/// which also asks the pairs the edit could have changed. Under every other scope it asks what
/// [`check`] asks. Reads only.
///
/// A pair of faces `earlier` has as wrong or open stays listed while the edit leaves both alone. Where it touches one of
/// them the pair is owed ([`Owed::CrossPairs`]), as it is not asked here.
///
/// The findings are [`check`]'s under `scope`, less the gaps, the folds, the slits, the loops not nested, the vertices and edges
/// within coincidence and the crossings of a face's own edges `base` already had on vertices, edges, faces and
/// loops the edit left as they were (the caller checked `base` at its own feature), and less the creases of the
/// surfaces `base` has a face on, as [`check_since`] leaves them out.
/// The records past the ratio limit and the curves' shapes `base` had are told apart, in
/// [`Findings::carried`].
/// An edge's radial order is asked where its gaps are, and where [`check_since`] says; in a cx that does not prove, every other curve edge with two
/// fins or more is listed as owing [`Owed::RadialOrderAtPoint`] unasked, so [`Findings::is_proved`] stays false for
/// it, and in one that proves `earlier`, what the check of `base` found, says which of them are owed, as for
/// [`check_since`]: without it the result is not proved. What `earlier` had of the questions not asked again is listed
/// as there. What `base` owes already of an order
/// that rests on an estimated lens ([`Owed::LensBends`]) and of a pair a local edit left undecided
/// ([`Owed::EditPairs`]) stays listed in every mode, as for [`check_since`].
/// Nothing is carried between calls: what is reused is found by comparing `body` with `base` record by record
/// ([`Brep::changed_since`]), so the caller holds only `base`. A `base` of another resolution
/// scopes nothing, and the result is [`check`]'s.
///
/// For a caller that checks each feature of a history as it is built (SolidCraft's
/// per-feature check): `check_edit(&after, &before, None, cx, Scope::Feature)`, with one
/// `cx.scratch` kept across the features, so the memo entries [`check`] keeps there are read
/// back for what each feature left as it was.
///
/// # Errors
///
/// As [`check`].
pub fn check_edit(
    body: &Brep,
    base: &Brep,
    earlier: Option<&Findings>,
    cx: &mut Cx<'_>,
    scope: Scope,
) -> Result<Findings, CheckError> {
    checked(
        body,
        &[],
        Some(Edit {
            base,
            earlier,
            pairs: None,
            every_face: false,
        }),
        cx,
        scope,
    )
}

/// The check of a feature's result, `body`, built from `base` with the operation's cross
/// proofs `cross`, at the scope `cx`'s proofs call for (row `PF3765`, ruled 12-13): under
/// [`Proofs::Prove`](scx_num::cert::Proofs::Prove) the whole body at [`Scope::Full`]; under
/// [`Proofs::Defer`](scx_num::cert::Proofs::Defer) and
/// [`Proofs::Sample`](scx_num::cert::Proofs::Sample) [`check_since`] at [`Scope::Feature`],
/// which asks every pair with a face the feature made or changed and lists the faces of each
/// pair of two untouched faces as owed ([`Owed::CrossPairs`] in [`Findings::unchecked`]), so
/// [`Findings::is_proved`] is false while any is owed. A pair a proof in `cross` names as
/// [`CrossWhy::Inherited`] is owed too: it stands on the operand's own check, which under
/// Defer and Sample owed its pairs (review F1). Every deferral the body carries
/// ([`scx_brep::op::deferred`]) is listed, on untouched edges too, so the owed list is the
/// one [`Scope::Full`] would give (review F2). [`FeatureScope::of`] names which was
/// asked. Reads only. The operation does not check its own result: the caller asks this,
/// once per feature (SolidCraft's per-feature check).
///
/// # Errors
///
/// As [`check`].
pub fn check_feature(
    body: &Brep,
    base: &Brep,
    cross: &[CrossProof],
    cx: &mut Cx<'_>,
) -> Result<Findings, CheckError> {
    // The site's one fork: Prove asks every pair; Defer and Sample owe the untouched ones.
    let estimate = cx
        .settings
        .proofs
        .fork_bound(
            BoundSite::CrossPairs,
            &mut (),
            (),
            |(), ()| Ok(FeatureScope::Full),
            |(), lic, ()| crate::sampled::owed_pairs_scope(lic),
        )
        .unwrap_or_else(|never| match never {});
    let (scope, stamp) = estimate.into_parts();
    // the owed pairs are listed by the check itself (`PAIRS_OWED`), one entry per face
    debug_assert_eq!(
        stamp.is_deferred(),
        scope == FeatureScope::FullExceptOwedPairs
    );
    match scope {
        // every question of `check`, what `base` had already told apart (`Findings::carried`)
        FeatureScope::Full => checked(
            body,
            &[],
            Some(Edit {
                base,
                // every edge is asked
                earlier: None,
                pairs: None,
                every_face: true,
            }),
            cx,
            Scope::Full,
        ),
        FeatureScope::FullExceptOwedPairs => {
            let edit = Edit {
                base,
                earlier: None,
                pairs: Some(cross),
                every_face: true,
            };
            let mut found = checked(body, &[], Some(edit), cx, Scope::Feature)?;
            // The body's whole owed list, as `Scope::Full` lists it (PF3765 review F2):
            // `check_since` lists deferrals only on the edges the feature changed (PF2822),
            // so the ones carried on untouched edges and their ends are relisted here.
            // An entry is skipped only where the same entity already owes the same kind: an
            // edge listed for another kind (the one-point radial read, PF4440) keeps its own.
            let listed: BTreeSet<(Entity, Owed)> = found.unchecked.iter().copied().collect();
            found.unchecked.extend(
                scx_brep::op::deferred(body)
                    .into_iter()
                    .filter(|x| !listed.contains(x)),
            );
            found.unchecked.sort();
            Ok(found)
        }
    }
}

/// What [`check_feature`] asks under a cx's proofs.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum FeatureScope {
    /// [`Scope::Full`] of the whole body (under Prove).
    Full,
    /// Every test of [`Scope::Full`], with the face pairs asked only where a face the feature
    /// made or changed is one of the two; the faces of every other pair are owed
    /// ([`Owed::CrossPairs`]), not checked (under Defer and Sample).
    FullExceptOwedPairs,
}

impl FeatureScope {
    /// The scope [`check_feature`] asks in `cx` (its fork takes the sampled arm wherever the
    /// cx does not prove).
    #[must_use]
    pub const fn of(cx: &Cx<'_>) -> Self {
        if cx.proves() {
            Self::Full
        } else {
            Self::FullExceptOwedPairs
        }
    }
}

/// The body an edit started from, for [`check_edit`] and [`check_since`]: the gaps are scoped
/// against `base`, and with `pairs` (the operation's cross proofs) the face pairs of
/// [`pairs_since`] are asked too.
#[derive(Clone, Copy)]
struct Edit<'a> {
    base: &'a Brep,
    /// What the check of `base` found, where the caller has it ([`orders_left`]).
    earlier: Option<&'a Findings>,
    pairs: Option<&'a [CrossProof]>,
    /// Whether every face is asked for folds and for crossings of its own edges: [`check_feature`]'s owed
    /// list is the whole body's.
    every_face: bool,
}

/// Two faces of one body, the lower id first.
pub type FacePair = (FaceId, FaceId);

/// Why [`check_since`] took a pair as decided without asking it (research 101).
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum Taken {
    /// A live proof the operation returned names it ([`CrossProof`]), for this reason.
    Proof(CrossWhy),
    /// One face is a tube (a cylinder, torus or sphere) and the other's surface keeps clear
    /// of its spine: re-proved here from the two surfaces, never taken from the op.
    Tube,
}

/// The pairs [`check_since`] asks of `body` as an edit of `base`, and those of
/// [`pairs_since`] it takes as decided instead, each with why: a pair named by a proof in
/// `cross` whose two faces, and the edges and vertices round them, are as they were in the
/// body the proof was made on ([`Brep::changed_since`]); then a pair the tube lemma decides
/// (`rolled`). Decided from the records and the surfaces before any pair is asked.
#[must_use]
pub fn pairs_taken(
    body: &Brep,
    base: &Brep,
    cross: &[CrossProof],
) -> (Vec<FacePair>, Vec<(FacePair, Taken)>) {
    sort_taken(body, cross, pairs_since(body, base))
}

/// [`pairs_taken`] of the pairs `since` ([`pairs_since`]).
fn sort_taken(
    body: &Brep,
    cross: &[CrossProof],
    since: Vec<FacePair>,
) -> (Vec<FacePair>, Vec<(FacePair, Taken)>) {
    let live: Vec<(&CrossProof, BTreeSet<FaceId>)> = cross
        .iter()
        .filter_map(|p| {
            let since = body.changed_since(p.of())?;
            Some((p, crate::touched_faces(body, &since).into_iter().collect()))
        })
        .collect();
    let (mut asked, mut taken) = (Vec::new(), Vec::new());
    for (a, b) in since {
        let proved = live.iter().find_map(|(p, moved)| {
            (!moved.contains(&a) && !moved.contains(&b))
                .then(|| p.why(a, b))
                .flatten()
        });
        if let Some(why) = proved {
            taken.push(((a, b), Taken::Proof(why)));
            continue;
        }
        if let (Some(fa), Some(fb)) = (body.face(a), body.face(b))
            && crate::rolled::clear(body, fa, fb)
        {
            taken.push(((a, b), Taken::Tube));
            continue;
        }
        asked.push((a, b));
    }
    (asked, taken)
}

/// [`check_proved`], and under [`Scope::Feature`] with an `edit` the gaps scoped to
/// [`Brep::edges_since`], and with its `pairs` the face pairs of [`pairs_since`].
fn checked(
    body: &Brep,
    proved: &[UseProof],
    edit: Option<Edit<'_>>,
    cx: &mut Cx<'_>,
    scope: Scope,
) -> Result<Findings, CheckError> {
    cx.stop.check().map_err(|_| CheckError::Cancelled)?;
    charged(cx, |cx, budget| {
        let uses: usize = body
            .faces()
            .map(|f| f.loops().map(|l| l.uses().len()).sum::<usize>())
            .sum();
        budget
            .charge(uses as u64)
            .map_err(|e| CheckError::Exhausted { limit: e.limit })?;
        // What an edit left as it was is not asked again but where every face is.
        let scoped = edit.is_some_and(|e| !e.every_face);
        if scoped && scope == Scope::Feature {
            // the looks over the body's edges and the earlier entries that say what is left unasked
            let entries = edit.and_then(|e| e.earlier).map_or(0, |f| {
                f.list.len() + f.carried.len() + f.undecided.len() + f.unchecked.len()
            });
            budget
                .charge((body.edges().len() + entries).div_ceil(LOOKS) as u64)
                .map_err(|e| CheckError::Exhausted { limit: e.limit })?;
            cx.stop.check().map_err(|_| CheckError::Cancelled)?;
        }
        let (class, shells) = classify(body);
        let mut list: Vec<Finding> = pinched(body)
            .into_iter()
            .map(|p| Finding::VertexNotManifold {
                vertex: p.vertex,
                pieces: p.pieces,
            })
            .collect();
        list.extend(shells.into_iter().map(|shell| Finding::NotSolid { shell }));
        list.extend(odd_surfaces(body).into_iter().map(|s| Finding::OddEuler {
            face: s.face,
            counts: [s.vertices, s.edges, s.faces, s.loops],
        }));
        // Under `Scope::Feature` with a base, the gaps of the edges whose own records read
        // otherwise than in `base` (`Brep::edges_since`); every other edge's are `base`'s.
        let since = edit
            .filter(|_| scope == Scope::Feature)
            .and_then(|e| Some((e.base, body.changed_since(e.base)?)));
        let only = since
            .as_ref()
            .map(|(base, since)| body.edges_since(base, since));
        let deferred = if cx.proves() {
            gaps::DeferredRecords::Prove
        } else {
            gaps::DeferredRecords::TakeStated
        };
        // The edge/face gap site (row PF3509): its Sample arm under Proofs::Sample.
        let samples = cx.samples();
        let open = if samples {
            gaps::OpenGaps::PinSample
        } else {
            gaps::OpenGaps::Undecided
        };
        let found = gaps::run(
            body,
            scope,
            proved,
            only.as_deref(),
            deferred,
            open,
            budget,
            cx.stop,
        )?;
        let mut unchecked: Vec<(Entity, Owed)> = found
            .unchecked
            .iter()
            .map(|&(e, owed)| (Entity::Edge(e), owed))
            .collect();
        if !cx.proves() && scope.own_result() {
            unchecked.extend(own_deferrals(body, only.as_deref()));
        }
        // a sampled decision's entities, under every mode (research 105 §5.2): the check
        // proves gaps, but a branch the pin's samples picked leaves nothing for it to prove
        unchecked.extend(scx_brep::op::decided(body));
        // a face whose surface is defined on an estimate, whatever is proved about it (row PF7215)
        unchecked.extend(on_estimates(body));
        // `since` is of an edit, under `Scope::Feature` alone
        let moved = (since.as_ref().filter(|_| scoped))
            .map(|(_, records)| crate::touched_faces(body, records));
        // How far out the whole body stands says what counts as rounding: where an edit moves that, what reads
        // it (the clearance, the loops' pairs) asks everything again.
        let steady = match &since {
            Some((base, records)) if scoped => {
                clearance::same_extent((body, base), records, budget, cx.stop)?
            }
            _ => false,
        };
        let vertices = since.as_ref().filter(|_| steady);
        let vertices = vertices.map(|(_, records)| &records.vertices[..]);
        let edges = only.as_deref().filter(|_| steady);
        let clear = clearance::run(body, vertices, budget, cx.stop)?;
        let twins = clearance::edges(body, edges, budget, cx.stop)?;
        let chained = clearance::chains(body, edges, budget, cx.stop)?;
        let tubes = tube::run(body, scope, budget, cx.stop)?;
        if let Some((base, _)) = since.as_ref().filter(|_| scoped) {
            unchecked.extend(pairs_left(body, base));
        }
        let asked = match (only.as_deref(), moved.as_deref()) {
            (Some(edges), Some(faces)) => Some(radial::asked_since(body, edges, faces)),
            _ => None,
        };
        let asked = asked.as_deref();
        let earlier = edit.and_then(|e| e.earlier);
        let order = radial::run(body, asked, scope, cx.settings.proofs, budget, cx.stop)?;
        if let Some(asked) = asked {
            unchecked.extend(orders_left(body, asked, earlier, cx.proves(), cx.stop)?);
        }
        unchecked.extend(
            order
                .unchecked
                .iter()
                .map(|&(e, owed)| (Entity::Edge(e), owed)),
        );
        unchecked.sort();
        unchecked.dedup();
        let mut flaws = health::run(body, cx.scratch, cx.settings.proofs, budget, cx.stop)?;
        if let (Some(e), Some((base, _))) = (edit, &since)
            && !e.every_face
        {
            flaws = health::less_creases_of(flaws, body, base, budget, cx.stop)?;
        }
        let edited = match (&since, moved.as_deref(), only.as_deref()) {
            (Some((base, _)), Some(faces), Some(edges)) => {
                Some(Edited::new(body, base, faces, edges))
            }
            _ => None,
        };
        let unnested = nest_loops::run(body, edited.as_ref(), budget, cx.stop)?;
        list.extend(found.list);
        list.extend(clear.list);
        list.extend(twins.list);
        list.extend(chained.list);
        list.extend(tubes.list);
        list.extend(order.list);
        list.extend(flaws);
        list.extend(unnested);
        let mut undecided = found.undecided;
        undecided.extend(clear.undecided);
        undecided.extend(twins.undecided);
        undecided.extend(chained.undecided);
        undecided.extend(tubes.undecided);
        undecided.extend(order.undecided);
        let mut knees = Vec::new();
        let mut vanishing_touches = Vec::new();
        let mut short = order.short;
        let mut unpaired = None;
        if scope.own_result() {
            // Under `Scope::Feature` in a cx that does not prove, the pairs left unasked are
            // owed, never taken as checked (row PF3765, ruled 12-13): `check_since` leaves the
            // pairs of two faces the edit left as they were and those an `Inherited` proof
            // names, `check` and `check_edit` every pair.
            let owes = scope == Scope::Feature && !cx.proves();
            // What a check that proves goes by for the pairs of two faces the edit left alone.
            let known = earlier.filter(|f| !owes && moved.is_some() && f.is_given());
            let (pairs, unasked) = match edit {
                _ if scope.face_pairs() => (Some(cross::pairs(body)), Vec::new()),
                Some(Edit {
                    pairs: Some(cross), ..
                }) => {
                    let changed = since.as_ref().map(|(_, records)| records);
                    // perf: the boxes of every face are met only where a pair is owed
                    let owed = known.map_or_else(BTreeSet::new, Findings::pairs_owed);
                    let lacks = |f: &Findings| {
                        !owed.is_empty() || f.unpaired.as_ref().is_none_or(|out| !out.is_empty())
                    };
                    let (candidates, mut rest) =
                        split_since(body, changed, owes || known.is_some_and(lacks));
                    if let Some(f) = known {
                        rest.retain(|&pair| f.leaves_pair(&owed, pair));
                    }
                    let (mut asked, taken) = sort_taken(body, cross, candidates);
                    // An `Inherited` pair stands on the operand's own check having passed it,
                    // which under Defer/Sample (`check_feature`) owed its pairs rather than
                    // proving them: owed here too, never taken (PF3765 review F1). `Met`
                    // (the op asked it) and `Tube` (re-proved here) stay taken.
                    // One that proves asks it unless the check of `base` was handed in and clears every pair: a
                    // proof names what the operand's check has to have passed, and is no word that it did.
                    let inherited = (taken.into_iter())
                        .filter(|&(_, w)| w == Taken::Proof(CrossWhy::Inherited))
                        .map(|(p, _)| p);
                    if owes {
                        rest.extend(inherited);
                    } else if known.is_none_or(|f| !f.clears_pairs()) {
                        asked.extend(inherited);
                        asked.sort_unstable();
                    }
                    (Some(asked), rest)
                }
                // perf: the boxes of every face are met once more, only where the pairs are owed
                _ if owes => (None, cross::pairs(body)),
                _ => (None, Vec::new()),
            };
            if !unasked.is_empty() {
                unchecked.extend(owed_pairs(&unasked));
                unchecked.sort();
                unchecked.dedup();
            }
            unpaired = if owes || pairs.is_some() {
                // every one was asked, or is listed as owed; without an earlier result the entry for it stands for
                // the pairs of two faces left alone, and those stay unsaid
                let is_told = |f: scx_brep::Face<'_>| {
                    moved
                        .as_ref()
                        .is_none_or(|m| m.binary_search(&f.id()).is_ok())
                };
                (owes || known.is_some() || body.faces().all(is_told)).then(Vec::new)
            } else {
                // none was asked: what the earlier result says holds but for the faces the edit touched
                known.and_then(|f| {
                    let out = f.unpaired.as_ref()?.iter().chain(moved.iter().flatten());
                    let out: BTreeSet<FaceId> =
                        out.copied().filter(|&f| body.face(f).is_some()).collect();
                    Some(out.into_iter().collect())
                })
            };
            if let Some(pairs) = pairs {
                let crossed =
                    cross::run_pairs(body, &pairs, Touching::ShellsApart, budget, cx.stop)?;
                list.extend(crossed.list);
                // a doubt the intersector's answer states is owed in every mode (PF7402)
                unchecked.extend(listed(crossed.owed));
                // Under Proofs::Sample a pair the crossing test could not settle is owed, not
                // undecided (row PF4322, ruled 12-15); a proved crossing stays a finding.
                if samples {
                    short |= crossed.undecided.iter().any(Undecided::ran_short);
                    let (owed, rest) = owed_open_pairs(crossed.undecided);
                    unchecked.extend(owed);
                    undecided.extend(rest);
                } else {
                    undecided.extend(crossed.undecided);
                }
                vanishing_touches = crossed.touches;
            }
            let folds = fold::run(body, moved.as_deref(), budget, cx.stop)?;
            list.extend(folds.list);
            undecided.extend(folds.undecided);
            unchecked.extend(folds.unchecked);
            list.extend(pinched_walls::run(body, budget, cx.stop)?);
            list.extend(slits::run(body, moved.as_deref(), budget, cx.stop)?);
            let same = edited.as_ref().filter(|_| steady);
            let separation = (scope == Scope::Full).then(|| body.resolution().zone());
            let looped = loops::run(body, same, separation, budget, cx.stop)?;
            list.extend(looped.list);
            // read before the site below may file one of them as owed
            short |= looped.short || looped.undecided.iter().any(Undecided::ran_short);
            // The own-edge site (row PF5138): under Proofs::Sample a NURBS edge the search
            // could not settle against itself is owed, not undecided (the pin's loop test
            // never pairs an edge with itself); a proved crossing stays a finding.
            let (owed, rest) = cx
                .settings
                .proofs
                .fork_decision(
                    DecisionSite::OwnEdgeCross,
                    &mut (),
                    looped.undecided,
                    |(), open| Ok((Vec::new(), open)),
                    |(), lic, open| crate::sampled::owed_own_edges(lic, open),
                )
                .unwrap_or_else(|never: core::convert::Infallible| match never {})
                // the mark is the owed entries themselves, listed in `unchecked`
                .settle_with(|_| ());
            unchecked.extend(owed);
            undecided.extend(rest);
            let mut sections = curves::section::Sections::new(body);
            list.extend(trims::run(
                body,
                &mut sections,
                &mut undecided,
                cx.scratch,
                &mut knees,
                budget,
                cx.stop,
            )?);
            let shaped = curves::run(
                body,
                cx.scratch,
                &mut sections,
                cx.settings.proofs,
                &mut knees,
                budget,
                cx.stop,
            )?;
            list.extend(shaped.list);
            undecided.extend(shaped.undecided);
            // the edges whose tests 12 and 14 the pin's sampled minimiser read (row PF4439)
            unchecked.extend(
                shaped
                    .unchecked
                    .iter()
                    .map(|&(e, owed)| (Entity::Edge(e), owed)),
            );
        }
        // Last, on what the rest leaves of the budget: no other answer changes for it.
        if scope == Scope::Full {
            let turned = outward::run(body, budget, cx)?;
            short |= turned.undecided.iter().any(Undecided::ran_short);
            list.extend(turned.list);
            undecided.extend(turned.undecided);
            unchecked.extend(
                (turned.unchecked.into_iter()).map(|s| (Entity::Shell(s), Owed::ShellFacing)),
            );
        }
        // a knee passed on a sampled crossing's record leaves that edge unproved (PF3845)
        unchecked.extend(crate::knee::sampled_knees(body, &knees));
        unchecked.sort();
        unchecked.dedup();
        list.sort_by_key(gaps::finding_key);
        undecided.sort_by_key(gaps::undecided_key);
        let (list, carried) = match edit {
            Some(e) if scope.own_result() && body.resolution() == e.base.resolution() => {
                carried::part(body, e.base, list, budget, cx)?
            }
            _ => (list, Vec::new()),
        };
        let mut found = Findings {
            list,
            carried,
            undecided,
            class,
            spent: Spent {
                work: budget.used(),
            },
            knees,
            vanishing_touches,
            unchecked,
            short,
            own: scope.own_result(),
            unpaired,
        };
        if let (Some(earlier), Some(edited), Some(edges), Some((_, records))) =
            (earlier, &edited, only.as_deref(), &since)
        {
            let left = Left {
                edited,
                edges,
                vertices: &records.vertices,
                steady,
                pairs: edit.is_some_and(|e| e.pairs.is_some()),
            };
            left.list(earlier, &mut found, budget, cx.stop)?;
            found.spent.work = budget.used();
        }
        Ok(found)
    })
}

impl scx_brep::Located for Finding {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::VertexNotManifold { vertex, .. } | Self::WideVertex { vertex, .. } => {
                vertex.loci()
            }
            Self::EdgeOffFace { edge, face, .. } => [edge.loci(), face.loci()].concat(),
            Self::PcurveOffEdge { edge, fin, .. } => [edge.loci(), fin.loci()].concat(),
            Self::VertexOffEdge { vertex, edge, .. } => [vertex.loci(), edge.loci()].concat(),
            Self::DegenerateEdge { edge, .. }
            | Self::WideEdge { edge, .. }
            | Self::LooseEdge { edge, .. }
            | Self::CurveShape { edge, .. } => edge.loci(),
            Self::VerticesWithinCoincidence { a, b, .. } => [a.loci(), b.loci()].concat(),
            Self::EdgesWithinCoincidence { a, b, .. } => [a.loci(), b.loci()].concat(),
            Self::EdgeAlongChain { edge, chain, .. } => [edge.loci(), chain.loci()].concat(),
            Self::OddEuler { face, .. }
            | Self::LoopNotNested { face, .. }
            | Self::FaceFolds { face, .. }
            | Self::FacePinched { face, .. }
            | Self::SurfaceFlaw { face, .. } => face.loci(),
            Self::TubeNotClear {
                entity, reaches, ..
            } => [entity.loci(), reaches.loci()].concat(),
            Self::FacesCross { a, b, witness, .. } | Self::ShellsTouch { a, b, witness, .. } => {
                [a.loci(), b.loci(), witness.loci()].concat()
            }
            Self::Slit { face, edge, .. } | Self::TrimShape { face, edge, .. } => {
                [face.loci(), edge.loci()].concat()
            }
            Self::LoopsCross {
                face,
                a,
                b,
                witness,
                ..
            } => [face.loci(), a.loci(), b.loci(), witness.loci()].concat(),
            Self::EdgesOverlap {
                face, a, b, ends, ..
            } => [face.loci(), a.loci(), b.loci(), ends.loci()].concat(),
            Self::RadialOrder { edge, fins, .. } => [edge.loci(), fins.loci()].concat(),
            Self::NotSolid { .. } | Self::InsideOut { .. } | Self::ShellMisplaced { .. } => {
                Vec::new()
            }
        }
    }
}

impl scx_brep::Located for Why {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::TangentCorner { vertex } => vertex.loci(),
            Self::Exhausted
            | Self::Ceiling
            | Self::Precision
            | Self::AtAllowance
            | Self::Enclosure
            | Self::Tangent
            | Self::Contact => Vec::new(),
        }
    }
}
