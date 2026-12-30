// Written for solidcorex. Apache-2.0.
//! [`PlanStats`]: what scx-tess's `plan` reports about its faces and edges, how each
//! face was meshed and what was left out.

use crate::index::{EdgeIndex, FaceIndex};
use scx_num::cert::{Basis, Owed};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_nurbs_surface::NurbsSurfaceError;

use crate::error::TessError;
use crate::form::NoForm;

/// How the faces of scx-tess's `plan` were meshed, and what it left out.
///
/// The pin's stats also name faces and edges meshed past the chord at a memory bound and
/// edges kept at a finer angle: each a mesh that does not hold its bound. Faces left short
/// of a shape (whose triangles still hold the chord) are named in [`PlanStats::unshaped`].
/// Here a face or edge that cannot hold it is left out and named in [`PlanStats::unmeshed`]
/// or [`PlanStats::unsampled_edges`] with its typed cause; the one thing substituted is the
/// pin's lenient fill of a face whose boundary crosses itself ([`PlanStats::lenient`]).
#[derive(Clone, Debug, Default, PartialEq)]
pub struct PlanStats {
    /// Planar faces, meshed by a constrained Delaunay triangulation of their boundary (the
    /// pin's `planar`).
    pub planar: usize,
    /// Cylinder, cone, sphere and torus faces, meshed on a lattice and refined to the chord
    /// by a closed-form bound (the pin's `delaunay`).
    pub curved: usize,
    /// NURBS and procedural faces, meshed on a lattice and refined to the chord by their
    /// nets' bounds (the pin's `structured`).
    pub grid: usize,
    /// Faces left out of the mesh whole (no triangles), so the rest of the body is still
    /// meshed, each with why: a kind with no bound, an edge of it that could not be sampled
    /// (that edge's cause), or the face's own refusal or defect.
    pub unmeshed: Vec<RefusedFace>,
    /// Faces whose boundary still crossed itself in its `uv` once the edges were mended,
    /// filled leniently (the pin's `lenient`): the boundary sides crossing one already kept
    /// are left out of the triangulation, so the display has no hole there. Each is named
    /// with its first refusal, a defect in its pcurves or seams upstream; its triangles hold
    /// the chord but are not proved to cover the face's region alone.
    pub lenient: Vec<RefusedFace>,
    /// [`Owed::LenientFill`] where a face is in [`PlanStats::lenient`], else
    /// [`Owed::UvGridStart`] where one is in [`PlanStats::searched`]: for the caller that
    /// holds an operation's scratch to owe.
    pub owed: Option<Owed>,
    /// Edges that could not be sampled: left out (no polyline), so the rest is still
    /// meshed, each with why. Every face on one is in [`PlanStats::unmeshed`].
    pub unsampled_edges: Vec<RefusedEdge>,
    /// Under a smallest angle ([`crate::TessSpec::with_min_angle`]), each face meshed but
    /// left with a triangle sharper than it (not at a sharper corner of its boundary), with
    /// its sharpest: the shaping's points ran out, or the point it needed was on a pole or
    /// would have cut a boundary segment shorter than the resolution allows (the pin's
    /// `unshaped`). Its triangles still hold the chord.
    pub unshaped: Vec<Unshaped>,
    /// Under a smallest angle, each face whose shaping searched a grid of starts for a point
    /// it adds, in any round of the plan (a point found so may have asked an edge cut the
    /// final round meshes on), its circumcentre's closest point not found from the
    /// triangle's own guess (the pin's `project_with`): a sampled search, not proved to find
    /// the point where one is, nor the closest ([`Owed::UvGridStart`], also set in
    /// [`PlanStats::owed`] where no other kind is). Its triangles still hold the chord. Sorted,
    /// each once.
    pub searched: Vec<FaceIndex>,
    /// Each pole of a face whose net refused its limit normal (a pole of order above three,
    /// or one its enclosure cannot read: [`NurbsSurface::pole_normal`]): its triangles'
    /// corners there have the area-weighted mean of their normals instead, a display normal
    /// (the pin's `averaged_poles`). The mesh is the same either way.
    ///
    /// [`NurbsSurface::pole_normal`]: scx_nurbs_surface::NurbsSurface::pole_normal
    pub averaged_poles: Vec<AveragedPole>,
    /// Each edge segment where the body touches itself at the spec's resolution, two lobes
    /// meeting along an edge: a side of four triangles, two of the edge's faces and two of a
    /// face across it, each pair one each way round (the pin's mesh there). Its ends are nodes
    /// a planar face's boundary passes twice (scx-tess's boundary pinch, the pin's
    /// `snap_touches`). The mesh is closed and wound out, but not a 2-manifold there.
    pub pinched: Vec<PinchedSide>,
    /// A display plan's faces with no form, each with why (scx-tess's `display_plan`): drawn
    /// from the mesh.
    pub unformed: Vec<(FaceIndex, NoForm)>,
    /// A display plan's faces drawn on a proved approximant, each with its bound.
    pub approximated: Vec<(FaceIndex, Length)>,
    /// A display plan's faces drawn on a net whose bound is not proved
    /// ([`scx_num::cert::Owed::DisplayNet`]), each with the bound as far as it got (mm).
    pub sampled_forms: Vec<(FaceIndex, f64)>,
    /// A display plan's faces held to the chord by the sag measured at sample points, not
    /// proved: its curved faces (NURBS, procedural and analytic) under
    /// [`scx_num::cert::Proofs::Defer`] and [`scx_num::cert::Proofs::Sample`]
    /// (scx-tess's `display_plan`, [`scx_num::cert::Owed::SampledDisplayMesh`]). Their
    /// [`crate::Mesh::chord_bound`] entries are the sag measured. Empty under
    /// [`scx_num::cert::Proofs::Prove`].
    pub deferred_sag: Vec<FaceIndex>,
    /// A display plan's edges sampled by the sag measured at sample points, not proved: its
    /// NURBS edges under [`scx_num::cert::Proofs::Defer`] and [`scx_num::cert::Proofs::Sample`]
    /// (scx-tess's `display_plan`, the edge chord's bound site
    /// [`scx_num::cert::Owed::SampledEdgeChord`]), in edge order. Their
    /// [`crate::EdgePolyline::chord`] is the largest sag measured. Empty under
    /// [`scx_num::cert::Proofs::Prove`].
    pub sampled_edges: Vec<EdgeIndex>,
    /// Open edges drawn as one segment, where an edge has two at the least, because the search
    /// for a point of the curve apart from both vertices by the resolution found none, as on an
    /// edge barely longer than it; in edge order. The chord still holds. A closed edge with no
    /// loop is in [`PlanStats::unsampled_edges`] instead
    /// ([`TessRefusal::LoopTooSmall`](crate::TessRefusal::LoopTooSmall)).
    pub short_edges: Vec<EdgeIndex>,
    /// The mark of the edge chord's bound site where its sampled arm took
    /// [`PlanStats::sampled_edges`]: [`Basis::Deferred`] of the site's kind
    /// ([`PlanStats::edges_owe`]); `None` where none was.
    pub edges_basis: Option<Basis>,
    /// A display plan's faces whose turning bound was relaxed because a face they share an
    /// edge with is bounded by more than [`crate::MAX_ANGLE_BOUNDARY`] segments (the pin's
    /// crowded-face rule, [`crate::TessSpec::relaxed`]), in face order: their curved edges and
    /// their own triangles hold the chord, not the asked angle, each owing
    /// [`scx_num::cert::Owed::RelaxedAngle`] ([`PlanStats::relaxed_owe`]). Only under
    /// [`scx_num::cert::Proofs::Sample`] (scx-tess's `display_plan`); empty otherwise.
    pub relaxed_faces: Vec<FaceIndex>,
    /// The mark of the crowded-face decision site where its sampled arm chose which faces to
    /// relax (under [`scx_num::cert::Proofs::Sample`], with an angle asked, whether or not it
    /// relaxed any): [`Basis::Decided`] of the site's kind ([`PlanStats::relaxed_owe`]);
    /// `None` otherwise.
    pub relaxed_basis: Option<Basis>,
    /// A display plan's faces whose sampled lattice was thinned to the lattice cap, each with
    /// the sag measured over its triangles and the caps that bound it (the pin's
    /// `over_tolerance`): under [`scx_num::cert::Proofs::Defer`] and
    /// [`scx_num::cert::Proofs::Sample`] such a face's refinement adds at most the pin's
    /// `MAX_REFINE` points, then keeps its last triangulation, so it may not hold the chord
    /// ([`OverChord::within`]); it is drawn, not refused (scx-tess's `display_plan`, the bound
    /// site [`scx_num::cert::Owed::ThinnedGrid`], its mark in
    /// [`PlanStats::over_chord_basis`]). In face order.
    pub over_chord: Vec<OverChord>,
    /// The mark of the thinned grid's bound site where its sampled arm capped a face's
    /// refinement ([`PlanStats::over_chord`]): [`Basis::Deferred`] of the site's kind
    /// ([`PlanStats::over_chord_owe`]); `None` where none was.
    pub over_chord_basis: Option<Basis>,
    /// The mark of the side middle's bound site where its sampled arm read a display plan's
    /// sampled faces (its [`PlanStats::deferred_sag`]) at each inner side's middle alone, the
    /// pin's way, not at its quarters too (under [`scx_num::cert::Proofs::Defer`] and
    /// [`scx_num::cert::Proofs::Sample`], scx-tess's `display_plan`, row PF4310 (b)):
    /// [`Basis::Deferred`] of the site's kind ([`PlanStats::side_middle_owe`]); `None` where
    /// none was.
    pub side_middle_basis: Option<Basis>,
    /// A display plan's faces that keep a triangle facing away from their surface (its normal
    /// against the surface's at its middle or, after minimum-angle shaping on a
    /// spline, at a corner or along a median). The display holds it by its sag
    /// alone as the pin's `mesher::sag::refine` holds every triangle: only under
    /// [`scx_num::cert::Proofs::Sample`] (scx-tess's `display_plan`, the display fold's
    /// decision site [`scx_num::cert::Owed::SampledDisplayFold`], row PF4501, its mark in
    /// [`PlanStats::folds_basis`]). Under [`scx_num::cert::Proofs::Prove`] and
    /// [`scx_num::cert::Proofs::Defer`] such a triangle fails and is refined. In face order.
    pub folds_held: Vec<FaceIndex>,
    /// The mark of the display fold's decision site where its sampled arm held a fold
    /// ([`PlanStats::folds_held`]): [`Basis::Decided`] of the site's kind
    /// ([`PlanStats::folds_owe`]); `None` where none was.
    pub folds_basis: Option<Basis>,
}

/// A face of a display plan meshed past its chord at a memory bound ([`PlanStats::over_chord`],
/// the pin's `OverTolerance`).
#[derive(Clone, Debug, PartialEq)]
pub struct OverChord {
    /// The face.
    pub face: FaceIndex,
    /// The farthest its triangles lie from its surface as measured at their middles and inner
    /// sides' middles (as the sampled grid's triangles are held, its boundary corners' gaps
    /// included): its [`crate::Mesh::chord_bound`] entry.
    pub sag: Length,
    /// Whether every triangle was measured and `sag` is within the chord after all: the
    /// refinement made up what the thinned lattice left.
    pub within: bool,
    /// The bounds that limited it, in the order met.
    pub caps: Vec<RefineCap>,
}

/// A memory bound of a display plan's face ([`OverChord::caps`], the pin's `Cap`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum RefineCap {
    /// The lattice's lines were thinned to at most the lattice cap's crossings (150 000, the
    /// pin's `MAX_FACE_GRID`): `asked` lines along `u` and `v`, `kept` of them.
    GridThinned {
        /// The lines along `u` and `v` the face's divisions asked.
        asked: [usize; 2],
        /// The lines kept.
        kept: [usize; 2],
    },
    /// The refinement stopped at its most points (20 000 a face, the pin's `MAX_REFINE`) or
    /// rounds, with a triangle still past the chord.
    Refine,
}

/// An edge segment where a mesh's lobes touch ([`PlanStats::pinched`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct PinchedSide {
    /// The edge.
    pub edge: EdgeIndex,
    /// The segment's ends, mesh point indices, in its polyline's sense.
    pub ends: [u32; 2],
}

impl PlanStats {
    /// The faces meshed.
    #[must_use]
    pub const fn meshed(&self) -> usize {
        self.planar + self.curved + self.grid
    }

    /// What the plan's sampled edges owe ([`PlanStats::sampled_edges`]): the kind of the
    /// edge chord's bound site ([`Owed::SampledEdgeChord`]) where its mark is
    /// ([`PlanStats::edges_basis`]), the typed warning a caller reports.
    #[must_use]
    pub fn edges_owe(&self) -> Option<Owed> {
        self.edges_basis.and_then(|b| b.owes())
    }

    /// What the plan's relaxing owes: the kind of the crowded-face decision site
    /// ([`Owed::RelaxedAngle`]) where its mark is ([`PlanStats::relaxed_basis`]), the typed
    /// warning a caller reports.
    #[must_use]
    pub fn relaxed_owe(&self) -> Option<Owed> {
        self.relaxed_basis.and_then(|b| b.owes())
    }

    /// What the plan's capped faces owe: the kind of the thinned grid's bound site
    /// ([`Owed::ThinnedGrid`]) where its mark is ([`PlanStats::over_chord_basis`]), the typed
    /// warning a caller reports.
    #[must_use]
    pub fn over_chord_owe(&self) -> Option<Owed> {
        self.over_chord_basis.and_then(|b| b.owes())
    }

    /// What the plan's held folds owe: the kind of the display fold's decision site
    /// ([`Owed::SampledDisplayFold`]) where its mark is ([`PlanStats::folds_basis`]), the
    /// typed warning a caller reports.
    #[must_use]
    pub fn folds_owe(&self) -> Option<Owed> {
        self.folds_basis.and_then(|b| b.owes())
    }

    /// What the plan's sampled faces' side readings owe: the kind of the side middle's bound
    /// site ([`Owed::SampledSideMiddle`]) where its mark is ([`PlanStats::side_middle_basis`]),
    /// the typed warning a caller reports.
    #[must_use]
    pub fn side_middle_owe(&self) -> Option<Owed> {
        self.side_middle_basis.and_then(|b| b.owes())
    }
}

/// A face left out of a plan, and why.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct RefusedFace {
    /// The face.
    pub face: FaceIndex,
    /// Why.
    pub reason: TessError,
}

/// An edge left out of a plan, and why.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct RefusedEdge {
    /// The edge.
    pub edge: EdgeIndex,
    /// Why.
    pub reason: TessError,
}

/// A face a shaped plan left with a triangle sharper than the angle asked.
#[derive(Clone, Debug, PartialEq)]
pub struct Unshaped {
    /// The face.
    pub face: FaceIndex,
    /// Its sharpest triangle's smallest angle in space, in radians, the boundary's own
    /// corners counted (the pin's `smallest_angle`); triangles on a pole or within the
    /// resolution are not.
    pub angle: f64,
    /// What limited its shaping, each once, in the order met (the pin's `Unshaped::limits`);
    /// empty where nothing did and a triangle is still sharper than the angle.
    pub limits: Vec<ShapeLimit>,
}

/// What stopped the shaping of a face ([`Unshaped::limits`], the pin's `ShapeLimit`).
///
/// The pin's variants scx's shaping (scx-tess's `shape`) cannot meet are left out:
/// - `Seeds`: scx lays no capped lattice of seeds before shaping;
/// - `EdgeNodes`: scx has no per-edge node budget; an edge cut is bounded by the cut rounds
///   ([`ShapeLimit::Rounds`]);
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ShapeLimit {
    /// The face's shaping ran out of points with points still asked: it adds at most
    /// `shape::MOST_POINTS` (200000) less the face's own points, as the pin's
    /// `MAX_MESH_REFINE`. Also named where shaping, so bounded, left a triangle off the chord:
    /// the face then keeps its triangulation held to the chord, unshaped.
    Points,
    /// A point would encroach on an edge's segment, and the rounds of cutting edges
    /// (`face::CUT_ROUNDS`, 16 a body, the pin's `MAX_SPLIT_ROUNDS`) had run out: the segment
    /// was kept whole.
    Rounds,
    /// A point would encroach on a boundary side on no edge (a pole's collapsed side, a pole
    /// cap's ring side with no off-centre left), which no node can be put on: kept whole.
    SidesOnNoEdge,
    /// The point lies nearer a corner around it than a quarter of the triangle's longest side
    /// in space (the pin's `CROWDED`): not added, as it would make a sliver.
    Crowded,
    /// A triangle too flat to have a circumcentre, or of no more area than `(1e-3 chord)^2`
    /// (the pin's `floor`), is still too sharp: left as it is.
    Floor,
    /// A triangle's sharpest corner is a corner of the boundary sharper than the angle, between
    /// two of its segments: no point inside the face widens it.
    Corner,
    /// A point would encroach on a boundary side no longer than `shape::SHORTEST` resolution
    /// zones, too short to cut, or on a side of a tangent cusp's strip where it is narrower than
    /// the zone: the face is narrower there than splitting sides can widen.
    Narrow,
}

/// A pole whose triangles' corners have the mean of their normals, because the face's net
/// refused its limit normal there ([`PlanStats::averaged_poles`]).
#[derive(Clone, Debug, PartialEq)]
pub struct AveragedPole {
    /// The face.
    pub face: FaceIndex,
    /// The pole's point.
    pub point: Point3,
    /// The `uv` of the face's triangle corners at it.
    pub uv: Vec<Point2>,
    /// Why the net has no limit normal there.
    pub reason: NurbsSurfaceError,
}
