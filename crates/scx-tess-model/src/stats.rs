// Written for solidcorex. Apache-2.0.
//! [`PlanStats`]: what scx-tess's `plan` reports about its faces and edges, how each
//! face was meshed and what was left out.

use crate::index::{EdgeIndex, FaceIndex};
use scx_num::cert::Owed;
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
    /// [`Owed::LenientFill`] where a face is in [`PlanStats::lenient`]: for the caller that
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
    /// proved: its NURBS and procedural faces under [`scx_num::cert::Proofs::Defer`]
    /// (scx-tess's `display_plan`, [`scx_num::cert::Owed::SampledDisplayMesh`]). Their
    /// [`crate::Mesh::chord_bound`] entries are the sag measured. Empty under
    /// [`scx_num::cert::Proofs::Prove`].
    pub deferred_sag: Vec<FaceIndex>,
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
