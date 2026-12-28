// Written for solidcorex. Apache-2.0.
//! The model's topology: bodies down to vertices, each named by a string id.
//!
//! Every reference is the referred entity's id, as the source writes it. A reference that names
//! nothing, or an entity of the wrong kind, is the reader's to refuse; the types do not prevent
//! it, so a test can build any hostile model directly.

use crate::definition::Source;
use crate::geometry::{Curve, Pcurve, Placement, Surface};

/// A neutral model: the entities of one source, by kind, in the source's order.
#[derive(Clone, Debug, PartialEq)]
pub struct Model {
    /// The length unit every length and point is in.
    pub units: LengthUnit,
    /// The source's linear tolerance in `units`: how far apart two points it holds to be one
    /// may be. `None` where the source states none.
    pub tolerance: Option<f64>,
    /// The source's description, line by line (as STEP's `FILE_DESCRIPTION`): free text an
    /// application carries with the model. scx's writer ends it with `not certified: ..` lines
    /// where the body written is not certified (research 105 §5.3), which a reader of the model
    /// gives back through `scx_cadir::write::Provenance::read`; empty where the source says
    /// nothing.
    pub description: Vec<String>,
    /// The bodies.
    pub bodies: Vec<Body>,
    /// The regions of the bodies.
    pub regions: Vec<Region>,
    /// The shells of the regions.
    pub shells: Vec<Shell>,
    /// The faces of the shells.
    pub faces: Vec<Face>,
    /// The loops of the faces.
    pub loops: Vec<Loop>,
    /// The coedges of the loops.
    pub coedges: Vec<Coedge>,
    /// The edges.
    pub edges: Vec<Edge>,
    /// The vertices.
    pub vertices: Vec<Vertex>,
    /// The curves edges lie on, and curves other carriers are made from.
    pub curves: Vec<Curve>,
    /// The surfaces faces lie on, and surfaces other carriers are placed from.
    pub surfaces: Vec<Surface>,
    /// Surfaces and curves of other documents, kept for the definitions made from them; empty
    /// in a model whose definitions, if any, are its own.
    pub sources: Vec<Source>,
}

/// The unit a model's lengths are in. Angles are always radians.
#[derive(Clone, Debug, PartialEq)]
pub enum LengthUnit {
    /// The millimetre.
    Millimetre,
    /// The centimetre.
    Centimetre,
    /// The metre.
    Metre,
    /// The inch (25.4 mm).
    Inch,
    /// The foot (304.8 mm).
    Foot,
    /// Another unit, by its name and its size in millimetres as the source states them. The
    /// size may be hostile (zero, negative, not finite); the reader refuses such a model.
    Other {
        /// The source's name for it.
        name: String,
        /// One unit in millimetres.
        millimetres: f64,
    },
}

impl LengthUnit {
    /// One unit in millimetres, as stated (an [`Other`](Self::Other) unit's size is not
    /// checked here).
    pub fn millimetres(&self) -> f64 {
        match self {
            Self::Millimetre => 1.0,
            Self::Centimetre => 10.0,
            Self::Metre => 1000.0,
            Self::Inch => 25.4,
            Self::Foot => 304.8,
            Self::Other { millimetres, .. } => *millimetres,
        }
    }
}

/// Whether an entity runs with the one it refers to (STEP's `same_sense` or `orientation`,
/// `.T.`) or against it.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Sense {
    /// With it: a face's normal is its surface's, a coedge runs its edge from start to end.
    Forward,
    /// Against it.
    Reversed,
}

/// What a body is meant to be.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum BodyKind {
    /// Closed shells bounding volume.
    Solid,
    /// Faces bounding no volume.
    Sheet,
    /// Edges only.
    Wire,
    /// A mixture the source does not classify.
    General,
}

/// A body: its regions, and where the source places it.
#[derive(Clone, Debug, PartialEq)]
pub struct Body {
    /// The source's id.
    pub id: String,
    /// The source's name for it, where it gives one.
    pub name: Option<String>,
    /// What it is meant to be.
    pub kind: BodyKind,
    /// Its regions, by id.
    pub regions: Vec<String>,
    /// Where the source places it (CADIR's body transform), its translation in `units`; `None`
    /// where it is where its carriers are. The reader accepts only a rigid one and gives it
    /// back checked; it does not move the body.
    pub placement: Option<Placement>,
}

/// A region of a body: the shells that bound it.
#[derive(Clone, Debug, PartialEq)]
pub struct Region {
    /// The source's id.
    pub id: String,
    /// The body it belongs to.
    pub body: String,
    /// The shells bounding it, by id. In a solid the first bounds it from outside and the rest
    /// are voids (CADIR's rule, and STEP's `BREP_WITH_VOIDS`); in a sheet the order means
    /// nothing.
    pub shells: Vec<String>,
}

/// A shell: the connected faces, wire edges and free vertices of one boundary of a region.
#[derive(Clone, Debug, PartialEq)]
pub struct Shell {
    /// The source's id.
    pub id: String,
    /// The region it bounds.
    pub region: String,
    /// Its faces, by id.
    pub faces: Vec<String>,
    /// Its edges that bound no face, by id.
    pub wire_edges: Vec<String>,
    /// Its vertices that bound no edge, by id.
    pub free_vertices: Vec<String>,
}

/// A face: a piece of a surface bounded by loops.
#[derive(Clone, Debug, PartialEq)]
pub struct Face {
    /// The source's id.
    pub id: String,
    /// The shell it belongs to.
    pub shell: String,
    /// The surface it lies on, by id.
    pub surface: String,
    /// Whether its normal is the surface's.
    pub sense: Sense,
    /// Its loops.
    pub loops: FaceLoops,
    /// Its own tolerance in the model's unit, where the source states one.
    pub tolerance: Option<f64>,
}

/// A face's loops, and which one bounds it from outside where the source says.
#[derive(Clone, Debug, PartialEq)]
pub enum FaceLoops {
    /// No loop is marked outer (STEP's `FACE_BOUND` only): the reader finds it.
    Unspecified(Vec<String>),
    /// One loop is marked outer (STEP's `FACE_OUTER_BOUND`).
    Classified {
        /// The outer loop, by id.
        outer: String,
        /// The others, by id.
        inner: Vec<String>,
    },
}

/// A loop of a face.
#[derive(Clone, Debug, PartialEq)]
pub struct Loop {
    /// The source's id.
    pub id: String,
    /// The face it bounds.
    pub face: String,
    /// What it is made of.
    pub boundary: Boundary,
}

/// What a loop is made of.
#[derive(Clone, Debug, PartialEq)]
pub enum Boundary {
    /// A single vertex (STEP's `VERTEX_LOOP`): a point bound, as at the pole of a sphere.
    Vertex(String),
    /// Coedges in order, by id, each starting where the one before ends, in the face's senses
    /// about its normal (the region on the left).
    Ring(Vec<String>),
}

/// One use of an edge by a loop.
#[derive(Clone, Debug, PartialEq)]
pub struct Coedge {
    /// The source's id.
    pub id: String,
    /// The loop it belongs to.
    pub owner_loop: String,
    /// The edge it uses.
    pub edge: String,
    /// Whether it runs the edge from its start to its end.
    pub sense: Sense,
    /// Its image in its face's surface carrier's chart, where the source states one exactly;
    /// `None` where it states none (a reader then makes its own from the edge and the surface).
    pub pcurve: Option<Pcurve>,
}

/// An edge: a piece of a curve between two vertices.
#[derive(Clone, Debug, PartialEq)]
pub struct Edge {
    /// The source's id.
    pub id: String,
    /// What carries it.
    pub carrier: EdgeCarrier,
    /// The vertex it starts at.
    pub start: String,
    /// The vertex it ends at (the start again for a closed edge).
    pub end: String,
    /// Its own tolerance in the model's unit, where the source states one.
    pub tolerance: Option<f64>,
}

/// What an edge lies on, as much as the source states.
#[derive(Clone, Debug, PartialEq)]
pub enum EdgeCarrier {
    /// Nothing: neither a curve nor parameters.
    Free,
    /// Parameters on no curve.
    Endpoints([f64; 2]),
    /// A curve, by id, with the edge's extent given only by its vertices.
    Curve(String),
    /// A curve, by id, and the edge's parameters on it, start then end.
    Bounded {
        /// The curve.
        curve: String,
        /// The parameters of the start and the end.
        interval: [f64; 2],
    },
}

/// A vertex: a point.
#[derive(Clone, Debug, PartialEq)]
pub struct Vertex {
    /// The source's id.
    pub id: String,
    /// Where it is, in the model's unit.
    pub point: [f64; 3],
    /// Its own tolerance in the model's unit, where the source states one.
    pub tolerance: Option<f64>,
}
