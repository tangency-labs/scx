// Written for solidcorex. Apache-2.0.
//! A solid sewn from face descriptions (KC-24): each face is its boundary loops (lines,
//! circular arcs and Bézier chains, counter-clockwise about the outward normal, holes
//! clockwise) and its surface (the plane of the boundary, revolved from a line, extruded from
//! an arc, or ruled between two Bézier chains). Ported from the pin's SolidCraft kernel
//! `sew.rs` (`sew`, `welded`, `key`, `Builder`, `chain`, `ruled_pcurve`, `plane_of`,
//! `revolved`, `outward`, `arc_curve`, `circumcentre`, `components`, `sew_touching`),
//! for solids whose faces are known exactly, such as folded sheet metal.
//!
//! - **Coincidence from the caller.** Vertices and edges at the same places are shared: two
//!   points are one vertex when they fall in one cell of a grid of `near`, or within `near` of
//!   each other across a cell's border (the pin's `key` grid at 1e-6 mm and its `WELD`, both
//!   1e-6 mm, taken here as the caller's one [`Length`]). An edge is shared by its two end
//!   vertices and, for an arc or a chain, the cell of a middle point.
//! - **Topology as described.** No tolerance stitching: the faces are laid out as a
//!   [`SplineBody`] (one vertex per point, one edge per shared edge, each use in its sense) and
//!   assembled by [`spline_body`], whose `finish` checks what it builds. `scx_stitch` decides
//!   coincidence itself and keeps one edge where two sheets of material meet along a line, so
//!   this is a builder of its own.
//! - **Judged before it is laid out.** Every edge is used by exactly two faces, and separate
//!   pieces share no vertex; a description that does not close, or whose pieces touch only at
//!   a point, is refused by name ([`SewFault`]).
//!
//! - **Touching along an edge** ([`sew_touching`], the pin's `touching_sheets`, `edge_sheets`,
//!   `leaving`, `corner_fans`, `split_vertex_fans`, `join_touching_loops`): where four faces
//!   meet along a straight edge with material and empty wedges alternating round it, the
//!   four share one radial edge (scx's form of a body touching itself along a line,
//!   admitted by `scx_check` under `Contacts::Radial`; [`spline_body`] lists its fins
//!   counter-clockwise), with one vertex at each end; each fan of faces at a point gets its
//!   own vertex, and a face's loops meeting at a vertex become one loop through it twice.
//!   The pin gives each wedge an edge of its own (two coincident edges, SMLib's form), which
//!   scx's check rejects (ruling 12-06 SEW: SPLIT-END LINE CONTACT, PF1548).
//!
//! Not yet ported: cavities (a closed piece whose faces face into a hollow of another, the
//! pin's `assemble` nesting).

use core::fmt;
use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_base::union_find;
use scx_brep::FaceId;
use scx_brep::op::Cx;
use scx_curve::{Circle, Curve, Curve2, CurveError, Line, Line2};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::{Cone, Cylinder, Plane, Surface};

use crate::Made;
use crate::error::MakeError;
use crate::spline_body::{BodyKind, SplineBody, SplineEdge, SplineFace, SplinePcurve, spline_body};

/// Most control points of one Bézier chain edge (the pin's `MAX_CHAIN_POINTS`).
pub const MAX_CHAIN_POINTS: usize = 3 * 1024 + 1;
/// Highest degree of a Bézier chain's pieces (the pin's `MAX_CHAIN_DEGREE`).
pub const MAX_CHAIN_DEGREE: usize = 9;
/// Fewest and most faces of a sewn solid (the pin's `sew_impl` bounds).
pub const FACES: core::ops::RangeInclusive<usize> = 4..=200_000;
/// Most edge uses of a sewn solid (the pin's `sew_impl` edge budget).
pub const MAX_EDGE_USES: usize = 500_000;

/// A boundary edge of a [`SewFace`].
#[derive(Clone, Debug, PartialEq)]
pub enum SewEdge {
    /// The straight edge from `a` to `b`.
    Line {
        /// The start.
        a: Point3,
        /// The end.
        b: Point3,
    },
    /// The circular arc from `a` to `b` through `mid`.
    Arc {
        /// The start.
        a: Point3,
        /// The end.
        b: Point3,
        /// A point of the arc between them.
        mid: Point3,
    },
    /// A chain of Bézier pieces of degree `degree` (1 to [`MAX_CHAIN_DEGREE`]): `degree`·n + 1
    /// control points (n ≥ 1); the curve passes through `ctrl[0]`, `ctrl[degree]`, …
    /// `ctrl[degree·n]`. For curves with no exact line or arc form (a font's outline, a
    /// cut-out's edge traced across a sheet metal bend).
    Chain {
        /// The pieces' degree.
        degree: usize,
        /// The control points.
        ctrl: Arc<[Point3]>,
    },
}

impl SewEdge {
    /// The start and the end; `None` for a chain of no control point (refused as
    /// [`SewFault::DegenerateEdge`] when the faces are read).
    #[must_use]
    pub fn ends(&self) -> Option<(Point3, Point3)> {
        match self {
            Self::Line { a, b } | Self::Arc { a, b, .. } => Some((*a, *b)),
            Self::Chain { ctrl, .. } => Some((*ctrl.first()?, *ctrl.last()?)),
        }
    }

    /// The same edge, run the other way.
    #[must_use]
    pub fn reversed(&self) -> Self {
        match self {
            Self::Line { a, b } => Self::Line { a: *b, b: *a },
            Self::Arc { a, b, mid } => Self::Arc {
                a: *b,
                b: *a,
                mid: *mid,
            },
            Self::Chain { degree, ctrl } => Self::Chain {
                degree: *degree,
                ctrl: ctrl.iter().rev().copied().collect(),
            },
        }
    }

    /// A point telling apart edges with the same ends, whichever way they run (the pin's
    /// `mid_key`): an arc's middle, a chain's mean control point; `None` for a line.
    fn mid_key(&self, grid: Grid) -> Option<Key> {
        match self {
            Self::Line { .. } => None,
            Self::Arc { mid, .. } => Some(grid.key(*mid)),
            Self::Chain { ctrl, .. } => {
                // Summed in pairs from both ends, so the chain run either way gives the very
                // same point: a font's control points are simple fractions, whose mean can fall
                // exactly halfway between two steps of the key, where summing in another order
                // would round it to the other one.
                let n = ctrl.len();
                let sum = (0..n.div_ceil(2)).fold(Vec3::new(0.0, 0.0, 0.0), |s, i| {
                    match (ctrl.get(i), ctrl.get(n - 1 - i)) {
                        (Some(p), Some(q)) if i != n - 1 - i => s + (p.to_vec() + q.to_vec()),
                        (Some(p), _) => s + p.to_vec(),
                        _ => s,
                    }
                });
                Some(grid.key((sum * (1.0 / n.max(1) as f64)).to_point()))
            }
        }
    }

    /// Whether every point is finite and a chain's degree and count fit.
    fn valid(&self) -> bool {
        match self {
            Self::Line { a, b } => a.is_finite() && b.is_finite(),
            Self::Arc { a, b, mid } => a.is_finite() && b.is_finite() && mid.is_finite(),
            Self::Chain { degree, ctrl } => {
                (1..=MAX_CHAIN_DEGREE).contains(degree)
                    && ctrl.len() > *degree
                    && ctrl.len() <= MAX_CHAIN_POINTS
                    && (ctrl.len() - 1) % degree == 0
                    && ctrl.iter().all(|p| p.is_finite())
            }
        }
    }

    /// The edge with its ends moved by `f` (an arc's middle and a chain's inner control
    /// points stay).
    fn with_ends(&self, f: impl Fn(Point3) -> Point3) -> Self {
        match self {
            Self::Line { a, b } => Self::Line { a: f(*a), b: f(*b) },
            Self::Arc { a, b, mid } => Self::Arc {
                a: f(*a),
                b: f(*b),
                mid: *mid,
            },
            Self::Chain { degree, ctrl } => {
                let mut ctrl = ctrl.to_vec();
                let n = ctrl.len();
                for i in [0, n.saturating_sub(1)] {
                    if let Some(p) = ctrl.get_mut(i) {
                        *p = f(*p);
                    }
                }
                Self::Chain {
                    degree: *degree,
                    ctrl: ctrl.into(),
                }
            }
        }
    }
}

/// A [`SewFace`]'s surface.
#[derive(Clone, Debug, PartialEq)]
pub enum SewSurface {
    /// The plane of the boundary.
    Plane,
    /// The surface the line `a`→`b` sweeps turning about the axis through `axis_origin`
    /// along `axis`: a cylinder, a cone or a plane square to the axis.
    Revolved {
        /// The line's start.
        a: Point3,
        /// The line's end.
        b: Point3,
        /// A point of the axis.
        axis_origin: Point3,
        /// The axis direction.
        axis: Vec3,
    },
    /// The surface the arc from `a` to `b` through `mid` sweeps moving along `dir` (square to
    /// the arc's plane).
    Extruded {
        /// The arc's start.
        a: Point3,
        /// The arc's end.
        b: Point3,
        /// A point of the arc between them.
        mid: Point3,
        /// The way it moves.
        dir: Vec3,
    },
    /// The straight lines joining equal parameters of two Bézier chains of one degree with
    /// the same number of pieces, `a` and `b` running the same way; both chains lie on it as
    /// boundary edges.
    Ruled {
        /// The chain at `v = 0`.
        a: SewEdge,
        /// The chain at `v = 1`.
        b: SewEdge,
    },
}

/// A face to sew: its boundary loops (the outer one first, counter-clockwise about the
/// outward normal), its surface, and for a curved face a point on it with its outward
/// normal.
#[derive(Clone, Debug, PartialEq)]
pub struct SewFace {
    /// The loops.
    pub loops: Vec<Vec<SewEdge>>,
    /// The surface.
    pub surface: SewSurface,
    /// A point on the surface and the outward way there; `None` takes the surface's natural
    /// normal as outward (a plane's is the one its outer loop runs counter-clockwise about).
    pub probe: Option<(Point3, Vec3)>,
}

/// The faces of a [`sew`], in the order given.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SewnFaces {
    /// Face `i` is the one sewn from the `i`th description.
    pub faces: Vec<FaceId>,
}

/// Why face descriptions are refused by [`sew`].
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum SewFault {
    /// The coincidence length is not finite and above zero.
    Coincidence {
        /// What was given (mm).
        near: f64,
    },
    /// Fewer than 4 or more than 200000 faces ([`FACES`]).
    FaceCount {
        /// How many were given.
        count: usize,
    },
    /// More than [`MAX_EDGE_USES`] edge uses.
    EdgeBudget,
    /// A face's loop has no edge.
    EmptyLoop {
        /// The face.
        face: usize,
        /// The loop.
        lp: usize,
    },
    /// An edge with a point that is not finite, a chain whose degree or control point count
    /// does not fit, or ends that are one vertex.
    DegenerateEdge {
        /// The face.
        face: usize,
        /// The loop.
        lp: usize,
        /// The edge in the loop.
        edge: usize,
    },
    /// A plane face whose boundary has no area or leaves its plane by more than 1e-6 mm
    /// (the pin's bound; the document's zone where finer).
    NotPlanar {
        /// The face.
        face: usize,
    },
    /// A surface description that makes no surface: an arc through points in line, an axis or
    /// an extrusion of no direction, a line along the axis, an arc of no radius.
    Surface {
        /// The face.
        face: usize,
    },
    /// A ruled face's chains differ in degree or in pieces, or are not chains.
    RuledChains {
        /// The face.
        face: usize,
    },
    /// A curved face's probe finds no normal on its surface.
    Probe {
        /// The face.
        face: usize,
    },
    /// An arc edge through points in line.
    ArcInLine {
        /// The face.
        face: usize,
    },
    /// More than two faces use one edge (sew them with the touching sew).
    Nonmanifold,
    /// An edge is used by one face only: the faces do not close.
    Open,
    /// Separate pieces of the faces share a vertex: bodies touching only at a point.
    VertexContact,
    /// Faces meeting along an edge in the touching sew that cannot be told apart (two leaving
    /// it the same way and turning alike, lying on each other), or whose wedges of material do
    /// not alternate.
    AmbiguousContact,
    /// The touching sew's pieces meet only along edges: separate bodies, not one solid.
    EdgeContactOnly,
}

impl fmt::Display for SewFault {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Coincidence { near } => {
                write!(f, "a coincidence length of {near} mm is not above zero")
            }
            Self::FaceCount { count } => write!(f, "a solid needs 4 to 200000 faces, not {count}"),
            Self::EdgeBudget => write!(f, "more than {MAX_EDGE_USES} edge uses (budget)"),
            Self::EmptyLoop { face, lp } => write!(f, "face {face}: loop {lp} is empty"),
            Self::DegenerateEdge { face, lp, edge } => {
                write!(f, "face {face}: edge {edge} of loop {lp} is degenerate")
            }
            Self::NotPlanar { face } => write!(
                f,
                "face {face}: cannot attach a plane to a wire that is not on one plane"
            ),
            Self::Surface { face } => {
                write!(f, "face {face}: the surface description is degenerate")
            }
            Self::RuledChains { face } => write!(f, "face {face}: ruled chains differ in pieces"),
            Self::Probe { face } => write!(f, "face {face}: its probe finds no normal"),
            Self::ArcInLine { face } => write!(f, "face {face}: an arc through points in line"),
            Self::Nonmanifold => write!(f, "more than two faces use one edge"),
            Self::Open => write!(f, "the faces do not close"),
            Self::VertexContact => write!(f, "bodies touch only at a vertex"),
            Self::AmbiguousContact => write!(f, "ambiguous edge contact"),
            Self::EdgeContactOnly => write!(f, "bodies touch only along an edge"),
        }
    }
}

impl core::error::Error for SewFault {}

/// What [`sew`] does not make yet.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum SewUnsupported {
    /// A face revolved from a line skew to its axis or across it (a hyperboloid, or two
    /// nappes).
    SkewRevolution {
        /// The face.
        face: usize,
    },
    /// An arc wall extruded askew to its arc's axis.
    AskewExtrusion {
        /// The face.
        face: usize,
    },
    /// An edge of a ruled face that is neither one of its chains nor a ruling between their
    /// ends.
    EdgeAcrossRuled {
        /// The face.
        face: usize,
    },
    /// In the touching sew, an edge more than two faces meet along that is not four faces of
    /// planes, extruded arc walls and ruled walls.
    EdgeContact,
}

impl fmt::Display for SewUnsupported {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::SkewRevolution { face } => write!(
                f,
                "face {face}: a face revolved from a line skew to its axis or across it"
            ),
            Self::AskewExtrusion { face } => {
                write!(
                    f,
                    "face {face}: an arc wall extruded askew to its arc's axis"
                )
            }
            Self::EdgeAcrossRuled { face } => write!(f, "face {face}: an edge across a ruled face"),
            Self::EdgeContact => {
                write!(f, "an edge contact of other than four flat or ruled faces")
            }
        }
    }
}

impl core::error::Error for SewUnsupported {}

const fn refuse(fault: SewFault) -> MakeError {
    MakeError::Sew(fault)
}

const fn unsupported(u: SewUnsupported) -> MakeError {
    MakeError::SewUnsupported(u)
}

/// A cell of the coincidence grid.
type Key = (i64, i64, i64);

/// The coincidence grid: cells of `near` (the pin's `key`, `1e6` cells a millimetre).
#[derive(Clone, Copy)]
struct Grid {
    near: f64,
}

impl Grid {
    fn key(self, p: Point3) -> Key {
        // A saturating cast: a point far past the grid lands in its last cell.
        #[expect(clippy::cast_possible_truncation, reason = "the cell index saturates")]
        let q = |x: f64| (x / self.near).round() as i64;
        (q(p.x), q(p.y), q(p.z))
    }
}

/// The faces with every edge end within `near` of an end met earlier in a neighbouring cell
/// of the grid moved onto that end, so that [`Grid::key`] finds one vertex for both (the pin's
/// `welded`); `None` when no end moves. The grid alone joins ends in one cell, but not two ends
/// a hair apart on either side of a cell's border: a corner at x = 84.0764335 lies on a border,
/// and the same corner worked out again through a bend can land 1e-14 mm to the other side.
fn welded(faces: &[SewFace], grid: Grid) -> Option<Vec<SewFace>> {
    // The end each cell's ends weld to: the first met in it, or a nearer one in a neighbour.
    let mut at: BTreeMap<Key, Point3> = BTreeMap::new();
    let mut moves = false;
    for f in faces {
        // A ruled surface's chains end on the vertices of its boundary.
        let ruled: Vec<&SewEdge> = match &f.surface {
            SewSurface::Ruled { a, b } => vec![a, b],
            _ => Vec::new(),
        };
        for e in f.loops.iter().flatten().chain(ruled) {
            // An edge of no ends has nothing to weld; it is refused once welding is done.
            let Some((a, b)) = e.ends() else { continue };
            for p in [a, b] {
                let k = grid.key(p);
                if !p.is_finite() || at.contains_key(&k) {
                    continue;
                }
                let mut near = None;
                'cells: for dx in -1i64..=1 {
                    for dy in -1i64..=1 {
                        for dz in -1i64..=1 {
                            let n = (
                                k.0.saturating_add(dx),
                                k.1.saturating_add(dy),
                                k.2.saturating_add(dz),
                            );
                            if n != k
                                && let Some(q) = at.get(&n).filter(|q| q.distance(p) < grid.near)
                            {
                                near = Some(*q);
                                break 'cells;
                            }
                        }
                    }
                }
                moves |= near.is_some();
                at.insert(k, near.unwrap_or(p));
            }
        }
    }
    if !moves {
        return None;
    }
    let weld = |p: Point3| {
        if p.is_finite() {
            at.get(&grid.key(p))
                .copied()
                .filter(|q| grid.key(*q) != grid.key(p))
                .unwrap_or(p)
        } else {
            p
        }
    };
    Some(
        faces
            .iter()
            .map(|f| SewFace {
                loops: f
                    .loops
                    .iter()
                    .map(|l| l.iter().map(|e| e.with_ends(weld)).collect())
                    .collect(),
                surface: match &f.surface {
                    SewSurface::Ruled { a, b } => SewSurface::Ruled {
                        a: a.with_ends(weld),
                        b: b.with_ends(weld),
                    },
                    s => s.clone(),
                },
                probe: f.probe,
            })
            .collect(),
    )
}

/// A face's loops as uses: an edge index and its sense.
type Loops = Vec<Vec<(usize, Sense)>>;

/// The edge-sharing key: its end cells and fans and its middle's cell. The four uses of a
/// contact line share one key, so the line is one radial edge.
type EdgeKey = (Key, usize, Key, usize, Option<Key>);

/// The vertices and edges of the faces being sewn, shared by key (the pin's `Builder`).
struct Builder {
    grid: Grid,
    points: Vec<Point3>,
    /// Vertices (index and point) by cell and fan.
    verts: BTreeMap<(Key, usize), (usize, Point3)>,
    edges: Vec<SplineEdge>,
    by_key: BTreeMap<EdgeKey, usize>,
}

impl Builder {
    /// The vertex of fan `fan` in `p`'s cell, made at `p` if there is none yet: its index
    /// and its point.
    fn vertex(&mut self, p: Point3, fan: usize) -> (usize, Point3) {
        let k = (self.grid.key(p), fan);
        if let Some(v) = self.verts.get(&k) {
            return *v;
        }
        self.points.push(p);
        let v = (self.points.len() - 1, p);
        self.verts.insert(k, v);
        v
    }

    /// Where the vertex at `p` is (the first point met in its cell), `p` itself before any.
    fn at(&self, p: Point3) -> Point3 {
        self.verts
            .get(&(self.grid.key(p), 0))
            .map_or(p, |&(_, q)| q)
    }

    /// The edge `e` between the vertices of fans `fans` at its ends, and the sense a use
    /// running along `e` has on it.
    fn edge(
        &mut self,
        e: &SewEdge,
        (a, b): (Point3, Point3),
        face: usize,
        (fa, fb): (usize, usize),
    ) -> Result<(usize, Sense), MakeError> {
        let mid = e.mid_key(self.grid);
        let (ka, kb) = (self.grid.key(a), self.grid.key(b));
        if let Some(found) = self.by_key.get(&(ka, fa, kb, fb, mid)) {
            return Ok((*found, Sense::Forward));
        }
        if let Some(found) = self.by_key.get(&(kb, fb, ka, fa, mid)) {
            return Ok((*found, Sense::Reversed));
        }
        let ((va, pa), (vb, pb)) = (self.vertex(a, fa), self.vertex(b, fb));
        let (curve, interval) = match e {
            SewEdge::Line { .. } => (Curve::Line(Line::new(pa, pb - pa)?), unit()?),
            SewEdge::Arc { mid, .. } => {
                arc_curve(pa, pb, *mid)?.ok_or_else(|| refuse(SewFault::ArcInLine { face }))?
            }
            SewEdge::Chain { .. } => {
                let (knots, points) = chain(e, pa, pb)?;
                // chain() always gives the end knots; none is our defect.
                let Some(&n) = knots.last() else {
                    return Err(MakeError::Defect(crate::error::Defect::Interval));
                };
                let SewEdge::Chain { degree, .. } = e else {
                    return Err(MakeError::Defect(crate::error::Defect::Interval));
                };
                let knots = KnotVector::new(*degree, knots).map_err(CurveError::from)?;
                let curve = NurbsCurve::new(knots, points, None).map_err(CurveError::from)?;
                (Curve::Nurbs(Arc::new(curve)), span(0.0, n)?)
            }
        };
        self.edges.push(SplineEdge {
            curve,
            interval,
            ends: [va, vb],
            accuracy: None,
        });
        let id = self.edges.len() - 1;
        self.by_key.insert((ka, fa, kb, fb, mid), id);
        Ok((id, Sense::Forward))
    }
}

/// `[0, 1]`.
fn unit() -> Result<Extent1d, MakeError> {
    span(0.0, 1.0)
}

fn span(a: f64, b: f64) -> Result<Extent1d, MakeError> {
    Extent1d::new(a, b).ok_or(MakeError::Defect(crate::error::Defect::Interval))
}

/// A Bézier chain as a B-spline of its degree (inner knots as many times as the degree)
/// ending on `a` and `b` (its vertices) (the pin's `chain`). The chain
/// must be [`SewEdge::valid`].
fn chain(e: &SewEdge, a: Point3, b: Point3) -> Result<(Vec<f64>, Vec<[f64; 3]>), MakeError> {
    let SewEdge::Chain { degree, ctrl } = e else {
        return Err(MakeError::Defect(crate::error::Defect::Interval));
    };
    let d = *degree;
    let n = (ctrl.len() - 1) / d;
    let mut knots = vec![0.0; d + 1];
    for i in 1..n {
        knots.extend(core::iter::repeat_n(i as f64, d));
    }
    knots.extend(core::iter::repeat_n(n as f64, d + 1));
    let mut pts: Vec<[f64; 3]> = ctrl.iter().map(|p| p.to_array()).collect();
    if let Some(first) = pts.first_mut() {
        *first = a.to_array();
    }
    if let Some(last) = pts.last_mut() {
        *last = b.to_array();
    }
    Ok((knots, pts))
}

/// The exact pcurve of an edge of a ruled face `(1 − v)·A(u) + v·B(u)` (`rows` its chains A
/// and B, on `[0, n]`), over the edge's parameter (the pin's `ruled_pcurve`): a chain lying on
/// A or B either way round is `(t or n − t, 0 or 1)`, and a line from a corner of A to the
/// corner of B at the same `u` is a ruling, `(u, t)`. `None` for any other edge.
fn ruled_pcurve(
    e: &SplineEdge,
    knots: &[f64],
    rows: [&[[f64; 3]]; 2],
    near: f64,
) -> Option<Curve2> {
    let n = *knots.last()?;
    let close =
        |p: [f64; 3], q: &[f64; 3]| Point3::from_array(p).distance(Point3::from_array(*q)) <= near;
    match &e.curve {
        Curve::Nurbs(c) => {
            let points = c.points();
            for (v, row) in [0.0, 1.0].into_iter().zip(rows) {
                if row.len() != points.len() || c.knots() != knots {
                    continue;
                }
                let forward = points.iter().zip(row).all(|(p, q)| close(*p, q));
                let backward = points
                    .iter()
                    .zip(row.iter().rev())
                    .all(|(p, q)| close(*p, q));
                // The edge's own knots are the chain's `0..n` (both are [`chain`]'s), so `u`
                // runs with its parameter or against it.
                if forward {
                    return Line2::new(Point2::new(0.0, v), Vec2::new(1.0, 0.0))
                        .ok()
                        .map(Curve2::Line);
                }
                if backward {
                    return Line2::new(Point2::new(n, v), Vec2::new(-1.0, 0.0))
                        .ok()
                        .map(Curve2::Line);
                }
            }
            None
        }
        Curve::Line(line) => {
            let corner = |p: Point3| -> Option<[f64; 2]> {
                for (v, row) in [0.0, 1.0].into_iter().zip(rows) {
                    if row.first().is_some_and(|q| close(p.to_array(), q)) {
                        return Some([0.0, v]);
                    }
                    if row.last().is_some_and(|q| close(p.to_array(), q)) {
                        return Some([n, v]);
                    }
                }
                None
            };
            let start = line.point(e.interval.min());
            let end = line.point(e.interval.max());
            let (s, z) = (corner(start)?, corner(end)?);
            #[expect(clippy::float_cmp, reason = "corners are exact 0, 1 or n")]
            let ruling = s[0] == z[0] && s[1] != z[1];
            ruling
                .then(|| Line2::new(Point2::new(s[0], s[1]), Vec2::new(0.0, z[1] - s[1])).ok())
                .flatten()
                .map(Curve2::Line)
        }
        _ => None,
    }
}

/// The points of an edge a plane is fitted through: its ends, an arc's middle, a chain's
/// control points.
fn edge_points(e: &SewEdge) -> Vec<Point3> {
    match e {
        SewEdge::Line { a, b } => vec![*a, *b],
        SewEdge::Arc { a, b, mid } => vec![*a, *mid, *b],
        SewEdge::Chain { ctrl, .. } => ctrl.to_vec(),
    }
}

/// The plane of a face's boundary (the pin's `plane_of`): through the mean of its points
/// (arcs' midpoints and chains' control points included), its normal the one the outer loop
/// runs counter-clockwise about, summed about that mean (about a far origin the rounding of
/// the sum grows with the square of the distance, and turns a thin face's short normal). None
/// when the boundary has no area or leaves the plane by more than `flat`.
fn plane_of(f: &SewFace, flat: f64) -> Option<Plane> {
    let all: Vec<Point3> = f.loops.iter().flatten().flat_map(edge_points).collect();
    let sum = all
        .iter()
        .fold(Vec3::new(0.0, 0.0, 0.0), |s, p| s + p.to_vec());
    let mean = (sum * (1.0 / all.len().max(1) as f64)).to_point();
    let n = f
        .loops
        .first()?
        .iter()
        .fold(Vec3::new(0.0, 0.0, 0.0), |n, e| {
            let p = edge_points(e);
            p.iter()
                .zip(p.iter().skip(1))
                .fold(n, |n, (a, b)| n + (*a - mean).cross(*b - mean))
        });
    let n = Vec3::from(n.normalized()?);
    if !mean.is_finite() || all.iter().any(|p| (*p - mean).dot(n).abs() > flat) {
        return None;
    }
    let t = if n.x.abs() < 0.9 {
        Vec3::new(1.0, 0.0, 0.0)
    } else {
        Vec3::new(0.0, 1.0, 0.0)
    };
    Frame::new(mean, n, t).map(Plane::new)
}

/// The surface the line `a`→`b` sweeps turning about the axis (the pin's `revolved`): a
/// cylinder (the line along the axis), a plane (square to it) or a cone (in a plane through
/// it). `Ok(None)` for a degenerate description; a line skew to the axis sweeps a hyperboloid,
/// which is unsupported.
fn revolved(
    a: Point3,
    b: Point3,
    origin: Point3,
    axis: Vec3,
    face: usize,
) -> Result<Option<Surface>, MakeError> {
    let Some(k) = axis.normalized().map(Vec3::from) else {
        return Ok(None);
    };
    let foot = |p: Point3| origin + k * (p - origin).dot(k);
    let (ra, rb) = (a - foot(a), b - foot(b));
    let along = (b - a).dot(k);
    let scale = ra.length().max(rb.length());
    // The pin's constants: 1e-12 mm of radius is on the axis, 1e-9 of the scale squared is
    // in line.
    if scale.is_nan() || scale <= 1e-12 {
        return Ok(None);
    }
    if ra.cross(rb).length() > 1e-9 * scale * scale || ra.dot(rb) < 0.0 {
        return Err(unsupported(SewUnsupported::SkewRevolution { face }));
    }
    let Some(x) = (if ra.length() >= rb.length() { ra } else { rb }).normalized() else {
        return Ok(None);
    };
    let x = Vec3::from(x);
    if along.abs() <= 1e-12 * (b - a).length() {
        return Ok(Frame::new(foot(a), k, x).map(|f| Surface::Plane(Plane::new(f))));
    }
    let slope = (rb.length() - ra.length()) / along;
    if slope.abs() <= 1e-12 {
        let Some(frame) = Frame::new(foot(a), k, x) else {
            return Ok(None);
        };
        return Ok(Some(Surface::Cylinder(Cylinder::new(
            frame,
            Length::from_mm(ra.length()),
            Sense::Forward,
        )?)));
    }
    // The cone widens along its z.
    let z = if slope > 0.0 { k } else { k * -1.0 };
    let Some(frame) = Frame::new(foot(a), z, x) else {
        return Ok(None);
    };
    Ok(Some(Surface::Cone(Cone::new(
        frame,
        Length::from_mm(ra.length()),
        fmath::atan(slope.abs()),
        Sense::Forward,
    )?)))
}

/// The centre of the circle through three points (the pin's `circumcentre`); None when they
/// are in line.
fn circumcentre(a: Point3, b: Point3, c: Point3) -> Option<Point3> {
    let (u, v) = (b - a, c - a);
    let w = u.cross(v);
    let d = 2.0 * w.dot(w);
    if d.is_nan() || d <= 1e-300 {
        return None;
    }
    let p = a + (v.cross(w) * u.dot(u) + w.cross(u) * v.dot(v)) * (1.0 / d);
    p.is_finite().then_some(p)
}

/// Below this sagitta-to-half-chord ratio an arc is the exact rational quadratic from its
/// ends and midpoint, rather than a circle about its circumcentre (the pin's `FLAT_ARC`): the
/// centre of an arc 12 mm long with a 0.08 µm sagitta (a 225 m radius) is found to about
/// 1e-6 mm, and the circle about it would miss the arc's own ends by as much.
const FLAT_ARC: f64 = 1e-2;

/// How far a planar face's points may stand from its plane (mm): the pin's `plane_of` bound.
const FLAT: f64 = 1e-6;

/// The arc from `a` to `b` through `mid` and its interval (the pin's `arc_curve`): a circle
/// (angle from `a`), or for a flat arc one rational quadratic, the middle control point on the
/// line from the chord's midpoint through `mid`, 2 / (1 − t²) as far, weight
/// (1 − t²) / (1 + t²), where t is the sagitta over the half chord. `None` for points in line.
fn arc_curve(a: Point3, b: Point3, mid: Point3) -> Result<Option<(Curve, Extent1d)>, MakeError> {
    let m = a.midpoint(b);
    let half = a.distance(b) / 2.0;
    let Some(chord) = (b - a).normalized().map(Vec3::from) else {
        return Ok(None);
    };
    let bow = mid - m;
    let t = bow.length() / half;
    if half > 1e-9 && t < FLAT_ARC && bow.dot(chord).abs() <= 1e-9 * half.max(1.0) {
        let w = (1.0 - t * t) / (1.0 + t * t);
        let apex = m + bow * (2.0 / (1.0 - t * t));
        let knots =
            KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).map_err(CurveError::from)?;
        let curve = NurbsCurve::new(
            knots,
            vec![a.to_array(), apex.to_array(), b.to_array()],
            Some(vec![1.0, w, 1.0]),
        )
        .map_err(CurveError::from)?;
        return Ok(Some((Curve::Nurbs(Arc::new(curve)), unit()?)));
    }
    let Some(c) = circumcentre(a, mid, b) else {
        return Ok(None);
    };
    let Some(n) = (mid - a).cross(b - mid).normalized().map(Vec3::from) else {
        return Ok(None);
    };
    let Some(frame) = Frame::new(c, n, a - c) else {
        return Ok(None);
    };
    let (x, y) = (*frame.x(), *frame.y());
    let r = b - c;
    let end = fmath::atan2(r.dot(y), r.dot(x)).rem_euclid(core::f64::consts::TAU);
    if end.is_nan() || end <= 0.0 {
        return Ok(None);
    }
    let circle = Circle::new(frame, Length::from_mm(a.distance(c)), Sense::Forward)?;
    Ok(Some((Curve::Circle(circle), span(0.0, end)?)))
}

/// The side of `surface` that is outside: [`Sense::Forward`] when its natural normal at the
/// probe point faces the probe's outward way (the pin's `outward`), and without a probe.
fn outward(
    surface: &Surface,
    probe: Option<(Point3, Vec3)>,
    face: usize,
    cx: &Cx<'_>,
) -> Result<Sense, MakeError> {
    let Some((p, out)) = probe else {
        return Ok(Sense::Forward);
    };
    let mut budget = cx.budget();
    let uv = surface
        .invert(p, None, None, &mut budget, cx.stop)?
        .foot()
        .at;
    let n = surface
        .normal(uv, [Approach::Above; 2])
        .ok_or_else(|| refuse(SewFault::Probe { face }))?;
    Ok(if Vec3::from(n).dot(out) >= 0.0 {
        Sense::Forward
    } else {
        Sense::Reversed
    })
}

/// Face `fi`'s surface and the side of it that is outside; on a ruled face, each use's exact
/// pcurve (the pin's `Builder::surface`).
fn surface_of(
    built: &Builder,
    fi: usize,
    f: &SewFace,
    loops: &[Vec<(usize, Sense)>],
    cx: &Cx<'_>,
) -> Result<(Surface, Sense, Vec<SplinePcurve>), MakeError> {
    // A face described as planar must be planar: its points within the pin's 1e-6 mm of one
    // plane (`plane_of`), or the document's zone where that is finer. The default zone
    // (1e-5 mm) would let a face 3e-6 mm out of flat be made a plane with nothing recording
    // the deviation, so it is not used as the bound.
    let flat = cx.doc.resolution().zone().mm().min(FLAT);
    let degenerate = || refuse(SewFault::Surface { face: fi });
    match &f.surface {
        SewSurface::Plane => plane_of(f, flat)
            .map(|p| (Surface::Plane(p), Sense::Forward, Vec::new()))
            .ok_or_else(|| refuse(SewFault::NotPlanar { face: fi })),
        SewSurface::Revolved {
            a,
            b,
            axis_origin,
            axis,
        } => {
            let s = revolved(*a, *b, *axis_origin, *axis, fi)?.ok_or_else(degenerate)?;
            let front = outward(&s, f.probe, fi, cx)?;
            Ok((s, front, Vec::new()))
        }
        SewSurface::Extruded { a, b, mid, dir } => {
            let c = circumcentre(*a, *mid, *b).ok_or_else(degenerate)?;
            let n = (*mid - *a)
                .cross(*b - *mid)
                .normalized()
                .map(Vec3::from)
                .ok_or_else(degenerate)?;
            let z = dir.normalized().map(Vec3::from).ok_or_else(degenerate)?;
            // The pin's 1e-9: an arc's axis along the extrusion.
            if n.cross(z).length() > 1e-9 {
                return Err(unsupported(SewUnsupported::AskewExtrusion { face: fi }));
            }
            let frame = Frame::new(c, z, *a - c).ok_or_else(degenerate)?;
            let s = Surface::Cylinder(Cylinder::new(
                frame,
                Length::from_mm(a.distance(c)),
                Sense::Forward,
            )?);
            let front = outward(&s, f.probe, fi, cx)?;
            Ok((s, front, Vec::new()))
        }
        SewSurface::Ruled { a, b } => {
            let chains = |e: &SewEdge| {
                let (s, t) = e
                    .ends()
                    .ok_or_else(|| refuse(SewFault::RuledChains { face: fi }))?;
                chain(e, built.at(s), built.at(t))
            };
            let (SewEdge::Chain { degree: da, .. }, SewEdge::Chain { degree: db, .. }) = (a, b)
            else {
                return Err(refuse(SewFault::RuledChains { face: fi }));
            };
            if !a.valid() || !b.valid() {
                return Err(refuse(SewFault::RuledChains { face: fi }));
            }
            let (ka, pa) = chains(a)?;
            let (kb, pb) = chains(b)?;
            if da != db || pa.len() != pb.len() || ka != kb {
                return Err(refuse(SewFault::RuledChains { face: fi }));
            }
            let mut net = Vec::with_capacity(pa.len() * 2);
            for (p, q) in pa.iter().zip(&pb) {
                net.push(*p);
                net.push(*q);
            }
            let lin = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).map_err(CurveError::from)?;
            let net = Net::new(pa.len(), 2, net).map_err(|_| degenerate())?;
            let u = KnotVector::new(*da, ka.clone()).map_err(CurveError::from)?;
            let s = NurbsSurface::new(u, lin, net, None).map_err(|_| degenerate())?;
            let s = Surface::Nurbs(Arc::new(s));
            let near = built.grid.near;
            let mut pcurves = Vec::new();
            for &(edge, sense) in loops.iter().flatten() {
                let e = built.edges.get(edge).ok_or_else(degenerate)?;
                let pcurve = ruled_pcurve(e, &ka, [&pa, &pb], near)
                    .ok_or_else(|| unsupported(SewUnsupported::EdgeAcrossRuled { face: fi }))?;
                pcurves.push(SplinePcurve {
                    edge,
                    sense,
                    pcurve,
                    interval: e.interval,
                });
            }
            let front = outward(&s, f.probe, fi, cx)?;
            Ok((s, front, pcurves))
        }
    }
}

/// A use of an edge in a description: face, loop, edge in the loop.
type EdgeUse = (usize, usize, usize);
/// A loop corner: face, loop, and the edge of the loop that starts there.
type Corner = (usize, usize, usize);

/// Below this angle (radians) two faces leave an edge the same way (the pin's `SAME_WAY`):
/// tangent faces, ordered by their curvature.
const SAME_WAY: f64 = 1e-6;

/// Each contact edge's wedges of material: the two uses bounding each (four faces round one
/// straight edge).
type Wedges = Vec<[EdgeUse; 2]>;
/// Each corner's fan past the first.
type Fans = BTreeMap<Corner, usize>;
/// A straight edge's use and its ends.
type LineUse = (EdgeUse, Point3, Point3);

/// Where more than two faces meet along a straight edge, its two wedges of material (the
/// uses bounding each), once [`edge_sheets`] has shown they alternate with empty ones, and the
/// vertex fans that follow (the pin's `touching_sheets`, whose sheet numbers name an edge per
/// wedge; here the four uses share one radial edge). Only edges on planes, extruded arc walls
/// and ruled walls are looked at.
fn touching_sheets(faces: &[SewFace], grid: Grid) -> Result<(Wedges, Fans), MakeError> {
    let mut uses: BTreeMap<(Key, Key), Vec<LineUse>> = BTreeMap::new();
    for (fi, face) in faces.iter().enumerate() {
        if !matches!(
            face.surface,
            SewSurface::Plane | SewSurface::Extruded { .. } | SewSurface::Ruled { .. }
        ) {
            continue;
        }
        for (li, lp) in face.loops.iter().enumerate() {
            for (ei, e) in lp.iter().enumerate() {
                if let SewEdge::Line { a, b } = e {
                    let (ka, kb) = (grid.key(*a), grid.key(*b));
                    let k = if ka < kb { (ka, kb) } else { (kb, ka) };
                    uses.entry(k).or_default().push(((fi, li, ei), *a, *b));
                }
            }
        }
    }
    let mut wedges = Vec::new();
    for group in uses.values().filter(|g| g.len() > 2) {
        wedges.extend(edge_sheets(faces, group, grid)?);
    }
    let fans = corner_fans(faces, grid)?;
    Ok((wedges, fans))
}

/// One face round a contact edge: its use, its start's cell, its turn, whether its material
/// is on its counter-clockwise side, and the angle of its way in from the first face's.
type Ray = (EdgeUse, Key, f64, bool, f64);

/// The sheets of an edge four faces meet along, as the pairs of faces bounding each (the
/// pin's `edge_sheets`): faces ordered round the edge by the way they leave it, tangent ones
/// by how fast they turn; material and empty wedges alternate between them.
fn edge_sheets(
    faces: &[SewFace],
    group: &[LineUse],
    grid: Grid,
) -> Result<[[EdgeUse; 2]; 2], MakeError> {
    let contact = || unsupported(SewUnsupported::EdgeContact);
    let (Some((_, a0, b0)), 4) = (group.first(), group.len()) else {
        return Err(contact());
    };
    let t = if grid.key(*a0) < grid.key(*b0) {
        *b0 - *a0
    } else {
        *a0 - *b0
    };
    let t = Vec3::from(t.normalized().ok_or_else(contact)?);
    let tau = core::f64::consts::TAU;
    let mut rays: Vec<Ray> = Vec::with_capacity(4);
    let mut reference = None;
    for (u, a, b) in group {
        let face = faces.get(u.0).ok_or_else(contact)?;
        let (into, turn, ccw) = leaving(face, *u, *a, *b, t).ok_or_else(contact)?;
        let r: Vec3 = *reference.get_or_insert(into);
        let angle = fmath::atan2(r.cross(into).dot(t), r.dot(into)).rem_euclid(tau);
        let angle = if angle > tau - SAME_WAY { 0.0 } else { angle };
        rays.push((*u, grid.key(*a), turn, ccw, angle));
    }
    rays.sort_by(|p, q| p.4.total_cmp(&q.4));
    // Faces leaving the same way, by their turn (a total order on each).
    for i in 1..rays.len() {
        let mut j = i;
        while let (Some(p), Some(q)) = (rays.get(j.wrapping_sub(1)), rays.get(j)) {
            if q.4 - p.4 > SAME_WAY || p.2 <= q.2 {
                break;
            }
            rays.swap(j - 1, j);
            j -= 1;
        }
    }
    let n = rays.len();
    let wedges: Vec<(&Ray, &Ray)> = (0..n)
        .filter_map(|i| Some((rays.get(i)?, rays.get((i + 1) % n)?)))
        .collect();
    // Each wedge's faces must use the edge in opposite directions, and be told apart (faces
    // leaving the same way and turning alike lie on each other).
    let same_way = |p: f64, q: f64| {
        let gap = (q - p).rem_euclid(tau);
        gap <= SAME_WAY || gap >= tau - SAME_WAY
    };
    let alike = |p: f64, q: f64| (p - q).abs() <= 1e-9 * p.abs().max(q.abs()).max(1e-9);
    if wedges
        .iter()
        .any(|(p, q)| p.3 == q.3 || p.1 == q.1 || (same_way(p.4, q.4) && alike(p.2, q.2)))
    {
        return Err(refuse(SewFault::AmbiguousContact));
    }
    let mut it = wedges.iter().filter(|(p, _)| p.3).map(|(p, q)| [p.0, q.0]);
    match (it.next(), it.next()) {
        (Some(x), Some(y)) => Ok([x, y]),
        _ => Err(refuse(SewFault::AmbiguousContact)),
    }
}

/// How a face leaves the straight edge `a`→`b` it bounds (its use `u`), seen along `t` (the
/// pin's `leaving`): the way into the face square to the edge, its turn (curvature, positive
/// counter-clockwise about `t`; 0 for a plane or a ruled wall), and whether its material is on
/// its counter-clockwise side. None for other faces, and for an extruded wall the edge is not
/// a ruling of.
fn leaving(face: &SewFace, u: EdgeUse, a: Point3, b: Point3, t: Vec3) -> Option<(Vec3, f64, bool)> {
    let along = Vec3::from((b - a).normalized()?);
    let (outward, centre) = match &face.surface {
        SewSurface::Plane => (plane_normal(face)?, None),
        SewSurface::Extruded {
            a: sa,
            b: sb,
            mid,
            dir,
        } => {
            let k = Vec3::from(dir.normalized()?);
            // The pin's 1e-9: the edge along the extrusion.
            if along.dot(k).abs() < 1.0 - 1e-9 {
                return None;
            }
            let centre = circumcentre(*sa, *mid, *sb)?;
            let radial = |p: Point3| {
                let r = p - centre;
                r - k * r.dot(k)
            };
            let r = radial(a);
            let (p, out) = face.probe?;
            let side = if radial(p).dot(out) < 0.0 { -1.0 } else { 1.0 };
            (
                Vec3::from(r.normalized()?) * side,
                Some((centre, 1.0 / r.length())),
            )
        }
        // A ruled wall standing on the edge: its normal there is square to the edge and to
        // the way the next edge leaves the edge's end into the wall.
        SewSurface::Ruled { .. } => {
            let lp = face.loops.get(u.1)?;
            let v = start_dir(lp.get((u.2 + 1) % lp.len())?)?;
            (
                Vec3::from(along.cross(v - along * v.dot(along)).normalized()?),
                None,
            )
        }
        SewSurface::Revolved { .. } => return None,
    };
    // A face's loops run counter-clockwise about its outward normal: it lies on their left.
    let into = Vec3::from(outward.cross(along).normalized()?);
    let left = t.cross(into);
    let turn = match centre {
        None => 0.0,
        Some((c, curvature)) if (c - a).dot(left) > 0.0 => curvature,
        Some((_, curvature)) => -curvature,
    };
    turn.is_finite()
        .then_some((into, turn, left.dot(outward) < 0.0))
}

/// The way an edge leaves its start (the pin's `EdgeSpec::start_dir`); `None` when that
/// cannot be told.
fn start_dir(e: &SewEdge) -> Option<Vec3> {
    let d = match e {
        SewEdge::Line { a, b } => *b - *a,
        // The circle through a, mid and b, inverted about a, is the line through the images of
        // mid and b, which runs along the circle's tangent at a.
        SewEdge::Arc { a, b, mid } => {
            let (m, e) = (*mid - *a, *b - *a);
            m * (1.0 / m.length_squared()) - e * (1.0 / e.length_squared())
        }
        SewEdge::Chain { ctrl, .. } => {
            let first = *ctrl.first()?;
            // The pin's 1e-12 mm: a control point on the first.
            ctrl.iter()
                .skip(1)
                .map(|p| *p - first)
                .find(|d| d.length() > 1e-12)?
        }
    };
    d.normalized().map(Vec3::from)
}

/// The unit normal a planar face's outer loop runs counter-clockwise about (the pin's
/// `plane_normal`), through arcs' midpoints and chains' control points.
fn plane_normal(face: &SewFace) -> Option<Vec3> {
    let n = face
        .loops
        .first()?
        .iter()
        .fold(Vec3::new(0.0, 0.0, 0.0), |n, e| {
            let p = edge_points(e);
            p.iter()
                .zip(p.iter().skip(1))
                .fold(n, |n, (a, b)| n + a.to_vec().cross(b.to_vec()))
        });
    n.normalized().map(Vec3::from)
}

/// Where the faces meeting at a point form several fans joined by no edge (two caps touching
/// at a corner), the fan each corner there is in, from 1 for every fan past the first (the
/// pin's `corner_fans`). Each fan gets its own vertex. A contact line is one edge, so the
/// faces round its end are one fan (the pin names an edge per sheet and splits them).
fn corner_fans(faces: &[SewFace], grid: Grid) -> Result<BTreeMap<Corner, usize>, MakeError> {
    type EdgeName = (Key, Key, Option<Key>);
    // The edge's name and its start's cell.
    let id = |fi: usize, li: usize, ei: usize, e: &SewEdge| -> Result<(EdgeName, Key), MakeError> {
        let (a, b) = e.ends().ok_or_else(|| {
            refuse(SewFault::DegenerateEdge {
                face: fi,
                lp: li,
                edge: ei,
            })
        })?;
        let (ka, kb) = (grid.key(a), grid.key(b));
        let name = if ka <= kb {
            (ka, kb, e.mid_key(grid))
        } else {
            (kb, ka, e.mid_key(grid))
        };
        Ok((name, ka))
    };
    let mut at: BTreeMap<Key, Vec<(Corner, [EdgeName; 2])>> = BTreeMap::new();
    for (fi, f) in faces.iter().enumerate() {
        for (li, l) in f.loops.iter().enumerate() {
            let n = l.len();
            for (ei, e) in l.iter().enumerate() {
                let pi = (ei + n - 1) % n.max(1);
                let Some(prev) = l.get(pi) else { continue };
                let (p, _) = id(fi, li, pi, prev)?;
                let (this, start) = id(fi, li, ei, e)?;
                at.entry(start).or_default().push(((fi, li, ei), [p, this]));
            }
        }
    }
    let mut out = BTreeMap::new();
    for corners in at.values().filter(|c| c.len() > 2) {
        let mut parent: Vec<usize> = (0..corners.len()).collect();
        let mut by_edge: BTreeMap<&EdgeName, usize> = BTreeMap::new();
        for (k, (_, edges)) in corners.iter().enumerate() {
            for e in edges {
                match by_edge.get(e) {
                    Some(&other) => join(&mut parent, k, other),
                    None => {
                        by_edge.insert(e, k);
                    }
                }
            }
        }
        let mut fan_of_root: BTreeMap<usize, usize> = BTreeMap::new();
        for (k, (corner, _)) in corners.iter().enumerate() {
            let r = union_find::root(&mut parent, k);
            let next = fan_of_root.len();
            let fan = *fan_of_root.entry(r).or_insert(next);
            if fan > 0 {
                out.insert(*corner, fan);
            }
        }
    }
    Ok(out)
}

/// Each vertex whose incident edges' faces form several fans gets a copy for each fan past
/// the first (the pin's `split_vertex_fans`), so every vertex of the boundary is a manifold
/// one.
fn split_vertex_fans(points: &mut Vec<Point3>, edges: &mut [SplineEdge], users: &[Vec<usize>]) {
    let mut at: Vec<(Point3, Vec<usize>)> = points.iter().map(|p| (*p, Vec::new())).collect();
    for (e, edge) in edges.iter().enumerate() {
        for v in edge.ends {
            if let Some((_, list)) = at.get_mut(v)
                && list.last() != Some(&e)
            {
                list.push(e);
            }
        }
    }
    for (v, (p, incident)) in at.iter().enumerate() {
        let mut index: BTreeMap<usize, usize> = BTreeMap::new();
        let mut local: Vec<usize> = Vec::new();
        let mut edge_face = Vec::with_capacity(incident.len());
        for &e in incident {
            let fs: Vec<usize> = users.get(e).map_or_else(Vec::new, |u| {
                u.iter()
                    .map(|f| {
                        *index.entry(*f).or_insert_with(|| {
                            local.push(local.len());
                            local.len() - 1
                        })
                    })
                    .collect()
            });
            for w in fs.windows(2) {
                if let [a, b] = w {
                    join(&mut local, *a, *b);
                }
            }
            edge_face.push((e, fs.first().copied()));
        }
        let mut fan_of_root: BTreeMap<usize, usize> = BTreeMap::new();
        for (e, f) in edge_face {
            let Some(f) = f else { continue };
            let r = union_find::root(&mut local, f);
            let fan = if let Some(fan) = fan_of_root.get(&r) {
                *fan
            } else {
                // The first fan keeps the vertex; each other gets a copy.
                let fan = if fan_of_root.is_empty() {
                    v
                } else {
                    points.push(*p);
                    points.len() - 1
                };
                fan_of_root.insert(r, fan);
                fan
            };
            if let Some(edge) = edges.get_mut(e) {
                for end in &mut edge.ends {
                    if *end == v {
                        *end = fan;
                    }
                }
            }
        }
    }
}

/// Each face's loops that meet at a vertex made one loop through it twice (the pin's
/// `join_touching_loops`): the first loop up to the vertex, the other from the vertex round to
/// it again, then the rest of the first. Each loop keeps its direction, and the outer loop
/// stays first.
fn join_touching_loops(loops_of: &mut [Loops], edges: &[SplineEdge]) {
    let start = |&(e, sense): &(usize, Sense)| -> usize {
        edges.get(e).map_or(usize::MAX, |edge| match sense {
            Sense::Forward => edge.ends[0],
            Sense::Reversed => edge.ends[1],
        })
    };
    for loops in loops_of {
        // Loops that share no vertex need no join: one pass says so.
        let mut first: BTreeMap<usize, usize> = BTreeMap::new();
        let shared = loops
            .iter()
            .enumerate()
            .any(|(li, l)| l.iter().any(|u| *first.entry(start(u)).or_insert(li) != li));
        if !shared {
            continue;
        }
        'join: while loops.len() > 1 {
            for a in 0..loops.len() {
                for b in a + 1..loops.len() {
                    let (Some(la), Some(lb)) = (loops.get(a), loops.get(b)) else {
                        continue;
                    };
                    let at = la.iter().enumerate().find_map(|(ia, ua)| {
                        let v = start(ua);
                        lb.iter().position(|ub| start(ub) == v).map(|ib| (ia, ib))
                    });
                    let Some((ia, ib)) = at else { continue };
                    let mut lb = loops.remove(b);
                    if let Some(la) = loops.get_mut(a) {
                        let rest = la.split_off(ia);
                        let head: Vec<(usize, Sense)> = lb.drain(..ib).collect();
                        la.extend(lb);
                        la.extend(head);
                        la.extend(rest);
                    }
                    continue 'join;
                }
            }
            break;
        }
    }
}

/// Joins the sets of `a` and `b`.
fn join(parent: &mut [usize], a: usize, b: usize) {
    let (ra, rb) = (union_find::root(parent, a), union_find::root(parent, b));
    if let Some(slot) = parent.get_mut(ra) {
        *slot = rb;
    }
}

/// The connected groups of faces (joined through shared edges), as each face's group (the
/// pin's `components`).
fn components(faces: usize, users: &[Vec<usize>]) -> Vec<usize> {
    let mut parent: Vec<usize> = (0..faces).collect();
    for u in users {
        for w in u.windows(2) {
            if let [a, b] = w {
                join(&mut parent, *a, *b);
            }
        }
    }
    (0..faces)
        .map(|f| union_find::root(&mut parent, f))
        .collect()
}

/// The solid the faces close into (the [module](self) says how).
///
/// # Errors
///
/// [`MakeError::Sew`] naming the [`SewFault`] for descriptions that do not make a closed
/// solid of pieces apart from each other; [`MakeError::SewUnsupported`] for surfaces this
/// build does not make; [`MakeError::SplineBody`] for faces `finish` refuses;
/// [`MakeError::Stopped`] when `cx` is stopped.
pub fn sew(faces: &[SewFace], near: Length, cx: &Cx<'_>) -> Result<Made<SewnFaces>, MakeError> {
    sew_impl(faces, near, false, cx)
}

/// [`sew`], where pieces of material may touch along straight edges (the pin's
/// `sew_touching`): where four faces of planes, extruded arc walls or ruled walls meet along
/// an edge with material and empty wedges alternating round it, the four share one radial
/// edge (fins counter-clockwise, one vertex at each end; the solid passes `scx_check` under
/// `Contacts::Radial`, not the manifold-only default), the faces meeting at a point form a
/// vertex per fan, and a face's loops meeting at a vertex become one loop through it twice.
/// A hole touching its outline at a corner, a ring of blocks whose ends touch along a line,
/// or a sheet folded onto itself, closes into one solid.
///
/// # Errors
///
/// As [`sew`]; also [`SewFault::AmbiguousContact`] for faces at an edge that cannot be told
/// apart, [`SewFault::EdgeContactOnly`] for pieces meeting only along edges, and
/// [`SewUnsupported::EdgeContact`] for other edges more than two faces meet along.
pub fn sew_touching(
    faces: &[SewFace],
    near: Length,
    cx: &Cx<'_>,
) -> Result<Made<SewnFaces>, MakeError> {
    sew_impl(faces, near, true, cx)
}

fn sew_impl(
    faces: &[SewFace],
    near: Length,
    touching: bool,
    cx: &Cx<'_>,
) -> Result<Made<SewnFaces>, MakeError> {
    cx.stop.check()?;
    if !(near.mm() > 0.0 && near.mm().is_finite()) {
        return Err(refuse(SewFault::Coincidence { near: near.mm() }));
    }
    let grid = Grid { near: near.mm() };
    if !FACES.contains(&faces.len()) {
        return Err(refuse(SewFault::FaceCount { count: faces.len() }));
    }
    let mut edge_uses = 0usize;
    for f in faces {
        for l in &f.loops {
            edge_uses = edge_uses.saturating_add(l.len().max(1));
            if edge_uses > MAX_EDGE_USES {
                return Err(refuse(SewFault::EdgeBudget));
            }
        }
    }
    let welded = welded(faces, grid);
    let faces = welded.as_deref().unwrap_or(faces);
    for (face, f) in faces.iter().enumerate() {
        for (lp, l) in f.loops.iter().enumerate() {
            if l.is_empty() {
                return Err(refuse(SewFault::EmptyLoop { face, lp }));
            }
            for (edge, e) in l.iter().enumerate() {
                // Ends that weld to one vertex make an edge of no length.
                match e.ends() {
                    Some((a, b)) if e.valid() && grid.key(a) != grid.key(b) => {}
                    _ => return Err(refuse(SewFault::DegenerateEdge { face, lp, edge })),
                }
            }
        }
    }
    cx.stop.check()?;
    // Fans at a point are told apart only where contact is expected, as edge sheets are; the
    // plain sew refuses bodies touching at a vertex.
    let (wedges, fans) = if touching {
        touching_sheets(faces, grid)?
    } else {
        (Vec::new(), BTreeMap::new())
    };
    let fan = |c: Corner| fans.get(&c).copied().unwrap_or(0);
    let mut built = Builder {
        grid,
        points: Vec::new(),
        verts: BTreeMap::new(),
        edges: Vec::new(),
        by_key: BTreeMap::new(),
    };
    let mut loops_of: Vec<Loops> = Vec::with_capacity(faces.len());
    for (fi, f) in faces.iter().enumerate() {
        let mut loops = Vec::with_capacity(f.loops.len());
        for (li, l) in f.loops.iter().enumerate() {
            let n = l.len().max(1);
            let mut uses = Vec::with_capacity(l.len());
            for (ei, e) in l.iter().enumerate() {
                let ends = (fan((fi, li, ei)), fan((fi, li, (ei + 1) % n)));
                let degenerate = || {
                    refuse(SewFault::DegenerateEdge {
                        face: fi,
                        lp: li,
                        edge: ei,
                    })
                };
                let at = e.ends().ok_or_else(degenerate)?;
                uses.push(built.edge(e, at, fi, ends)?);
            }
            loops.push(uses);
        }
        loops_of.push(loops);
    }
    // The surfaces first, as the pin makes them before it judges the topology.
    let mut surfaces = Vec::with_capacity(faces.len());
    for (fi, (f, loops)) in faces.iter().zip(&loops_of).enumerate() {
        let made = surface_of(&built, fi, f, loops, cx)?;
        surfaces.push(made);
    }
    // Each edge bounds two faces, and separate pieces share no vertex.
    let mut users: Vec<Vec<usize>> = vec![Vec::new(); built.edges.len()];
    for (fi, loops) in loops_of.iter().enumerate() {
        for &(e, _) in loops.iter().flatten() {
            if let Some(u) = users.get_mut(e) {
                u.push(fi);
            }
        }
    }
    // The contact edges (one radial edge of four uses each), and the faces each edge joins
    // into one piece: a contact edge joins only each wedge's two faces, so pieces meeting only
    // along it stay apart.
    let edge_of = |(fi, li, ei): EdgeUse| {
        loops_of
            .get(fi)
            .and_then(|l| l.get(li))
            .and_then(|l| l.get(ei))
            .map(|&(e, _)| e)
    };
    let radial: BTreeSet<usize> = wedges
        .iter()
        .flatten()
        .filter_map(|&u| edge_of(u))
        .collect();
    let mut links: Vec<Vec<usize>> = users
        .iter()
        .enumerate()
        .filter(|(e, _)| !radial.contains(e))
        .map(|(_, u)| u.clone())
        .collect();
    links.extend(wedges.iter().map(|w| w.map(|u| u.0).to_vec()));
    let group = components(faces.len(), &links);
    if !wedges.is_empty() {
        if group.iter().any(|g| Some(g) != group.first()) {
            return Err(refuse(SewFault::EdgeContactOnly));
        }
        split_vertex_fans(&mut built.points, &mut built.edges, &users);
    }
    join_touching_loops(&mut loops_of, &built.edges);
    let fins = |e: usize| if radial.contains(&e) { 4 } else { 2 };
    if users.iter().enumerate().any(|(e, u)| u.len() > fins(e)) {
        return Err(refuse(SewFault::Nonmanifold));
    }
    if users.iter().enumerate().any(|(e, u)| u.len() != fins(e)) {
        return Err(refuse(SewFault::Open));
    }
    let mut vertex_group: Vec<Option<usize>> = vec![None; built.points.len()];
    for (e, edge) in built.edges.iter().enumerate() {
        let Some(&g) = users
            .get(e)
            .and_then(|u| u.first())
            .and_then(|f| group.get(*f))
        else {
            continue;
        };
        for v in edge.ends {
            if let Some(slot) = vertex_group.get_mut(v) {
                if slot.is_some_and(|other| other != g) {
                    return Err(refuse(SewFault::VertexContact));
                }
                *slot = Some(g);
            }
        }
    }
    cx.stop.check()?;
    let mut out = Vec::with_capacity(faces.len());
    for ((surface, front, mut pcurves), mut loops) in surfaces.into_iter().zip(loops_of) {
        // The descriptions run counter-clockwise about the outward normal; a layout runs them
        // about the surface's natural normal, so a face whose outside is behind it has each loop
        // run back.
        if front == Sense::Reversed {
            for l in &mut loops {
                l.reverse();
                for (_, sense) in l.iter_mut() {
                    *sense = sense.reversed();
                }
            }
            for p in &mut pcurves {
                p.sense = p.sense.reversed();
            }
        }
        out.push(SplineFace {
            surface,
            front,
            loops,
            pcurves,
        });
    }
    let made = spline_body(
        &SplineBody {
            points: built.points,
            edges: built.edges,
            collapsed: Vec::new(),
            faces: out,
            kind: BodyKind::Solid,
        },
        cx,
    )?;
    Ok(Made {
        body: made.body,
        faces: SewnFaces {
            faces: made.faces.faces,
        },
    })
}
