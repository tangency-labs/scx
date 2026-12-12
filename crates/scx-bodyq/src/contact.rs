// Written for solidcorex. Apache-2.0. Ported in idea from solidcore's `query/contact.rs`
// (its tests are `tests/contact.rs`); the method is redone on scx's certified boxes.
//! How near two bodies come and whether their interiors overlap (research 74 §2.3, as
//! built in §48): one best-first search over pairs of parts of the two boundaries.
//!
//! **The search.** A part is a node of a body's face box tree
//! ([`Brep::face_tree`]), a cell of one face (a box of its uv region) or a piece of one
//! edge (a span of its curve). The pairs wait on a heap ordered by (lower bound, face ids,
//! the order they were made), so the same bodies and aim give the same pairs, answer and
//! work. The pair on top is split: its larger part, a tree node into its two children (a
//! leaf into its faces' whole uv boxes), a cell into its four quarters, a piece into its
//! two halves. A cell its face's boundary proves outside the face
//! ([`Face::side_of_cell`]) holds no point of the face and is dropped.
//!
//! **Set aside.** The least distance between two boundaries is at points that are each on
//! an edge or where the surface's partials are both square to the line joining them. A
//! pair whose cell straddles its face's boundary, and whose partials keep the distance's
//! derivative of one sign over the pair, holds no such point inside the face, so it is set
//! aside; the first time a body has one set aside, its edges join the search as pieces
//! against the other body's tree (and against the other's edges once it has them too).
//! This is what closes a gap whose least is on an edge, such as a peg in a hole.
//!
//! **Lower bounds** are proved and rounded down: the distance between the parts' certified
//! boxes ([`Surface::box_over`] of a cell, a curve's enclosure over a piece, the tree's
//! box of a node); the gap between the parts' certified ranges along the line joining
//! their boxes' centres ([`Surface::range_along`] for a cell, a mean-value form for a
//! piece), which closes in second order as the parts shrink; for a cell of a sphere or
//! cylinder, the other part's least reach along the normal less the radius; and for two
//! round parts (a cylinder or sphere cell, a circle piece) the gap between their axes or
//! centres less their radii. The bracket's lower end is the least lower bound still on
//! the heap.
//!
//! **Upper bounds** are witnessed: from a cell's centre inside its face (or a piece's
//! middle), the point is projected onto the other part and back, three times each way. A
//! foot outside its face is replaced by the nearest point of the face's edges and
//! vertices, so every point kept is a point of the boundary; the distance between the two
//! is rounded up. Alternating projections crawl where the boundaries are tangent, so when
//! a move is nearly as long as the one before it, or the moves shrink by a growing ratio
//! (slower than linear), a line search along it (doubling, then a golden section) takes
//! the step instead.
//!
//! **Interiors.** With the boundaries apart, a point of each solid shell of either body
//! classified in the other decides (inside the other's material is an overlap; no shell
//! inside means disjoint: a connected shell that does not meet the other boundary lies
//! wholly inside or wholly outside its material). With them touching, a vertex or a probe
//! beside the witness inside both materials proves an overlap, as does the middle of a thin
//! lens where they cross at a shallow angle: half way between the deepest point of one
//! witness face under the other and its foot there (PF3010, a rod sunk into a plate; the
//! pin leaves these undecided). A plane that the two
//! boundaries' certified ranges keep apart to within coincidence proves them disjoint, as
//! does a cylinder of a cylindrical face of either body that keeps one body inside it and
//! the other outside to within coincidence (a peg flush in its bore, the pin's #23563;
//! `contact/cylinder.rs`). Last, where every face near the overlap is a plane with straight
//! edges, an exact polygon proof decides either way (the pin's #22050; `contact/planar.rs`);
//! else the interiors are [`Interiors::Undecided`].
//!
//! **Budgets, not caps** (74 R6). One unit per pair split, per cell or piece made, per
//! edge brought in, per projection and per range read; when the budget runs out the answer
//! is [`ContactError::Short`] with the bracket and witness reached.

use core::cmp::Ordering;
use std::collections::BinaryHeap;

use scx_brep::{Brep, Edge, EdgeShape, Entity, Face, FaceId, FaceNode, Region, UvSide};
use scx_curve::Curve;
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::NurbsSurface;
use scx_surface::{Aim, Bracket, Short, Surface};

use crate::classify::{PointClass, classify_point};
use crate::error::{BodyqDefect, BodyqError, BodyqRefusal};
use crate::geom::{coincidence, edge_foot, face_foot};
use crate::reads::outward_normal;

mod cylinder;
mod planar;
mod probe;
mod profile;

pub use probe::{CurveGap, CurveWitness, curve_contact};

/// Projections each way from a cell centre in a witness search.
const PROJECTIONS: usize = 3;

/// A start that moves more than this fraction of its last move is converging slowly: a
/// line search follows (see [`witness`]).
const SLOW: f64 = 0.9;

/// The doublings, and the golden section steps, of a witness's line search.
const LINE_STEPS: usize = 40;

/// The golden section's ratio, `(sqrt 5 - 1) / 2`.
const GOLD: f64 = 0.618_033_988_749_894_9;

/// The relative rounding allowed for on a coordinate or a distance: a few ulps.
const ROUND: f64 = 8.0 * f64::EPSILON;

/// Newton's steps toward the deepest point of a witness face under the other face
/// ([`deepest`]); each converges quadratically, and the start is on the lens's rim.
const DEEP_STEPS: usize = 6;

/// The probe steps beside a touching witness, as fractions of the smaller body's size.
const PROBES: [f64; 3] = [1e-3, 1e-2, 1e-1];

/// A point of a body's boundary and the face, edge or vertex it is on.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Foot {
    /// The face, edge or vertex.
    pub entity: Entity,
    /// The point.
    pub point: Point3,
}

/// Two boundary points, one of each body, no farther apart than the bracket's upper end.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Witness {
    /// On the first body.
    pub a: Foot,
    /// On the second body.
    pub b: Foot,
}

/// How near two boundaries come: the gap's bracket and the points that witness its upper
/// end (`None` while the upper end is infinite).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct BoundaryGap {
    /// The least distance between a point of each boundary (of the faces asked about, in
    /// [`faces_contact`]), of the stored geometry.
    pub gap: Bracket,
    /// Two points as far apart as `gap.upper()` or less.
    pub witness: Option<Witness>,
}

/// Whether the two bodies' interiors overlap.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Interiors {
    /// A point is proved inside both bodies' material.
    Overlap,
    /// No point is inside both, except within coincidence of both boundaries: the
    /// bodies touch at most.
    Disjoint,
    /// Neither is proved.
    Undecided,
}

/// How two bodies meet: their boundaries' gap and whether their interiors overlap.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Contact {
    /// How near the boundaries come.
    pub closest: BoundaryGap,
    /// Whether the interiors overlap.
    pub interiors: Interiors,
}

impl Contact {
    /// Whether the bodies, as point sets, come within `tol` of each other: `Some(true)`
    /// when the boundaries' gap is at most `tol` or the interiors overlap, `Some(false)`
    /// when the gap is above `tol` and the interiors are disjoint, `None` when the bracket
    /// straddles `tol` or the interiors are undecided.
    #[must_use]
    pub fn meets(&self, tol: f64) -> Option<bool> {
        let gap = self.closest.gap;
        if gap.upper() <= tol || self.interiors == Interiors::Overlap {
            Some(true)
        } else if gap.lower() > tol && self.interiors == Interiors::Disjoint {
            Some(false)
        } else {
            None
        }
    }
}

/// Why a contact query gave no answer that meets its aim; `R` is what the query reaches
/// ([`BoundaryGap`] between two bodies, [`CurveGap`] from a curve).
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum ContactError<R = BoundaryGap> {
    /// The search ended first (the budget ran out, the caller stopped it, or the parts
    /// that hold the bracket open cannot be cut finer): what it reached.
    Short {
        /// The bracket and witness reached.
        reached: R,
        /// Why it ended.
        why: Short,
    },
    /// The query itself failed: a refused request or a body it cannot read.
    Query(BodyqError),
}

impl<R> From<BodyqError> for ContactError<R> {
    fn from(e: BodyqError) -> Self {
        Self::Query(e)
    }
}

impl<R> ContactError<R> {
    /// The same error with what was reached mapped by `f`.
    fn map<S>(self, f: impl FnOnce(R) -> S) -> ContactError<S> {
        match self {
            Self::Short { reached, why } => ContactError::Short {
                reached: f(reached),
                why,
            },
            Self::Query(e) => ContactError::Query(e),
        }
    }
}

/// What a contact query reaches: a bracket on the gap.
pub trait Reached {
    /// The gap's bracket.
    fn gap(&self) -> Bracket;
}

impl Reached for BoundaryGap {
    fn gap(&self) -> Bracket {
        self.gap
    }
}

impl<R: Reached> core::fmt::Display for ContactError<R> {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::Short { reached, why } => write!(
                f,
                "contact search ended at [{}, {}] mm: {why}",
                reached.gap().lower(),
                reached.gap().upper()
            ),
            Self::Query(e) => write!(f, "{e}"),
        }
    }
}

impl<R: Reached + core::fmt::Debug> core::error::Error for ContactError<R> {}

/// How bodies `a` and `b` meet: the gap between their boundaries, bracketed until `aim`
/// holds, with two points that witness its upper end, and whether their interiors
/// overlap (see the module note for the method).
///
/// # Errors
///
/// [`ContactError::Short`] with the bracket reached when the budget runs out, `stop` is
/// set, or the bracket cannot be cut finer before `aim` holds (an interiors test cut short
/// gives the bracket it had met); [`ContactError::Query`] with
/// [`BodyqRefusal::Tolerance`] for an aim that is not finite and positive where it must
/// be, [`BodyqRefusal::EmptyBody`] for a body with no face, and the classification's and
/// projections' own errors.
pub fn contact(
    a: &Brep,
    b: &Brep,
    aim: Aim,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Contact, ContactError> {
    check_aim(aim)?;
    let tops_a = tops(a, None)?;
    let tops_b = tops(b, None)?;
    let (rims_a, rims_b) = (rims(a, None), rims(b, None));
    let closest = search(
        Some(a),
        b,
        &tops_a,
        &tops_b,
        &rims_a,
        &rims_b,
        aim,
        budget,
        stop,
    )
    .map(Found::boundary)
    .map_err(|e| e.map(Found::boundary))?;
    match interiors(a, b, &closest, budget, stop) {
        Ok(interiors) => Ok(Contact { closest, interiors }),
        Err(e) => Err(cut(e, closest)),
    }
}

/// How near the faces `faces_a` of `a` come to the faces `faces_b` of `b`, their edges and
/// vertices among them: [`contact`]'s gap and witness over those faces alone (the port of
/// `closest_faces`, research 74 §45). Every pair of the listed faces starts the search, so
/// the start is the product of the lists.
///
/// # Errors
///
/// As [`contact`]; [`BodyqRefusal::NoEntity`] for a face the body does not have and
/// [`BodyqRefusal::EmptyBody`] for an empty list.
pub fn faces_contact(
    a: &Brep,
    faces_a: &[FaceId],
    b: &Brep,
    faces_b: &[FaceId],
    aim: Aim,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<BoundaryGap, ContactError> {
    check_aim(aim)?;
    let tops_a = tops(a, Some(faces_a))?;
    let tops_b = tops(b, Some(faces_b))?;
    let (rims_a, rims_b) = (rims(a, Some(faces_a)), rims(b, Some(faces_b)));
    search(
        Some(a),
        b,
        &tops_a,
        &tops_b,
        &rims_a,
        &rims_b,
        aim,
        budget,
        stop,
    )
    .map(Found::boundary)
    .map_err(|e| e.map(Found::boundary))
}

/// The pairs of faces of `a` and `b` whose certified boxes come within `within` of each
/// other, by [`lower`]: the candidates of a query that wants every pair of faces that may
/// touch (`flush_contact`), not the nearest one. The face trees are walked together with
/// nodes split, larger first, down to whole-face cells; no cell is cut. The pairs are in
/// order of face ids. Work is a unit per pair of parts bounded and per face cell made.
pub(crate) fn faces_within(
    a: &Brep,
    b: &Brep,
    within: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<(FaceId, FaceId)>, BodyqError> {
    let (tops_a, tops_b) = (tops(a, None)?, tops(b, None)?);
    let mut todo: Vec<(Part<'_>, Part<'_>)> = Vec::new();
    for pa in &tops_a {
        for pb in &tops_b {
            todo.push((*pa, *pb));
        }
    }
    let mut out = Vec::new();
    while let Some((pa, pb)) = todo.pop() {
        stop.check()?;
        budget.charge(1)?;
        if lower(&pa, &pb) > within {
            continue;
        }
        let split_a = match (&pa, &pb) {
            (Part::Node(_), Part::Node(_)) => scale_of(&pa) >= scale_of(&pb),
            (Part::Node(_), _) => true,
            (_, Part::Node(_)) => false,
            (Part::Cell(x), Part::Cell(y)) => {
                out.push((x.face.id(), y.face.id()));
                continue;
            }
            _ => continue,
        };
        let (part, body) = if split_a { (&pa, a) } else { (&pb, b) };
        for kid in split(part, Some(body), budget)?.unwrap_or_default() {
            todo.push(if split_a { (kid, pb) } else { (pa, kid) });
        }
    }
    out.sort_unstable();
    out.dedup();
    Ok(out)
}

/// The size of a part's box, by its diagonal: which of two nodes to split first.
fn scale_of(p: &Part<'_>) -> f64 {
    let b = p.bx();
    (b.max() - b.min()).length()
}

/// Refuses an aim whose numbers are not finite, or not above zero for a width.
fn check_aim(aim: Aim) -> Result<(), BodyqError> {
    let ok = match aim {
        Aim::Width(w) => w.is_finite() && w > 0.0,
        Aim::Against(t) => t.is_finite() && t >= 0.0,
        Aim::Decide { allowance, width } => {
            allowance.is_finite() && allowance >= 0.0 && width.is_finite() && width > 0.0
        }
    };
    if ok {
        Ok(())
    } else {
        Err(BodyqError::Refused(BodyqRefusal::Tolerance))
    }
}

/// Whether `br` meets `aim`.
fn met(aim: Aim, br: &Bracket) -> bool {
    match aim {
        Aim::Width(w) => br.width() <= w,
        Aim::Against(t) => br.exceeds(t).is_some(),
        Aim::Decide { allowance, width } => br.exceeds(allowance).is_some() || br.width() <= width,
    }
}

/// An error met inside the search or the interiors test, with what was reached: the
/// budget's and the stop's as [`ContactError::Short`], the rest as they are.
fn cut<R>(e: BodyqError, reached: R) -> ContactError<R> {
    match e {
        BodyqError::Exhausted { limit } => ContactError::Short {
            reached,
            why: Short::Exhausted(Exhausted { limit }),
        },
        BodyqError::Cancelled => ContactError::Short {
            reached,
            why: Short::Stopped,
        },
        e => ContactError::Query(e),
    }
}

/// A part of one body's boundary.
#[derive(Clone, Copy)]
enum Part<'a> {
    /// A node of the face box tree.
    Node(FaceNode<'a>),
    /// A uv cell of one face.
    Cell(Cell<'a>),
    /// A stretch of one edge.
    Piece(Piece<'a>),
}

/// A stretch `t0..t1` of an edge's curve or of a probe curve, or a collapsed edge's point
/// (`span` `None`), with a certified box of it.
#[derive(Clone, Copy)]
struct Piece<'a> {
    of: Of<'a>,
    span: Option<(&'a Curve, f64, f64)>,
    bx: Extent3d,
}

/// What a piece is a stretch of.
#[derive(Clone, Copy)]
enum Of<'a> {
    /// An edge of a body.
    Edge(Edge<'a>),
    /// A probe curve over its whole range, which is no body's ([`curve_contact`]).
    Probe(&'a Curve, Extent1d),
}

/// Where a point of a search lies: on a body's face, edge or vertex, or on a probe curve
/// at its parameter.
#[derive(Debug, Clone, Copy, PartialEq)]
enum On {
    Body(Entity),
    Probe(f64),
}

/// A point of a search and where it lies.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Spot {
    on: On,
    point: Point3,
}

impl Spot {
    /// A point of a body's face, edge or vertex.
    fn body(entity: Entity, point: Point3) -> Self {
        Self {
            on: On::Body(entity),
            point,
        }
    }

    /// The body's foot, `None` for a probe's point.
    fn foot(self) -> Option<Foot> {
        match self.on {
            On::Body(entity) => Some(Foot {
                entity,
                point: self.point,
            }),
            On::Probe(_) => None,
        }
    }
}

/// What a search reached: the gap's bracket and the pair of points, the first side's then
/// the second's, that witness its upper end.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Found {
    gap: Bracket,
    witness: Option<[Spot; 2]>,
}

impl Found {
    /// As two bodies' gap: a search between two bodies only finds bodies' points.
    fn boundary(self) -> BoundaryGap {
        BoundaryGap {
            gap: self.gap,
            witness: self.witness.and_then(|[a, b]| {
                Some(Witness {
                    a: a.foot()?,
                    b: b.foot()?,
                })
            }),
        }
    }
}

/// A uv cell of a face, with a certified box of the face's points in it.
#[derive(Clone, Copy)]
struct Cell<'a> {
    face: Face<'a>,
    uv: Extent2d,
    bx: Extent3d,
    /// Where the cell lies against the face: `Inside` or `Near` (an `Outside` cell is
    /// dropped; a cell the face cannot place counts as `Near`).
    side: UvSide,
}

impl Part<'_> {
    fn bx(&self) -> Extent3d {
        match self {
            Self::Node(n) => n.bounding_box(),
            Self::Cell(c) => c.bx,
            Self::Piece(e) => e.bx,
        }
    }

    /// The least face id under the part: the heap's tie-break after the lower bound.
    fn key(&self) -> Option<FaceId> {
        match self {
            Self::Node(n) => n.faces().iter().map(|f| f.0).min(),
            Self::Cell(c) => Some(c.face.id()),
            Self::Piece(_) => None,
        }
    }
}

/// A pair of parts on the heap.
struct Pair<'a> {
    lower: f64,
    keys: (Option<FaceId>, Option<FaceId>),
    seq: u64,
    a: Part<'a>,
    b: Part<'a>,
}

impl PartialEq for Pair<'_> {
    fn eq(&self, o: &Self) -> bool {
        self.cmp(o) == Ordering::Equal
    }
}

impl Eq for Pair<'_> {}

impl PartialOrd for Pair<'_> {
    fn partial_cmp(&self, o: &Self) -> Option<Ordering> {
        Some(self.cmp(o))
    }
}

impl Ord for Pair<'_> {
    /// Reversed, so the max-heap gives the least (lower bound, keys, seq) first.
    fn cmp(&self, o: &Self) -> Ordering {
        o.lower
            .total_cmp(&self.lower)
            .then_with(|| o.keys.cmp(&self.keys))
            .then_with(|| o.seq.cmp(&self.seq))
    }
}

/// The parts a search over `body` starts from: the face tree's root and a cell for each
/// face with no box, or a cell for each listed face.
fn tops<'a>(body: &'a Brep, list: Option<&[FaceId]>) -> Result<Vec<Part<'a>>, BodyqError> {
    let mut out = Vec::new();
    if let Some(list) = list {
        let mut ids = list.to_vec();
        ids.sort_unstable();
        ids.dedup();
        for id in ids {
            let face = body
                .face(id)
                .ok_or(BodyqError::Refused(BodyqRefusal::NoEntity {
                    entity: Entity::Face(id),
                }))?;
            if let Some(c) = face_cell(face, face.bounding_box())? {
                out.push(Part::Cell(c));
            }
        }
        if list.is_empty() {
            return Err(BodyqError::Refused(BodyqRefusal::EmptyBody));
        }
        return Ok(out);
    }
    if body.faces().len() == 0 {
        return Err(BodyqError::Refused(BodyqRefusal::EmptyBody));
    }
    let tree = body.face_tree();
    if let Some(root) = tree.root() {
        out.push(Part::Node(root));
    }
    for &id in tree.unboxed() {
        if let Some(face) = body.face(id)
            && let Some(c) = face_cell(face, None)?
        {
            out.push(Part::Cell(c));
        }
    }
    Ok(out)
}

/// The edges of `body` (of the listed faces only, given a list) as whole pieces: the
/// parts that stand for the faces' boundaries once a cell has been set aside for them (see
/// [`no_inner_least`]).
fn rims<'a>(body: &'a Brep, list: Option<&[FaceId]>) -> Vec<Part<'a>> {
    let mut edges: Vec<Edge<'a>> = match list {
        Some(list) => list
            .iter()
            .filter_map(|&id| body.face(id))
            .flat_map(|f| f.uses().map(scx_brep::Use::edge))
            .collect(),
        None => body.edges().collect(),
    };
    edges.sort_by_key(|e| e.id());
    edges.dedup_by_key(|e| e.id());
    edges
        .into_iter()
        .filter_map(|edge| {
            let span = match edge.shape() {
                EdgeShape::Curve { curve, interval } => {
                    Some((curve, interval.min(), interval.max()))
                }
                EdgeShape::Collapsed => None,
            };
            piece(Of::Edge(edge), span).map(Part::Piece)
        })
        .collect()
}

/// The piece of `of` over `span`, its box enclosed by the curve's interval form; `None`
/// when it is not finite, or for a probe with no span.
fn piece<'a>(of: Of<'a>, span: Option<(&'a Curve, f64, f64)>) -> Option<Piece<'a>> {
    let p = match (span, of) {
        (Some((c, t0, t1)), _) => c.point_over(Ivl::new(t0, t1)),
        (None, Of::Edge(edge)) => {
            let q = edge.start().point();
            Point3::new(Ivl::from(q.x), Ivl::from(q.y), Ivl::from(q.z))
        }
        (None, Of::Probe(..)) => return None,
    };
    if !(p.x.is_finite() && p.y.is_finite() && p.z.is_finite()) {
        return None;
    }
    let bx = Extent3d::from_bounds(p.x.lo, p.y.lo, p.z.lo, p.x.hi, p.y.hi, p.z.hi)?;
    Some(Piece { of, span, bx })
}

/// The cell of `face`'s whole uv box, its box cut to `hint` (the face's own box); `None`
/// when the face's boundary proves the box holds none of it.
fn face_cell(face: Face<'_>, hint: Option<Extent3d>) -> Result<Option<Cell<'_>>, BodyqError> {
    let uv = face
        .uv_box()
        .ok_or_else(|| BodyqError::Defect(BodyqDefect::NoUvBox { face: face.id() }))?;
    Ok(cell(face, uv, None, hint)?.flatten())
}

/// The cell of `face` over `uv` (`parent` its parent cell's side): `Ok(None)` when its
/// face proves it empty or its box misses `hint`, wrapped so a caller tells "empty" from
/// "made". Surfaces with no box over a bounded uv box are a defect.
#[allow(clippy::option_option)]
fn cell(
    face: Face<'_>,
    uv: Extent2d,
    parent: Option<UvSide>,
    hint: Option<Extent3d>,
) -> Result<Option<Option<Cell<'_>>>, BodyqError> {
    let side = match parent {
        Some(UvSide::Inside) => UvSide::Inside,
        _ => face.side_of_cell(uv).unwrap_or(UvSide::Near),
    };
    if side == UvSide::Outside {
        return Ok(Some(None));
    }
    let bx = face
        .surface()
        .box_over(uv)
        .ok_or_else(|| BodyqError::Defect(BodyqDefect::NoFaceBox { face: face.id() }))?;
    let bx = match hint {
        Some(h) => match bx.intersect(h) {
            Some(b) => b,
            None => return Ok(Some(None)),
        },
        None => bx,
    };
    Ok(Some(Some(Cell { face, uv, bx, side })))
}

/// The quarters of `c` (halves when one direction cannot be cut in floating point), each
/// made with [`cell`]; `None` when neither direction can be cut.
fn quarters<'a>(c: &Cell<'a>, budget: &mut Budget) -> Result<Option<Vec<Cell<'a>>>, BodyqError> {
    let (lo, hi, mid) = (c.uv.min(), c.uv.max(), c.uv.mid());
    let can = |l: f64, m: f64, h: f64| l < m && m < h;
    let us: &[(f64, f64)] = if can(lo.x, mid.x, hi.x) {
        &[(lo.x, mid.x), (mid.x, hi.x)]
    } else {
        &[(lo.x, hi.x)]
    };
    let vs: &[(f64, f64)] = if can(lo.y, mid.y, hi.y) {
        &[(lo.y, mid.y), (mid.y, hi.y)]
    } else {
        &[(lo.y, hi.y)]
    };
    if us.len() == 1 && vs.len() == 1 {
        return Ok(None);
    }
    let mut out = Vec::with_capacity(4);
    for &(u0, u1) in us {
        for &(v0, v1) in vs {
            budget.charge(1)?;
            let Some(uv) = Extent2d::from_bounds(u0, v0, u1, v1) else {
                continue;
            };
            if let Some(Some(q)) = cell(c.face, uv, Some(c.side), None)? {
                out.push(q);
            }
        }
    }
    Ok(Some(out))
}

/// The largest coordinate magnitude of a box.
fn scale(b: &Extent3d) -> f64 {
    b.min()
        .to_vec()
        .max_dimension()
        .max(b.max().to_vec().max_dimension())
}

/// A proved lower bound on the distance between a point of `a` and one of `b`.
/// The most of the boxes' distance, the parts' ranges along the line between the boxes'
/// middles, [`level_gap`], [`round_gap`] and the profiles about a shared axis
/// ([`profile::profile_gap`]).
fn lower(a: &Part<'_>, b: &Part<'_>) -> f64 {
    let (ba, bb) = (a.bx(), b.bx());
    let round = ROUND * (scale(&ba) + scale(&bb));
    let mut lo = ba.min_distance(&bb) * (1.0 - ROUND) - round;
    if let Some(n) = (bb.mid() - ba.mid()).normalized().map(UnitVec3::as_vec)
        && let (Some(ra), Some(rb)) = (range(a, n), range(b, n))
    {
        let g = rb.lo - ra.hi - ROUND * (rb.lo.abs() + ra.hi.abs());
        lo = lo.max(g / (n.length() * (1.0 + ROUND)) * (1.0 - ROUND));
    }
    for la in levels(a) {
        for lb in levels(b) {
            if let Some(g) = level_gap(la, &ba, lb, &bb) {
                lo = lo.max(g * (1.0 - ROUND) - round);
            }
        }
    }
    let rounds = [(a, b), (b, a)].map(|(r, x)| match r {
        Part::Cell(c) => round_gap(c, x),
        _ => None,
    });
    for g in rounds
        .into_iter()
        .chain([profile::profile_gap(a, &ba, b, &bb)])
        .flatten()
    {
        lo = lo.max(g * (1.0 - ROUND) - round);
    }
    lo.max(0.0)
}

/// A certified range of `n . p` over the points `p` of a cell or piece; `None` for a node.
/// A piece's is the mean value form about its middle met with its natural range, so seen
/// across the curve it closes in second order as a cell's does.
fn range(part: &Part<'_>, n: Vec3) -> Option<Ivl> {
    match part {
        Part::Node(_) => None,
        Part::Cell(c) => c.face.surface().range_along(n, c.uv),
        Part::Piece(e) => {
            let dot = |x: Ivl, y: Ivl, z: Ivl| {
                Ivl::from(n.x) * x + Ivl::from(n.y) * y + Ivl::from(n.z) * z
            };
            let Some((c, t0, t1)) = e.span else {
                let (lo, hi) = (e.bx.min(), e.bx.max());
                return Some(dot(
                    Ivl::new(lo.x, hi.x),
                    Ivl::new(lo.y, hi.y),
                    Ivl::new(lo.z, hi.z),
                ));
            };
            let m = 0.5 * (t0 + t1);
            let whole = c.jet_over::<Ivl, 1>(Ivl::new(t0, t1), Approach::Above);
            let [d] = whole.d;
            let at = c.point_over(Ivl::from(m));
            let h = (Ivl::from(t0) - Ivl::from(m)).hull(Ivl::from(t1) - Ivl::from(m));
            let mean = dot(at.x, at.y, at.z) + dot(d.x, d.y, d.z) * h;
            let nat = dot(whole.point.x, whole.point.y, whole.point.z);
            let r = Ivl::new(mean.lo.max(nat.lo), mean.hi.min(nat.hi));
            (r.is_finite() && r.lo <= r.hi).then_some(r)
        }
    }
}

/// A lower bound on the gap from a sphere or cylinder cell `r` to any cell or piece `x`
/// outside it:
/// a point `p` of `x` is at least `n . (p - o)` from the centre `o` (from the axis, `n`
/// across it), for the unit `n` from `o` toward `x`'s box, and a point of `r` is the
/// radius from it, so the two are at least the least of `n . p` over `x` (its certified
/// range) less `n . o` and the radius apart. Seen along its normal a cell's range closes in
/// second order, so this closes a sphere or post over a face where the cells' padded boxes
/// stop at the padding. `None` for other surfaces.
fn round_gap(r: &Cell<'_>, x: &Part<'_>) -> Option<f64> {
    let xb = x.bx();
    let m = xb.mid();
    let (o, rad, n, slack) = match r.face.surface() {
        Surface::Sphere(s) => {
            let o = s.frame().origin();
            (o, s.radius().mm(), (m - o).normalized()?.as_vec(), 0.0)
        }
        Surface::Cylinder(c) => {
            let (o, d) = (c.frame().origin(), c.frame().z().as_vec());
            let w = m - o;
            let n = (w - d * w.dot(d)).normalized()?.as_vec();
            // `n` is across the axis to rounding: what is left of it along the axis, times
            // how far along the axis `x` reaches
            let [t0, t1] = xb.span_along(o, d);
            (
                o,
                c.radius().mm(),
                n,
                n.dot(d).abs() * t0.abs().max(t1.abs()),
            )
        }
        _ => return None,
    };
    let lo = range(x, n)?.lo;
    let off = n.dot(o.to_vec());
    let reach = (lo - off) / (n.length() * (1.0 + ROUND));
    Some(reach - rad - slack - ROUND * (lo.abs() + off.abs() + rad))
}

/// How [`search`] pushes a pair: onto the heap, or set aside (marked on its side).
type PushFn<'a, 'f> = dyn FnMut(&mut BinaryHeap<Pair<'a>>, &mut [bool; 2], Part<'a>, Part<'a>) + 'f;

/// Whether no point of cell `c` inside its face can be nearest to a point in `other`: the
/// derivative of `|S(u, v) - q|^2` along `u` or `v`, `2 (S - q) . S_u` (or `S_v`), keeps one
/// sign over the cell and the box ([`Surface::along`] encloses the partials). The least
/// distance between two boundaries is at points where, on each side, the point is on an
/// edge or both partials vanish (a point inside a face, the seam of a closed one included,
/// moves freely), so a pair with such a cell can be set aside once the face's edges are in
/// the search ([`rims`]). Only a `Near` cell is tried: an `Inside` one closes by itself,
/// and a `Near` one is where the edge would otherwise be found only by cells shrinking to
/// the required width along it. A cell on a bounded end of its surface's domain (a
/// sphere's pole, a cone's apex) is not: that end is no edge, and the least may sit on it
/// with the partials nonzero.
fn no_inner_least(c: &Cell<'_>, other: &Extent3d) -> bool {
    if c.side != UvSide::Near || on_domain_end(c) {
        return false;
    }
    let s = c.face.surface();
    let (Some(x), Some(y), Some(z)) = (
        s.along(Vec3::X, c.uv),
        s.along(Vec3::Y, c.uv),
        s.along(Vec3::Z, c.uv),
    ) else {
        return false;
    };
    let du = [x.du, y.du, z.du];
    let dv = [x.dv, y.dv, z.dv];
    let (p, q) = ((c.bx.min(), c.bx.max()), (other.min(), other.max()));
    let d = [
        Ivl::new(p.0.x, p.1.x) - Ivl::new(q.0.x, q.1.x),
        Ivl::new(p.0.y, p.1.y) - Ivl::new(q.0.y, q.1.y),
        Ivl::new(p.0.z, p.1.z) - Ivl::new(q.0.z, q.1.z),
    ];
    let g = |w: [Ivl; 3]| d[0] * w[0] + d[1] * w[1] + d[2] * w[2];
    let sign = |x: Ivl| x.is_finite() && x.mig() > 0.0;
    sign(g(du)) || sign(g(dv))
}

/// Whether cell `c` reaches a bounded end of its surface's domain.
fn on_domain_end(c: &Cell<'_>) -> bool {
    let d = c.face.surface().domain();
    let end = |d: ParamDomain, lo: f64, hi: f64| match d {
        ParamDomain::Periodic { .. } | ParamDomain::Unbounded => false,
        ParamDomain::Bounded(e) => lo <= e.min() || hi >= e.max(),
        ParamDomain::AtLeast { from, .. } => lo <= from,
        ParamDomain::AtMost { to, .. } => hi >= to,
    };
    let (lo, hi) = (c.uv.min(), c.uv.max());
    end(d.u, lo.x, hi.x) || end(d.v, lo.y, hi.y)
}

/// The distance from `p` to the line through `o` along the unit `d`.
fn off_line(p: Point3, o: Point3, d: Vec3) -> f64 {
    (p - o).cross(d).length()
}

/// A lower bound on the gap between the parts of two surfaces in boxes `ba` and `bb`, from
/// a distance both surfaces keep constant: the distance from an axis for two cylinders, from
/// a centre for two spheres (or circles on them, see [`levels`]). Each is 1-Lipschitz, so two points with levels `ra` and `rb`
/// of nearly the same function are at least `|ra - rb|` apart, less how far the two
/// functions differ over the boxes. This is what closes a coaxial or concentric pair, whose
/// whole surfaces are at the least gap (a peg in its hole), where the boxes and ranges
/// close only as the cells shrink. `None` for other pairs.
fn level_gap(la: Level, ba: &Extent3d, lb: Level, bb: &Extent3d) -> Option<f64> {
    match (la, lb) {
        (Level::Axis(oa, da, ra), Level::Axis(ob, db, rb)) => {
            // |d(q, A) - d(q, B)| is at most the distance from the foot of q on one axis to
            // the other axis, which is convex along the axis: its greatest over a box's span
            // is at an end of the span (by symmetry either part's box will do)
            let spread = |b: &Extent3d, o: Point3, d: Vec3, o2: Point3, d2: Vec3| {
                let [t0, t1] = b.span_along(o, d);
                off_line(o + d * t0, o2, d2).max(off_line(o + d * t1, o2, d2))
            };
            // over either box: |p - q| >= |d(p, A) - d(q, A)| for p on A, q on B
            let over = |b: &Extent3d| spread(b, oa, da, ob, db).max(spread(b, ob, db, oa, da));
            let e = over(bb).min(over(ba));
            Some((ra - rb).abs() - e)
        }
        (Level::Centre(oa, ra), Level::Centre(ob, rb)) => Some((ra - rb).abs() - oa.distance(ob)),
        _ => None,
    }
}

/// A distance a part keeps constant: from an axis (through a point, along a unit vector)
/// or from a centre.
#[derive(Clone, Copy)]
enum Level {
    Axis(Point3, Vec3, f64),
    Centre(Point3, f64),
}

/// The levels a part keeps: a cylinder cell its axis distance, a sphere cell its centre
/// distance, a circle's piece both (it lies on the cylinder about its own axis and on the
/// sphere about its centre, each of its radius).
fn levels(part: &Part<'_>) -> Vec<Level> {
    match part {
        Part::Cell(c) => match c.face.surface() {
            Surface::Cylinder(s) => vec![Level::Axis(
                s.frame().origin(),
                s.frame().z().as_vec(),
                s.radius().mm(),
            )],
            Surface::Sphere(s) => vec![Level::Centre(s.frame().origin(), s.radius().mm())],
            _ => Vec::new(),
        },
        Part::Piece(Piece {
            span: Some((Curve::Circle(k), _, _)),
            ..
        }) => {
            let (o, r) = (k.frame().origin(), k.radius().mm());
            vec![
                Level::Axis(o, k.frame().z().as_vec(), r),
                Level::Centre(o, r),
            ]
        }
        _ => Vec::new(),
    }
}

/// The nearest point of `face` to `p` this method finds: the surface's foot when it lies
/// inside the face, else the nearest point of the face's edges and vertices; `None` for a
/// foot outside a face with no edges.
fn onto(
    face: Face<'_>,
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Spot>, BodyqError> {
    let f = face_foot(face, p, budget, stop)?;
    if f.side == Some(UvSide::Inside) {
        return Ok(Some(Spot::body(Entity::Face(face.id()), f.point)));
    }
    let mut best: Option<(f64, Spot)> = None;
    for u in face.uses() {
        let foot = onto_edge(u.edge(), p, budget, stop)?;
        let d = foot.point.distance(p);
        if best.is_none_or(|(e, _)| d < e) {
            best = Some((d, foot));
        }
    }
    Ok(best.map(|(_, foot)| foot))
}

/// The nearest point of `edge` to `p` this method finds: its curve's foot inside its
/// interval, else the nearer end vertex.
fn onto_edge(
    edge: Edge<'_>,
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Spot, BodyqError> {
    let mut best = edge_foot(edge, p, budget, stop)?
        .map(|(_, q, d)| (d, Spot::body(Entity::Edge(edge.id()), q)));
    for v in [edge.start(), edge.end()] {
        let d = v.point().distance(p);
        if best.is_none_or(|(e, _)| d < e) {
            best = Some((d, Spot::body(Entity::Vertex(v.id()), v.point())));
        }
    }
    let (_, foot) = best.unwrap_or_else(|| {
        (
            0.0,
            Spot::body(Entity::Vertex(edge.start().id()), edge.start().point()),
        )
    });
    Ok(foot)
}

/// The nearest point of the face, edge or probe curve a cell or piece is of, as [`onto`],
/// [`onto_edge`] and [`probe::onto_probe`] find it.
fn onto_part(
    part: &Part<'_>,
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Spot>, BodyqError> {
    match part {
        Part::Node(_) => Ok(None),
        Part::Cell(c) => onto(c.face, p, budget, stop),
        Part::Piece(Piece {
            of: Of::Edge(edge), ..
        }) => onto_edge(*edge, p, budget, stop).map(Some),
        Part::Piece(Piece {
            of: Of::Probe(curve, over),
            ..
        }) => probe::onto_probe(curve, *over, p, budget, stop).map(Some),
    }
}

/// The best witness so far.
#[derive(Clone, Copy)]
struct Best {
    upper: f64,
    witness: Option<[Spot; 2]>,
}

/// Projects from a start in `pa` or `pb` (a cell's centre inside its face, else a piece's
/// middle) to the other part's face or edge and back, keeping any pair of points nearer
/// than `best`. Where two boundaries touch, the projections close on the touching point
/// only as fast as the gap shrinks against their curvature (a sphere on a plane moves its
/// foot by the fraction gap / radius a round); when a round moves the start almost as far
/// as the one before, a line search along that move finds the point.
fn witness(
    pa: &Part<'_>,
    pb: &Part<'_>,
    best: &mut Best,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), BodyqError> {
    let start = |p: &Part<'_>| match p {
        Part::Cell(c) => {
            let m = c.uv.mid();
            (c.side == UvSide::Inside || c.face.contains_uv(m) == Some(UvSide::Inside))
                .then(|| Spot::body(Entity::Face(c.face.id()), c.face.surface().point(m)))
        }
        Part::Piece(e) => match (e.span, e.of) {
            (Some((c, t0, t1)), Of::Edge(edge)) => Some(Spot::body(
                Entity::Edge(edge.id()),
                c.point(0.5 * (t0 + t1)),
            )),
            (Some((c, t0, t1)), Of::Probe(..)) => {
                let t = 0.5 * (t0 + t1);
                Some(Spot {
                    on: On::Probe(t),
                    point: c.point(t),
                })
            }
            (None, Of::Edge(edge)) => Some(Spot::body(
                Entity::Vertex(edge.start().id()),
                edge.start().point(),
            )),
            (None, Of::Probe(..)) => None,
        },
        Part::Node(_) => None,
    };
    let (here, from_a) = match (start(pa), start(pb)) {
        (Some(s), _) => (s, true),
        (None, Some(s)) => (s, false),
        (None, None) => return Ok(()),
    };
    // (the part projected onto from the start's side, the start's own part)
    let (other, own) = if from_a { (pb, pa) } else { (pa, pb) };
    let keep = |s: Spot, t: Spot, best: &mut Best| keep_pair(from_a, s, t, best);
    // one round from a start-side point: its foot on the other part and the distance
    let round = |s: Spot,
                 best: &mut Best,
                 budget: &mut Budget|
     -> Result<Option<(Spot, f64)>, BodyqError> {
        let Some(t) = onto_part(other, s.point, budget, stop)? else {
            return Ok(None);
        };
        Ok(Some((t, keep(s, t, best))))
    };
    let mut starts = vec![here];
    let mut s = here;
    for _ in 0..PROJECTIONS {
        let Some((t, _)) = round(s, best, budget)? else {
            return Ok(());
        };
        let Some(back) = onto_part(own, t.point, budget, stop)? else {
            return Ok(());
        };
        let _ = keep(back, t, best);
        starts.push(back);
        s = back;
    }
    // the last three moves of the start
    let [.., s0, s1, s2, s3] = starts[..] else {
        return Ok(());
    };
    let (mp, m0, m1) = (
        (s1.point - s0.point).length(),
        s2.point - s1.point,
        s3.point - s2.point,
    );
    // Slow: each move nearly as long as the one before, or the moves shrinking by a ratio
    // that grows (slower than linear: the crawl where the boundaries are tangent, whose
    // moves shrink as the cube of the distance left, PF2999's rod on a plate).
    let (l0, l1) = (m0.length(), m1.length());
    let slow = l1 > SLOW * l0 || l1 * mp > l0 * l0;
    if !slow || l1.is_nan() || l1 == 0.0 {
        return Ok(());
    }
    // f(k) is the gap from the start stepped k moves on, put back on its part
    let f = |k: f64, best: &mut Best, budget: &mut Budget| -> Result<f64, BodyqError> {
        let Some(s) = onto_part(own, s3.point + m1 * k, budget, stop)? else {
            return Ok(f64::INFINITY);
        };
        Ok(round(s, best, budget)?.map_or(f64::INFINITY, |(_, d)| d))
    };
    let mut prev = (0.0, f(0.0, best, budget)?);
    let mut k = 1.0;
    let mut cur = (k, f(k, best, budget)?);
    let mut doublings = 0;
    while cur.1 < prev.1 && doublings < LINE_STEPS {
        prev = cur;
        k *= 2.0;
        cur = (k, f(k, best, budget)?);
        doublings += 1;
    }
    // the least is in (prev.0 / 2, cur.0): a golden section
    let (mut lo, mut hi) = (prev.0 * 0.5, cur.0);
    let (mut x1, mut x2) = (hi - GOLD * (hi - lo), lo + GOLD * (hi - lo));
    let (mut f1, mut f2) = (f(x1, best, budget)?, f(x2, best, budget)?);
    for _ in 0..LINE_STEPS {
        if f1 <= f2 {
            hi = x2;
            (x2, f2) = (x1, f1);
            x1 = hi - GOLD * (hi - lo);
            f1 = f(x1, best, budget)?;
        } else {
            lo = x1;
            (x1, f1) = (x2, f2);
            x2 = lo + GOLD * (hi - lo);
            f2 = f(x2, best, budget)?;
        }
    }
    Ok(())
}

/// Keeps the pair of a start-side point `s` and its foot `t` when nearer than `best` (the
/// start on the first body when `from_a`), and returns their distance rounded up.
fn keep_pair(from_a: bool, s: Spot, t: Spot, best: &mut Best) -> f64 {
    let (pa, pb) = if from_a { (s, t) } else { (t, s) };
    let (p, q) = (pa.point, pb.point);
    let up = p.distance(q) * (1.0 + ROUND)
        + ROUND * (p.to_vec().max_dimension() + q.to_vec().max_dimension());
    if up < best.upper {
        *best = Best {
            upper: up,
            witness: Some([pa, pb]),
        };
    }
    up
}

/// The best-first search from `tops_a` and `tops_b` until `aim` holds.
fn search<'a>(
    a: Option<&'a Brep>,
    b: &'a Brep,
    tops_a: &[Part<'a>],
    tops_b: &[Part<'a>],
    rims_a: &[Part<'a>],
    rims_b: &[Part<'a>],
    aim: Aim,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Found, ContactError<Found>> {
    let mut heap: BinaryHeap<Pair<'a>> = BinaryHeap::new();
    let mut seq = 0_u64;
    // whether a pair was set aside for each body's boundary (see `no_inner_least`)
    let mut aside = [false, false];
    let mut push =
        |heap: &mut BinaryHeap<Pair<'a>>, aside: &mut [bool; 2], pa: Part<'a>, pb: Part<'a>| {
            for (i, (p, q)) in [(&pa, &pb), (&pb, &pa)].into_iter().enumerate() {
                if let Part::Cell(c) = p
                    && no_inner_least(c, &q.bx())
                {
                    if let Some(f) = aside.get_mut(i) {
                        *f = true;
                    }
                    return;
                }
            }
            let lo = lower(&pa, &pb);
            heap.push(Pair {
                lower: lo,
                keys: (pa.key(), pb.key()),
                seq,
                a: pa,
                b: pb,
            });
            seq += 1;
        };
    for &pa in tops_a {
        for &pb in tops_b {
            push(&mut heap, &mut aside, pa, pb);
        }
    }
    // once a pair is set aside on a body's side, that body's edges stand for its faces'
    // boundaries: each against the other body's tops and, once both sides are, the other
    // body's edges (each pair pushed once)
    let mut rimmed = [false, false];
    let mut add_rims = |heap: &mut BinaryHeap<Pair<'a>>,
                        aside: &mut [bool; 2],
                        push: &mut PushFn<'a, '_>,
                        budget: &mut Budget|
     -> Result<(), BodyqError> {
        loop {
            let first = aside[0] && !rimmed[0];
            let second = aside[1] && !rimmed[1];
            if !first && !second {
                return Ok(());
            }
            let other_rimmed = if first {
                rimmed[0] = true;
                rimmed[1]
            } else {
                rimmed[1] = true;
                rimmed[0]
            };
            let (mine, tops, theirs) = if first {
                (rims_a, tops_b, rims_b)
            } else {
                (rims_b, tops_a, rims_a)
            };
            for &e in mine {
                budget.charge(1)?;
                let others = tops.iter().chain(if other_rimmed { theirs } else { &[] });
                for &o in others {
                    if first {
                        push(heap, aside, e, o);
                    } else {
                        push(heap, aside, o, e);
                    }
                }
            }
        }
    };
    let size = |tops: &[Part<'a>]| tops.iter().map(|p| scale(&p.bx())).fold(0.0, f64::max);
    let reach = size(tops_a) + size(tops_b);
    let mut best = Best {
        upper: f64::INFINITY,
        witness: None,
    };
    // the least lower bound of a pair that cannot be cut finer
    let mut stuck = f64::INFINITY;
    let reached = |heap: &BinaryHeap<Pair<'a>>, best: &Best, stuck: f64| {
        let floor = heap
            .peek()
            .map_or(f64::INFINITY, |p| p.lower)
            .min(stuck)
            .min(best.upper);
        Bracket::new(floor, best.upper).map(|gap| Found {
            gap,
            witness: best.witness,
        })
    };
    if let Err(e) = add_rims(&mut heap, &mut aside, &mut push, budget) {
        let now = reached(&heap, &best, stuck).ok_or(ContactError::Query(BodyqError::Defect(
            BodyqDefect::NoBoundary,
        )))?;
        return Err(cut(e, now));
    }
    loop {
        let Some(now) = reached(&heap, &best, stuck) else {
            // every part was dropped: no boundary point at all
            return Err(ContactError::Query(BodyqError::Defect(
                BodyqDefect::NoBoundary,
            )));
        };
        if met(aim, &now.gap) {
            return Ok(now);
        }
        // the bounds are rounded by a few ulps of the coordinates each way: a bracket that
        // narrow is as narrow as this arithmetic makes it, and cutting finer only adds pairs
        if now.gap.upper().is_finite() && now.gap.width() <= 4.0 * ROUND * (reach + now.gap.upper())
        {
            return Err(ContactError::Short {
                reached: now,
                why: Short::Precision,
            });
        }
        let Some(top) = heap.pop() else {
            return Err(ContactError::Short {
                reached: now,
                why: Short::Precision,
            });
        };
        if top.lower >= best.upper {
            continue;
        }
        let step = (|| -> Result<(), BodyqError> {
            stop.check()?;
            budget.charge(1)?;
            if !matches!(top.a, Part::Node(_)) && !matches!(top.b, Part::Node(_)) {
                witness(&top.a, &top.b, &mut best, budget, stop)?;
            }
            // split the larger part; a cell that cannot be cut gives way to the other
            let bigger_a = top.a.bx().max_length() >= top.b.bx().max_length();
            let order = if bigger_a {
                [true, false]
            } else {
                [false, true]
            };
            for split_a in order {
                let (part, body) = if split_a {
                    (&top.a, a)
                } else {
                    (&top.b, Some(b))
                };
                let Some(kids) = split(part, body, budget)? else {
                    continue;
                };
                for k in kids {
                    if split_a {
                        push(&mut heap, &mut aside, k, top.b);
                    } else {
                        push(&mut heap, &mut aside, top.a, k);
                    }
                }
                return Ok(());
            }
            stuck = stuck.min(top.lower);
            Ok(())
        })();
        let step = step.and_then(|()| add_rims(&mut heap, &mut aside, &mut push, budget));
        if let Err(e) = step {
            let now = reached(&heap, &best, stuck.min(top.lower)).unwrap_or(now);
            return Err(cut(e, now));
        }
    }
}

/// The parts `part` of `body` splits into: a node's two children or, for a leaf, its
/// faces' cells; a cell's quarters; a piece's halves. `None` for a cell or piece that
/// cannot be cut.
fn split<'a>(
    part: &Part<'a>,
    body: Option<&'a Brep>,
    budget: &mut Budget,
) -> Result<Option<Vec<Part<'a>>>, BodyqError> {
    match part {
        Part::Node(n) => {
            // a node is only ever of a body's face tree
            let Some(body) = body else {
                return Ok(None);
            };
            if let Some(kids) = n.children() {
                return Ok(Some(kids.into_iter().map(Part::Node).collect()));
            }
            let mut out = Vec::new();
            for &(id, bx) in n.faces() {
                budget.charge(1)?;
                if let Some(face) = body.face(id)
                    && let Some(c) = face_cell(face, Some(bx))?
                {
                    out.push(Part::Cell(c));
                }
            }
            Ok(Some(out))
        }
        Part::Cell(c) => Ok(quarters(c, budget)?.map(|q| q.into_iter().map(Part::Cell).collect())),
        Part::Piece(e) => {
            let Some((c, t0, t1)) = e.span else {
                return Ok(None);
            };
            let m = 0.5 * (t0 + t1);
            if !(t0 < m && m < t1) {
                return Ok(None);
            }
            let mut out = Vec::with_capacity(2);
            for (lo, hi) in [(t0, m), (m, t1)] {
                budget.charge(1)?;
                if let Some(k) = piece(e.of, Some((c, lo, hi))) {
                    out.push(Part::Piece(k));
                }
            }
            Ok(Some(out))
        }
    }
}

/// Whether the interiors of `a` and `b` overlap, given their boundaries' gap (see the
/// module note).
fn interiors(
    a: &Brep,
    b: &Brep,
    closest: &BoundaryGap,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Interiors, BodyqError> {
    let solid = |x: &Brep| x.regions().any(Region::is_solid);
    if !solid(a) || !solid(b) {
        // a body with no material has no interior to overlap
        return Ok(Interiors::Disjoint);
    }
    if closest.gap.lower() > 0.0 {
        match (
            shells_in(a, b, budget, stop)?,
            shells_in(b, a, budget, stop)?,
        ) {
            (Some(true), _) | (_, Some(true)) => return Ok(Interiors::Overlap),
            (Some(false), Some(false)) => return Ok(Interiors::Disjoint),
            _ => {}
        }
    }
    let tol = coincidence(a, None).max(coincidence(b, None));
    if vertices_in(a, b, budget, stop)? || vertices_in(b, a, budget, stop)? {
        return Ok(Interiors::Overlap);
    }
    let sides = witness_sides(a, b, closest, budget, stop)?;
    let normals = sides.map(|[sa, sb]| [sa.n, sb.n]);
    if let Some([na, nb]) = normals
        && probe_beside(a, b, closest, na, nb, budget, stop)?
    {
        return Ok(Interiors::Overlap);
    }
    if let Some(sides) = sides
        && deep_inside(a, b, sides, tol, budget, stop)?
    {
        return Ok(Interiors::Overlap);
    }
    if separated(a, b, normals, tol, budget)? {
        return Ok(Interiors::Disjoint);
    }
    // A peg flush in its bore: the bore's cylinder keeps the peg in and the plate out.
    for cyl in cylinder::candidates(a, b, tol) {
        stop.check()?;
        for (x, y) in [(a, b), (b, a)] {
            if cylinder::inside(x, &cyl, tol, budget)?
                && cylinder::outside(y, &cyl, tol, budget, stop)?
            {
                return Ok(Interiors::Disjoint);
            }
        }
    }
    // Every face near the overlap a plane with straight edges: the exact polygon proof.
    planar::interiors(a, b, budget, stop)
}

/// Whether `p` is in `body`'s material: `Some(true)` inside a solid region, `Some(false)`
/// in another region, `None` on the boundary.
fn material(
    body: &Brep,
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<bool>, BodyqError> {
    if body
        .bounding_box()
        .is_some_and(|bx| !bx.contains_point(p, 0.0))
    {
        return Ok(Some(false));
    }
    Ok(match classify_point(body, p, budget, stop)? {
        PointClass::In(r) => Some(body.region(r).is_some_and(Region::is_solid)),
        PointClass::On(_) => None,
    })
}

/// With the boundaries apart, whether a shell of `x`'s material lies in `y`'s:
/// `Some(true)` when one point of one does, `Some(false)` when a point of each is outside
/// it, `None` when a shell has no point to try or its point is on `y`'s boundary.
fn shells_in(
    x: &Brep,
    y: &Brep,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<bool>, BodyqError> {
    let mut open = false;
    for sh in x.shells() {
        if !sh.region().is_solid() {
            continue;
        }
        let Some(p) = sh.faces().find_map(|(f, _)| face_point(f)) else {
            open = true;
            continue;
        };
        match material(y, p, budget, stop)? {
            Some(true) => return Ok(Some(true)),
            Some(false) => {}
            None => open = true,
        }
    }
    Ok((!open).then_some(false))
}

/// A point of `face`: the start of its first use, else its surface at the centre of its uv
/// box when that is inside it.
fn face_point(face: Face<'_>) -> Option<Point3> {
    if let Some(u) = face.uses().next() {
        return Some(u.start().point());
    }
    let m = face.uv_box()?.mid();
    (face.contains_uv(m) == Some(UvSide::Inside)).then(|| face.surface().point(m))
}

/// Whether a vertex of `x` is in `y`'s material.
fn vertices_in(x: &Brep, y: &Brep, budget: &mut Budget, stop: &Stop) -> Result<bool, BodyqError> {
    for v in x.vertices() {
        if material(y, v.point(), budget, stop)? == Some(true) {
            return Ok(true);
        }
    }
    Ok(false)
}

/// A point of the witness on a face of its body: the face, the foot's uv on it and the
/// outward normal there.
#[derive(Debug, Clone, Copy)]
struct Side {
    face: FaceId,
    uv: Point2,
    n: Vec3,
}

/// The faces, uvs and outward normals of the two bodies at the witness, when both its
/// points are faces' points with a normal and one material side.
fn witness_sides(
    a: &Brep,
    b: &Brep,
    closest: &BoundaryGap,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<[Side; 2]>, BodyqError> {
    let Some(w) = closest.witness else {
        return Ok(None);
    };
    let Some(sa) = side_at(a, w.a, budget, stop)? else {
        return Ok(None);
    };
    Ok(side_at(b, w.b, budget, stop)?.map(|sb| [sa, sb]))
}

/// The face, uv and outward normal of `body` at the witness's point `foot` (see
/// [`witness_sides`]).
fn side_at(
    body: &Brep,
    foot: Foot,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Side>, BodyqError> {
    // A foot on an edge has a normal when the edge lies in one face (a seam or a pole's
    // edge); between two faces the normal is not one.
    let id = match foot.entity {
        Entity::Face(id) => id,
        Entity::Edge(e) => {
            let Some(edge) = body.edge(e) else {
                return Ok(None);
            };
            let mut faces = edge.uses().map(|u| u.face().id());
            let Some(id) = faces.next() else {
                return Ok(None);
            };
            if faces.any(|f| f != id) {
                return Ok(None);
            }
            id
        }
        _ => return Ok(None),
    };
    let Some(face) = body.face(id) else {
        return Ok(None);
    };
    let uv = face_foot(face, foot.point, budget, stop)?.uv;
    match outward_normal(body, id, uv) {
        Ok(Some(n)) => Ok(Some(Side { face: id, uv, n })),
        Ok(None) | Err(BodyqError::Refused(_)) => Ok(None),
        Err(e) => Err(e),
    }
}

/// Whether a probe beside the witness, stepped against both outward normals, is in both
/// bodies' material.
fn probe_beside(
    a: &Brep,
    b: &Brep,
    closest: &BoundaryGap,
    na: Vec3,
    nb: Vec3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BodyqError> {
    let (Some(w), Some(d)) = (
        closest.witness,
        (na + nb).normalized().map(UnitVec3::as_vec),
    ) else {
        return Ok(false);
    };
    if (na + nb).length() < 0.1 {
        // back to back: no step goes into both
        return Ok(false);
    }
    let size = match (a.bounding_box(), b.bounding_box()) {
        (Some(x), Some(y)) => x.max_length().min(y.max_length()),
        _ => return Ok(false),
    };
    let m = w.a.point.midpoint(w.b.point);
    for f in PROBES {
        let p = m - d * (f * size);
        if material(a, p, budget, stop)? == Some(true)
            && material(b, p, budget, stop)? == Some(true)
        {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Whether a point deep in the overlap at the witness is in both bodies' material: where
/// the boundaries cross at a shallow angle (a rod sunk a little into a plate) the overlap
/// is a thin lens whose width the probes' steps miss, but its middle is half way between
/// the deepest point of one witness face under the other face and that point's foot on it
/// ([`deepest`]). Tried from each side, the deeper one classified; a depth of `2 tol` or
/// less leaves no point of the lens more than `tol` from both boundaries, which the
/// classification reads as on them, so none is tried.
fn deep_inside(
    a: &Brep,
    b: &Brep,
    [sa, sb]: [Side; 2],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BodyqError> {
    let mut best: Option<(f64, Point3)> = None;
    for (x, sx, y, sy) in [(a, sa, b, sb), (b, sb, a, sa)] {
        if let Some((depth, p)) = deepest(x, sx, y, sy.face, budget, stop)?
            && depth > 2.0 * tol
            && best.is_none_or(|(d, _)| depth > d)
        {
            best = Some((depth, p));
        }
    }
    let Some((_, p)) = best else {
        return Ok(false);
    };
    Ok(material(a, p, budget, stop)? == Some(true) && material(b, p, budget, stop)? == Some(true))
}

/// From the witness's point on `x`'s face (`sx`), Newton's steps toward the point of that
/// face least far along `y`'s outward normal at its foot on `y`'s face `fy`: the deepest
/// point under that face, where the two normals are opposite. The answer is the last
/// point's depth under `y`'s face (positive inside) and the point half way to its foot.
/// `None` when the witness's own point has no foot inside `fy` or no normal there. Only
/// a candidate: the caller classifies it, so a step that wanders proves nothing wrong.
fn deepest(
    x: &Brep,
    sx: Side,
    y: &Brep,
    fy: FaceId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(f64, Point3)>, BodyqError> {
    let (Some(fx), Some(gy)) = (x.face(sx.face), y.face(fy)) else {
        return Ok(None);
    };
    let Some(uv_box) = fx.uv_box() else {
        return Ok(None);
    };
    let mut uv = sx.uv;
    let mut last = None;
    for k in 0..=DEEP_STEPS {
        budget.charge(1)?;
        let j = fx.surface().jet::<2>(uv, crate::geom::ABOVE);
        let at = |i, l| j.get(i, l).filter(|v: &Vec3| v.is_finite());
        let (Some(q), Some(su), Some(sv), Some(suu), Some(suv), Some(svv)) =
            (at(0, 0), at(1, 0), at(0, 1), at(2, 0), at(1, 1), at(0, 2))
        else {
            break;
        };
        let q = q.to_point();
        let foot = face_foot(gy, q, budget, stop)?;
        if foot.side != Some(UvSide::Inside) {
            break;
        }
        let ny = match outward_normal(y, fy, foot.uv) {
            Ok(Some(n)) => n,
            Ok(None) | Err(BodyqError::Refused(_)) => break,
            Err(e) => return Err(e),
        };
        last = Some(((foot.point - q).dot(ny), q.midpoint(foot.point)));
        if k == DEEP_STEPS {
            break;
        }
        // Newton on the height `ny . S(u, v)`: its gradient and Hessian in uv. A ruled
        // face (a cylinder along its axis) has no curvature one way, so where the Hessian
        // is singular to rounding the step is Newton's along the gradient alone.
        let g = [su.dot(ny), sv.dot(ny)];
        let h = [suu.dot(ny), suv.dot(ny), svv.dot(ny)];
        let det = h[0] * h[2] - h[1] * h[1];
        let step = if h[0] > 0.0 && det > ROUND * (h[0] * h[0] + 2.0 * h[1] * h[1] + h[2] * h[2]) {
            [
                -(h[2] * g[0] - h[1] * g[1]) / det,
                -(h[0] * g[1] - h[1] * g[0]) / det,
            ]
        } else {
            let curve = g[0] * (h[0] * g[0] + h[1] * g[1]) + g[1] * (h[1] * g[0] + h[2] * g[1]);
            if curve.is_nan() || curve <= 0.0 {
                break;
            }
            let t = (g[0] * g[0] + g[1] * g[1]) / curve;
            [-t * g[0], -t * g[1]]
        };
        let next = Point2::new(
            (uv.x + step[0]).clamp(uv_box.min().x, uv_box.max().x),
            (uv.y + step[1]).clamp(uv_box.min().y, uv_box.max().y),
        );
        if !(next.x.is_finite() && next.y.is_finite()) || next == uv {
            break;
        }
        uv = next;
    }
    Ok(last)
}

/// Whether a plane keeps the two boundaries apart to within `tol`: tried along the
/// witness's normals, then the normals of the planar faces of each body near the other.
fn separated(
    a: &Brep,
    b: &Brep,
    normals: Option<[Vec3; 2]>,
    tol: f64,
    budget: &mut Budget,
) -> Result<bool, BodyqError> {
    let mut dirs: Vec<Vec3> = normals.map_or_default(|n| n.to_vec());
    for (x, y) in [(a, b), (b, a)] {
        let near = y.bounding_box().and_then(|bx| bx.expanded(tol));
        let faces: Vec<Face<'_>> = match near {
            Some(bx) => x.faces_meeting(bx).collect(),
            None => x.faces().collect(),
        };
        for f in faces {
            if let Surface::Plane(_) = f.surface()
                && let Some(uv) = f.uv_box()
                && let Some(n) = f.surface().normal(uv.mid(), crate::geom::ABOVE)
            {
                dirs.push(n.as_vec());
            }
        }
    }
    // A direction repeats one tried when no point of either body reaches along the two
    // more than `tol` apart: a witness's normal a few ulps off a plate's own (PF2999's rod
    // lying on the plate) is not the plate's normal, whose plane alone separates.
    let reach = [a, b]
        .iter()
        .filter_map(|x| x.bounding_box())
        .map(|bx| scale(&bx))
        .fold(0.0, f64::max);
    let mut tried: Vec<Vec3> = Vec::new();
    for n in dirs {
        let Some(n) = n.normalized().map(UnitVec3::as_vec) else {
            continue;
        };
        if tried
            .iter()
            .any(|t| (n - *t).length().min((n + *t).length()) * reach <= tol)
        {
            continue;
        }
        tried.push(n);
        for n in [n, -n] {
            let hi_a = support(a, n, budget)?;
            let lo_b = -support(b, -n, budget)?;
            if hi_a <= lo_b + tol {
                return Ok(true);
            }
        }
    }
    Ok(false)
}

/// A certified upper bound on `n . p` over the boundary of `body`: the greatest of its
/// faces' [`Surface::range_along`] over their uv boxes, the face tree skipping what cannot
/// raise it. Infinite when a face cannot be ranged.
fn support(body: &Brep, n: Vec3, budget: &mut Budget) -> Result<f64, BodyqError> {
    let mut best = f64::NEG_INFINITY;
    let range = |face: Face<'_>, budget: &mut Budget| -> Result<f64, BodyqError> {
        budget.charge(1)?;
        let hi = face
            .uv_box()
            .and_then(|uv| face.surface().range_along(n, uv))
            .map_or(f64::INFINITY, |r| r.hi);
        // a sphere's face reaches no further along `n` than its sphere, and a NURBS face no
        // further than its patches' control hulls: tighter than the range over the whole
        // uv box, which is first order (a rational NURBS cylinder's quarter arcs range a
        // whole radius past the circle: PF2999's rod lying on a plate)
        let round = match face.surface() {
            Surface::Sphere(s) => {
                let o = n.dot(s.frame().origin().to_vec());
                let r = s.radius().mm() * n.length();
                o + r + ROUND * (o.abs() + r)
            }
            Surface::Nurbs(s) => face
                .uv_box()
                .and_then(|uv| hull_reach(s, uv, n))
                .unwrap_or(f64::INFINITY),
            _ => f64::INFINITY,
        };
        Ok(hi.min(round))
    };
    let tree = body.face_tree();
    for &id in tree.unboxed() {
        if let Some(f) = body.face(id) {
            best = best.max(range(f, budget)?);
        }
    }
    let reach = |bx: &Extent3d| bx.span_along(Point3::ORIGIN, n)[1] + ROUND * scale(bx);
    let mut stack: Vec<FaceNode<'_>> = tree.root().into_iter().collect();
    while let Some(node) = stack.pop() {
        if reach(&node.bounding_box()) <= best {
            continue;
        }
        if let Some(kids) = node.children() {
            stack.extend(kids);
            continue;
        }
        for &(id, bx) in node.faces() {
            if reach(&bx) <= best {
                continue;
            }
            if let Some(f) = body.face(id) {
                best = best.max(range(f, budget)?);
            }
        }
    }
    Ok(best)
}

/// A certified upper bound on `n . p` over NURBS surface `s` on `uv`: the greatest of the
/// control points' reach along `n` over the Bézier patches that meet `uv` (a rational patch
/// with positive weights lies in its control points' convex hull, [`Hull::of`] proving the
/// weights positive and carrying the extraction's error). `None` when `uv` is not inside
/// the net's domain (a face past it reads the surface's continuation, which no patch
/// holds) or a patch meeting it has no hull.
///
/// [`Hull::of`]: scx_nurbs_surface::hull::Hull::of
fn hull_reach(s: &NurbsSurface<3>, uv: Extent2d, n: Vec3) -> Option<f64> {
    let d = s.domain();
    let inside = d.min().x <= uv.min().x
        && uv.max().x <= d.max().x
        && d.min().y <= uv.min().y
        && uv.max().y <= d.max().y;
    if !inside {
        return None;
    }
    let hulls = s.hulls_over(&uv)?;
    (0..)
        .map_while(|k| hulls.get(k))
        .map(|h| h.range_along(n).hi)
        .reduce(f64::max)
}
