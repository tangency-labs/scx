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
//! pair whose cell straddles its face's boundary, and along which some direction of its surface
//! keeps the distance's derivative of one sign over the pair, holds no such point inside
//! the face, so it is set aside; the first time a body has one set aside, its edges join the
//! search as pieces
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
//! centres less their radii; for a spline edge beside a cylinder, the certified range of its
//! distance from the axis (`contact/cylinder.rs`), exact along the rims of a coped tube, where
//! the others close only as the parts shrink all along it (PF6170); and the gap between the
//! certified ranges along the line of the
//! nearest pair of points found so far, asked when a pair is made and again when it comes up
//! (the pin's `pair_lower` along the witness's `axis`). The bracket's lower end is the least
//! lower bound still on the heap.
//!
//! **Upper bounds** are witnessed: from a cell's centre inside its face (or a piece's
//! middle), the point is projected onto the other part and back, three times each way (on
//! a NURBS or procedural face, or a NURBS edge, by Newton from the part's middle alone: any
//! points of the boundaries bound the gap above, so the witness needs no certified foot). A
//! foot outside its face is replaced by the nearest point of the face's edges and
//! vertices, so every point kept is a point of the boundary; the distance between the two
//! is rounded up. Alternating projections crawl where the boundaries are tangent, so when
//! a move is nearly as long as the one before it, or the moves shrink by a growing ratio
//! (slower than linear), a line search along it (doubling, then a golden section) takes
//! the step instead. A witness is passed over where the last ones
//! between the same two faces or edges gained nothing (`Turns`).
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
use std::cell::OnceCell;
use std::collections::{BTreeMap, BinaryHeap};

use scx_brep::{
    Brep, Edge, EdgeId, EdgeShape, Entity, Face, FaceId, FaceNode, Region, Use, UseGeom, UvSide,
};
use scx_curve::{Circle, Curve};
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::cert::{Claim, Decision, DecisionSite, MarkSampled, Proofs, Site};
use scx_num::certified::boxes_apart;
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::NurbsSurface;
use scx_surface::{Aim, Bracket, Definition, Motion, RadialLaw, Short, Surface};

use crate::classify::classify_point;
use crate::error::{BodyqDefect, BodyqError, BodyqRefusal};
use crate::geom::{coincidence, edge_foot, face_foot};
use crate::reads::{class_material, outward_normal};

mod cylinder;
mod planar;
mod probe;
mod profile;
mod sampled;

pub use probe::{CurveGap, CurveWitness, curve_contact};

/// The points spread over a NURBS edge's interval whose nearest starts the witness's Newton
/// onto the edge when no piece of it gives a start ([`onto_edge`]).
const EDGE_STARTS: usize = 8;

/// Projections each way from a cell centre in a witness search.
const PROJECTIONS: usize = 3;

/// A start that moves more than this fraction of its last move is converging slowly: a
/// line search follows (see [`witness`]).
const SLOW: f64 = 0.9;

/// The doublings, and the golden section steps, of a witness's line search.
const LINE_STEPS: usize = 40;

/// The golden section's ratio, `(sqrt 5 - 1) / 2`.
const GOLD: f64 = 0.618_033_988_749_894_9;

/// The share of the bracket a witness must take off to count as a gain ([`Turns`]).
const GAIN: f64 = 1.0 / 64.0;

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
    let (rims_a, rims_b) = (|| rims(a, None), || rims(b, None));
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
    let (rims_a, rims_b) = (|| rims(a, Some(faces_a)), || rims(b, Some(faces_b)));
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

/// A place where two bodies come near, as the caller's own sampling found it (the nearest
/// triangles of the two bodies' display meshes, as SolidCraft's distance finds them): a point
/// near a face of each body. The seeds of [`faces_nearest`]'s sampled arm.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct NearSeed {
    /// The face of the first body and the point near it.
    pub a: (FaceId, Point3),
    /// The face of the second body and the point near it.
    pub b: (FaceId, Point3),
}

/// The seeds of [`faces_nearest`]: the pairs, and how far each body's sampling may lie from
/// its faces (its mesh's chord, mm), which sets the reach within which a face's edges are
/// tried beside it.
#[derive(Debug, Clone, Copy)]
pub struct Seeds<'s> {
    /// The pairs, in any order; repeats of a face pair are read as one, its nearest.
    pub pairs: &'s [NearSeed],
    /// Each body's chord: the first's, then the second's.
    pub chord: [f64; 2],
}

/// How near the faces `faces_a` of `a` come to the faces `faces_b` of `b`, under `proofs`:
/// a decision site, `DecisionSite::SeededNearest` (row PF4730). Under [`Proofs::Prove`] and
/// [`Proofs::Defer`], [`faces_contact`]'s certified search (`seeds` unread). Under
/// [`Proofs::Sample`], SolidCraft's own route (`kernel-solidcore::distance::
/// body_distance_from_mesh`, the pin's app adapter): from each of the 128 nearest seeded face
/// pairs, the face and its edges near the seed on each side, each pair of those settled by
/// alternating projections and, where the two may lie side by side, faced from their axes and
/// centres (row PF6542); the nearest such pair whose face points lie on their faces is the
/// witness. Its bracket is `[0, d]` with `d` the witness's distance rounded up: a true
/// upper bound, nothing proved below it; the decision's mark says the minimum was sampled. No
/// pair settling gives `[0, inf]` and no witness (the caller keeps its own sampled answer, as
/// the pin's adapter keeps the meshes').
///
/// # Errors
///
/// As [`faces_contact`] under its Prove arm. Under the sampled arm,
/// [`ContactError::Short`] with the best pair settled so far when the budget runs out or
/// `stop` is set, and [`ContactError::Query`] for a face or edge the projections cannot read.
#[allow(clippy::too_many_arguments)]
pub fn faces_nearest(
    a: &Brep,
    faces_a: &[FaceId],
    b: &Brep,
    faces_b: &[FaceId],
    seeds: &Seeds<'_>,
    aim: Aim,
    proofs: Proofs,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Decision<BoundaryGap>, ContactError> {
    let how = sampled::Search::Whole;
    nearest_by(
        a,
        faces_a,
        b,
        faces_b,
        seeds,
        aim,
        (proofs, how),
        budget,
        stop,
    )
}

/// [`faces_nearest`]'s sampled arm by its projection rounds alone, without the pairs the
/// features face each other at: the control its tests compare the whole search with, on the
/// same input (as the pin's `Search::RoundsOnly`); under Prove, the certified search. No
/// operation calls it.
///
/// # Errors
///
/// As [`faces_nearest`].
#[doc(hidden)]
#[allow(clippy::too_many_arguments)]
pub fn faces_nearest_by_rounds(
    a: &Brep,
    faces_a: &[FaceId],
    b: &Brep,
    faces_b: &[FaceId],
    seeds: &Seeds<'_>,
    proofs: Proofs,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Decision<BoundaryGap>, ContactError> {
    let by = (proofs, sampled::Search::RoundsOnly);
    let aim = Aim::Against(0.0);
    nearest_by(a, faces_a, b, faces_b, seeds, aim, by, budget, stop)
}

/// The one fork of `DecisionSite::SeededNearest`; `how` is read by its sampled arm.
#[allow(clippy::too_many_arguments)]
fn nearest_by(
    a: &Brep,
    faces_a: &[FaceId],
    b: &Brep,
    faces_b: &[FaceId],
    seeds: &Seeds<'_>,
    aim: Aim,
    (proofs, how): (Proofs, sampled::Search),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Decision<BoundaryGap>, ContactError> {
    proofs.fork_decision(
        DecisionSite::SeededNearest,
        budget,
        (a, faces_a, b, faces_b, seeds),
        |budget, (a, fa, b, fb, _)| faces_contact(a, fa, b, fb, aim, budget, stop),
        |budget, licence, asked| sampled::nearest(licence, asked, how, budget, stop),
    )
}

/// A sampled arm here refuses only as the Prove arm does (the budget, the stop, a face it
/// cannot read), and nothing is built from its refusal, so the refusal is returned as it is
/// (as scx-curve's `CurveError` returns its own).
impl<R> MarkSampled for ContactError<R> {
    fn sampled(_: Site, inner: Self) -> Self {
        inner
    }

    fn unmark(self) -> Result<(Site, Self), Self> {
        Err(self)
    }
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
    let (mut sides_a, mut sides_b) = (Sides::default(), Sides::default());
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
        let (part, body, sides) = if split_a {
            (&pa, a, &mut sides_a)
        } else {
            (&pb, b, &mut sides_b)
        };
        for kid in split(part, Some(body), budget, sides)?.unwrap_or_default() {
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
        Aim::Decide { allowance, width } | Aim::Bound { allowance, width } => {
            allowance.is_finite() && allowance >= 0.0 && width.is_finite() && width > 0.0
        }
    };
    if ok {
        Ok(())
    } else {
        Err(BodyqError::Refused(BodyqRefusal::Tolerance))
    }
}

/// Whether `br` meets `aim` ([`Aim::met`]).
fn met(aim: Aim, br: &Bracket) -> bool {
    aim.met(*br)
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
    let mut sides = Sides::default();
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
            if let Some(c) = face_cell(face, face.bounding_box(), &mut sides)? {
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
            && let Some(c) = face_cell(face, None, &mut sides)?
        {
            out.push(Part::Cell(c));
        }
    }
    Ok(out)
}

/// The edges of `body` (of the listed faces only, given a list) as whole pieces: the
/// parts that stand for the faces' boundaries once a cell has been set aside for them (see
/// [`no_inner_least`]). `None` where one has no box ([`whole_edge`]): without it they do not cover
/// the boundary, so no cell may be set aside for them.
fn rims<'a>(body: &'a Brep, list: Option<&[FaceId]>) -> Option<Vec<Part<'a>>> {
    let mut edges: Vec<Edge<'a>> = match list {
        Some(list) => list
            .iter()
            .filter_map(|&id| body.face(id))
            .flat_map(|f| f.uses().map(Use::edge))
            .collect(),
        None => body.edges().collect(),
    };
    edges.sort_by_key(|e| e.id());
    edges.dedup_by_key(|e| e.id());
    edges
        .into_iter()
        .map(|edge| whole_edge(edge).map(Part::Piece))
        .collect()
}

/// The piece of the whole of `edge`; `None` as [`piece`].
fn whole_edge(edge: Edge<'_>) -> Option<Piece<'_>> {
    let span = match edge.shape() {
        EdgeShape::Curve { curve, interval } => Some((curve, interval.min(), interval.max())),
        EdgeShape::Collapsed => None,
    };
    piece(Of::Edge(edge), span)
}

/// The piece of `of` over `span`, its box enclosed by the curve's interval form (a
/// circle's by [`arc_box`] too, the narrower of the two); `None` when it is not finite, or
/// for a probe with no span.
fn piece<'a>(of: Of<'a>, span: Option<(&'a Curve, f64, f64)>) -> Option<Piece<'a>> {
    let p = match (span, of) {
        (Some((c @ Curve::Circle(k), t0, t1)), _) => {
            let p = c.point_over(Ivl::new(t0, t1));
            let a = arc_box(k, t0, t1);
            let meet = |x: Ivl, y: Ivl| Ivl::new(x.lo.max(y.lo), x.hi.min(y.hi));
            Point3::new(meet(p.x, a.x), meet(p.y, a.y), meet(p.z, a.z))
        }
        (Some((c, t0, t1)), _) => c.point_over(Ivl::new(t0, t1)),
        (None, Of::Edge(edge)) => {
            let (bx, _) = collapsed(edge)?;
            return Some(Piece { of, span, bx });
        }
        (None, Of::Probe(..)) => return None,
    };
    if !(p.x.is_finite() && p.y.is_finite() && p.z.is_finite()) {
        return None;
    }
    let bx = Extent3d::from_bounds(p.x.lo, p.y.lo, p.z.lo, p.x.hi, p.y.hi, p.z.hi)?;
    Some(Piece { of, span, bx })
}

/// A certified box of circle `k` over angles `t0..t1`, each coordinate exact to rounding.
/// A coordinate is `o + a cos t + b sin t = o + A cos(t - phi)` with `A = hypot(a, b)`: over
/// the range it reaches its ends' values, and `o + A` (`o - A`) only where `phi` (`phi +
/// pi`) falls in it, give or take a turn. The interval form of the circle evaluates `cos`
/// and `sin` apart, so in a frame turned off the coordinate axes its box is up to `sqrt 2`
/// times too wide (row PF4304: a post's cap edge, radius 10, boxed to 13.9 about its
/// axis, which kept a coil's band from closing on it). An extreme is taken whenever its
/// angle may be in the range, to well past rounding, so the box only ever widens.
fn arc_box(k: &Circle, t0: f64, t1: f64) -> Point3<Ivl> {
    let f = k.frame();
    let r = Ivl::from(k.radius().mm());
    let s = k.sense().sign();
    let ends = [Ivl::from(t0), Ivl::from(t1)].map(|t| k.point_over(t));
    let (x, y, o) = (f.x().as_vec(), f.y().as_vec(), f.origin());
    let coord = |xi: f64, yi: f64, oi: f64, e0: Ivl, e1: Ivl| {
        let (a, b) = (r * Ivl::from(xi), r * Ivl::from(s * yi));
        let amp = (a * a + b * b).sqrt();
        let [top, bottom] = peaks([xi, s * yi], [t0, t1]);
        let mut v = e0.hull(e1);
        if top {
            v = v.hull(Ivl::from(oi) + amp);
        }
        if bottom {
            v = v.hull(Ivl::from(oi) - amp);
        }
        v
    };
    Point3::new(
        coord(x.x, y.x, o.x, ends[0].x, ends[1].x),
        coord(x.y, y.y, o.y, ends[0].y, ends[1].y),
        coord(x.z, y.z, o.z, ends[0].z, ends[1].z),
    )
}

/// Whether `a cos t + b sin t` may reach its greatest, and its least, over `t0..t1`: whether the
/// angle of either falls in it, to well past rounding.
fn peaks([a, b]: [f64; 2], [t0, t1]: [f64; 2]) -> [bool; 2] {
    let phi = scx_num::fmath::atan2(b, a);
    // whether `at + 2 k pi` may lie in `t0..t1` for some whole `k`
    let slack = 1e-9 * (1.0 + t0.abs().max(t1.abs()));
    [phi, phi + core::f64::consts::PI].map(|at| {
        let k = ((t0 - slack - at) / core::f64::consts::TAU).ceil();
        at + k * core::f64::consts::TAU <= t1 + slack
    })
}

/// The cell of `face`'s whole uv box, its box cut to `hint` (the face's own box); `None`
/// when the face's boundary proves the box holds none of it.
fn face_cell<'a>(
    face: Face<'a>,
    hint: Option<Extent3d>,
    sides: &mut Sides<'a>,
) -> Result<Option<Cell<'a>>, BodyqError> {
    let uv = face
        .uv_box()
        .ok_or_else(|| BodyqError::Defect(BodyqDefect::NoUvBox { face: face.id() }))?;
    Ok(cell(face, uv, None, hint, sides)?.flatten())
}

/// Each face's [`Face::cell_sides`], kept for the whole search: a quadtree's cells near one
/// point halve the same trim pieces down the same ranges, so the pcurves' enclosures one
/// cell works out serve the next (scx's counterpart of the pin's trim boxes, made once a
/// face, `query::contact::trim_boxes`). The answers are [`Face::side_of_cell`]'s, bit for bit.
///
/// And each plane face's [`rim_box`], for the cells near its boundary.
#[derive(Default)]
struct Sides<'a>(
    BTreeMap<FaceId, scx_brep::CellSides<'a>>,
    BTreeMap<FaceId, Option<Extent3d>>,
);

/// Each edge's [`ends`], worked out once a search for one body: every projection onto a face
/// that falls outside it asks its edges' ends, and a collapsed edge's are read from the boxes of
/// its uses.
#[derive(Default)]
struct Ends(BTreeMap<EdgeId, [Option<Spot>; 2]>);

impl Ends {
    /// [`ends`] of `edge`.
    fn of(&mut self, edge: Edge<'_>) -> [Option<Spot>; 2] {
        *self.0.entry(edge.id()).or_insert_with(|| ends(edge))
    }
}

impl<'a> Sides<'a> {
    /// [`Face::side_of_cell`] of `uv`.
    fn of(&mut self, face: Face<'a>, uv: Extent2d) -> Option<UvSide> {
        self.0
            .entry(face.id())
            .or_insert_with(|| face.cell_sides())
            .side_of(uv)
    }

    /// The box `bx` of a cell near the boundary of `face`, cut to the face's [`rim_box`].
    fn cut(&mut self, face: Face<'a>, bx: Extent3d) -> Extent3d {
        let rim = *self.1.entry(face.id()).or_insert_with(|| rim_box(face));
        // (a cell that misses the box holds no point of the face: it is kept as it is)
        rim.and_then(|r| bx.intersect(r)).unwrap_or(bx)
    }
}

/// A box of a plane face, which lies in the hull of its trims: its edges' boxes, grown by how far
/// the trims may stand off them ([`trims_gap`]). `None` for another surface, an edge with no box, or
/// where that is not proved. A cell astride a round rim reaches past it, and its
/// box with it: a disc's cells reach past a plane the disc hangs just under, where `u` and `v`
/// do not lie along the plane (row PF6524).
fn rim_box(face: Face<'_>) -> Option<Extent3d> {
    let Surface::Plane(_) = face.surface() else {
        return None;
    };
    let off = trims_gap(face)?;
    let mut all: Option<Extent3d> = None;
    for u in face.uses() {
        let bx = whole_edge(u.edge())?.bx;
        all = Some(all.map_or(bx, |a| a.union(bx)));
    }
    let all = all?;
    let (lo, hi, pad) = (all.min(), all.max(), off + ROUND * scale(&all));
    Extent3d::from_bounds(
        lo.x - pad,
        lo.y - pad,
        lo.z - pad,
        hi.x + pad,
        hi.y + pad,
        hi.z + pad,
    )
}

/// The cell of `face` over `uv` (`parent` its parent cell's side): `Ok(None)` when its
/// face proves it empty or its box misses `hint`, wrapped so a caller tells "empty" from
/// "made". Surfaces with no box over a bounded uv box are a defect.
#[allow(clippy::option_option)]
fn cell<'a>(
    face: Face<'a>,
    uv: Extent2d,
    parent: Option<UvSide>,
    hint: Option<Extent3d>,
    sides: &mut Sides<'a>,
) -> Result<Option<Option<Cell<'a>>>, BodyqError> {
    let side = match parent {
        Some(UvSide::Inside) => UvSide::Inside,
        _ => sides.of(face, uv).unwrap_or(UvSide::Near),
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
    let bx = if side == UvSide::Near && parent.is_some() {
        sides.cut(face, bx)
    } else {
        bx
    };
    Ok(Some(Some(Cell { face, uv, bx, side })))
}

/// The quarters of `c` (halves when one direction cannot be cut in floating point), each
/// made with [`cell`]; `None` when neither direction can be cut, or a quarter has no uv box.
fn quarters<'a>(
    c: &Cell<'a>,
    budget: &mut Budget,
    sides: &mut Sides<'a>,
) -> Result<Option<Vec<Cell<'a>>>, BodyqError> {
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
                return Ok(None);
            };
            if let Some(Some(q)) = cell(c.face, uv, Some(c.side), None, sides)? {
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

/// The boxes' distance, rounded down and never past the largest or below the least number:
/// the pin's `pair_lower` reads `boxes_apart` (#32523).
fn box_gap(a: &Extent3d, b: &Extent3d) -> f64 {
    boxes_apart(a, b) - ROUND * (scale(a) + scale(b))
}

/// A proved lower bound on the distance between a point of `a` and one of `b`.
/// The most of the boxes' distance ([`boxes_apart`]), the parts' ranges along the line between
/// the boxes' middles, [`level_gap`], [`round_gap`] and the profiles about a shared axis
/// ([`profile::profile_gap`]).
fn lower(a: &Part<'_>, b: &Part<'_>) -> f64 {
    let (ba, bb) = (a.bx(), b.bx());
    let round = ROUND * (scale(&ba) + scale(&bb));
    let mut lo = box_gap(&ba, &bb);
    if let Some(g) = (bb.mid() - ba.mid())
        .normalized()
        .and_then(|n| along_gap(a, b, n.as_vec()))
    {
        lo = lo.max(g);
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
    // perf: two band bounds a pair, each a few box reads (a plane cell's also reads its
    // face's edge pieces); `band_gap` is `None` at once for parts on no turning face
    // (row PF4304)
    let bands = [(a, b), (b, a)].map(|(r, x)| band_gap(r, x));
    for g in rounds
        .into_iter()
        .chain(bands)
        .chain([profile::profile_gap(a, &ba, b, &bb)])
        .flatten()
    {
        lo = lo.max(g * (1.0 - ROUND) - round);
    }
    lo.max(0.0)
}

/// How far apart `a` and `b` are proved along `n`: the gap between their certified ranges.
fn along_gap(a: &Part<'_>, b: &Part<'_>, n: Vec3) -> Option<f64> {
    Some(apart_along(range(a, n)?, range(b, n)?, n))
}

/// How far apart two sets are whose ranges along `n` are `ra` and `rb`, whichever is further
/// along it. Negative where the ranges overlap.
fn apart_along(ra: Ivl, rb: Ivl, n: Vec3) -> f64 {
    let g = (rb.lo - ra.hi - ROUND * (rb.lo.abs() + ra.hi.abs()))
        .max(ra.lo - rb.hi - ROUND * (ra.lo.abs() + rb.hi.abs()));
    g / (n.length() * (1.0 + ROUND)) * (1.0 - ROUND)
}

/// How far apart `a` and `b` are proved square to either of them at its middle: along a cell's
/// normal there, and along the line between the boxes' middles less its part along a piece's
/// tangent. Two parts beside each other across a narrow gap, but not face to face, overlap along
/// the line between their middles, which runs mostly along them; square to them each one's range
/// closes in second order. Zero where neither has such a direction.
fn square_gap(a: &Part<'_>, b: &Part<'_>) -> f64 {
    let d = b.bx().mid() - a.bx().mid();
    let square = |p: &Part<'_>| match p {
        Part::Node(_) => None,
        Part::Cell(c) => c.face.surface().normal(c.uv.mid(), [Approach::Above; 2]),
        Part::Piece(e) => {
            let (c, t0, t1) = e.span?;
            let [t] = c.jet::<1>(0.5 * (t0 + t1), Approach::Above).d;
            let t = t.normalized()?.as_vec();
            (d - t * d.dot(t)).normalized()
        }
    };
    [a, b]
        .into_iter()
        .filter_map(|p| along_gap(a, b, square(p)?.as_vec()))
        .fold(0.0, f64::max)
}

/// The line through the nearest pair found so far (the pin's `axis` of `pair_lower`), and how
/// far each face reaches along it ([`face_reach`]), worked out once a face while the pair
/// stands.
#[derive(Default)]
struct Axis {
    pair: Option<[Point3; 2]>,
    along: Option<Vec3>,
    reach: [BTreeMap<FaceId, Option<Ivl>>; 2],
}

impl Axis {
    /// The axis of `best`: the one held where its pair is.
    fn follow(&mut self, best: &Best) {
        let pair = best.witness.map(|w| w.map(|s| s.point));
        if pair != self.pair {
            let along = pair.and_then(|[p, q]| (q - p).normalized());
            *self = Self {
                pair,
                along: along.map(UnitVec3::as_vec),
                reach: Default::default(),
            };
        }
    }

    /// The gap of `a` and `b` along the axis: between surfaces that nearly touch, the boxes'
    /// middles lie across it until the cells are as small as the gap, where along it their
    /// ranges part in second order. A cell's range is met with its face's where `whole`: two
    /// caps whose rims face each other across a strip part there at once, where the cells
    /// astride the rims reach past them. `None` before a pair is found, or for one of no
    /// length.
    fn gap(&mut self, a: &Part<'_>, b: &Part<'_>, whole: bool) -> Option<f64> {
        let n = self.along?;
        let [of_a, of_b] = &mut self.reach;
        let met = |x: &Part<'_>, kept: &mut BTreeMap<FaceId, Option<Ivl>>| {
            let r = range(x, n)?;
            let Part::Cell(c) = x else { return Some(r) };
            if !whole {
                return Some(r);
            }
            let reach = *kept
                .entry(c.face.id())
                .or_insert_with(|| face_reach(c.face, n));
            // (a cell's range that misses its face's holds no point of the face: it is kept)
            Some(match reach.map(|f| (r.lo.max(f.lo), r.hi.min(f.hi))) {
                Some((lo, hi)) if lo <= hi => Ivl::new(lo, hi),
                _ => r,
            })
        };
        let (ra, rb) = (met(a, of_a)?, met(b, of_b)?);
        Some(apart_along(ra, rb, n))
    }
}

/// A certified range of `n . p` over the whole of `face`, its trim read, for the unit `n`:
/// `None` for a kind whose reach is not known from its edges. On a plane, cylinder or cone a
/// ruling runs through every point to the face's edges, or to the apex, with `n . p` linear
/// along it, so the most and the least are on them. On a sphere they are there too, or at the
/// two points where `n` is normal, taken in unless proved outside the face. The edges stand for
/// the trims to within [`trims_gap`]; `None` where that is not proved.
fn face_reach(face: Face<'_>, n: Vec3) -> Option<Ivl> {
    let off = trims_gap(face)?;
    let mut all: Option<Ivl> = None;
    for u in face.uses() {
        let r = range(&Part::Piece(whole_edge(u.edge())?), n)?;
        all = Some(all.map_or(r, |x| x.hull(r)));
    }
    let mut all = all?;
    match face.surface() {
        Surface::Plane(_) | Surface::Cylinder(_) | Surface::Cone(_) => {}
        Surface::Sphere(s) => {
            let (o, r) = (s.frame().origin(), s.radius().mm());
            for way in [r, -r] {
                let foot =
                    face_foot(face, o + n * way, &mut Budget::unlimited(), &Stop::new()).ok()?;
                if foot.side != Some(UvSide::Outside) {
                    all = all.hull(Ivl::from(n.dot(o.to_vec()) + way));
                }
            }
        }
        _ => return None,
    }
    let pad = off + ROUND * (all.lo.abs() + all.hi.abs());
    let all = Ivl::new(all.lo - pad, all.hi + pad);
    all.is_finite().then_some(all)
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

/// A lower bound on the gap from a part `r` that keeps its distance from an axis within a
/// band ([`band`]) to any part `x`, inside the band or outside it. The map `p -> (rho, z)`
/// to the distance from the axis and the height along it is 1-Lipschitz, so the two parts
/// are at least as far apart as their images: the band against `x`'s box's least and
/// greatest distance from the axis ([`axis_reach`]), and the heights of the two boxes. This
/// closes a coil about a post inside it, or a post inside a tube, where the boxes of a
/// turning face stay wide until its cells are small (row PF4304: a coil's inner wall 0.8
/// off a post took 1.7M units cut finer). `None` where `r` keeps no band.
fn band_gap(r: &Part<'_>, x: &Part<'_>) -> Option<f64> {
    let (o, d, r0, r1) = band(r)?;
    let (rb, xb) = (r.bx(), x.bx());
    let (m0, m1) = part_reach(x, &xb, o, d)?;
    let across = (r0 - m1).max(m0 - r1).max(0.0);
    let [za0, za1] = rb.span_along(o, d);
    let [zx0, zx1] = xb.span_along(o, d);
    let along = (zx0 - za1).max(za0 - zx1).max(0.0);
    let slack = 4.0 * ROUND * (scale(&xb) + scale(&rb) + o.to_vec().max_dimension().abs() + r1);
    Some(scx_num::fmath::hypot(across, along) - slack)
}

/// The least and greatest distance from the line through `o` along the unit `d` of a point
/// of part `x` in box `xb`: its box's ([`axis_reach`]), narrowed by `x`'s own band about its
/// own axis ([`band`]) moved onto this one ([`axis_spread`]: exact for one axis, as a coil
/// about a post), for a piece of a NURBS edge by its curve's certified range of distances
/// ([`cylinder::curve_radii`]: tight on a rim cut by a cylinder about this axis, which no
/// box of it is, PF6170), and for a plane cell by its face's edges (the distance from a line is
/// convex, so over a plane face it is greatest on the face's boundary: its trims, each within
/// its use's [`proved_gap`] of the edge; not narrowed where a use has none).
fn part_reach(x: &Part<'_>, xb: &Extent3d, o: Point3, d: Vec3) -> Option<(f64, f64)> {
    let (mut m0, mut m1) = axis_reach(xb, o, d)?;
    if let Some((ox, dx, s0, s1)) = band(x) {
        let e = axis_spread(xb, ox, dx, o, d);
        m0 = m0.max(s0 - e);
        m1 = m1.min(s1 + e);
    }
    if let Part::Piece(e) = x
        && let Some((s0, s1)) = cylinder::curve_radii(e, xb, o, d)
    {
        m0 = m0.max(s0);
        m1 = m1.min(s1);
    }
    if let Part::Cell(c) = x
        && let Surface::Plane(_) = c.face.surface()
    {
        let mut rim = 0.0_f64;
        for u in c.face.uses() {
            let (Some(off), Some(e)) = (proved_gap(u), whole_edge(u.edge())) else {
                return Some((m0, m1));
            };
            let e = Part::Piece(e);
            let eb = e.bx();
            let mut hi = axis_reach(&eb, o, d)?.1;
            if let Some((ox, dx, _, s1)) = band(&e) {
                hi = hi.min(s1 + axis_spread(&eb, ox, dx, o, d));
            }
            rim = rim.max(hi + off);
        }
        m1 = m1.min(rim);
    }
    Some((m0, m1))
}

/// How far the distance from the line `A` (through `oa` along the unit `da`) and from `B`
/// may differ at a point `q` of box `b`: `d(q, B) - d(q, A)` is at most the distance from
/// `q`'s foot on `A` to `B` and the other way about, each convex along its axis, so
/// greatest at an end of the box's span; the larger of the two. Nought, to rounding, for
/// one line.
fn axis_spread(b: &Extent3d, oa: Point3, da: Vec3, ob: Point3, db: Vec3) -> f64 {
    let spread = |o: Point3, d: Vec3, o2: Point3, d2: Vec3| {
        let [t0, t1] = b.span_along(o, d);
        off_line(o + d * t0, o2, d2).max(off_line(o + d * t1, o2, d2))
    };
    spread(oa, da, ob, db).max(spread(ob, db, oa, da))
}

/// The axis (a point, a unit direction) and the band of distances from it that every point
/// of `part` keeps: a cell's of its face ([`face_band`]), an edge piece's the narrowest of
/// its faces' over their whole uv boxes, each widened by how far the edge
/// may lie off it ([`proved_gap`]; a face it is not proved near is passed over). `None` for a
/// node, a probe, or a part on no such face.
fn band(part: &Part<'_>) -> Option<(Point3, Vec3, f64, f64)> {
    match part {
        Part::Cell(c) => face_band(c.face, c.uv),
        Part::Piece(Piece {
            span: Some((Curve::Circle(k), _, _)),
            ..
        }) => {
            let r = k.radius().mm();
            Some((k.frame().origin(), k.frame().z().as_vec(), r, r))
        }
        Part::Piece(Piece {
            of: Of::Edge(edge), ..
        }) => edge
            .uses()
            .filter_map(|u| {
                let f = u.face();
                let (o, d, r0, r1) = face_band(f, f.uv_box()?)?;
                let off = proved_gap(u)?;
                Some((o, d, (r0 - off).max(0.0), r1 + off))
            })
            .min_by(|a, b| (a.3 - a.2).total_cmp(&(b.3 - b.2))),
        _ => None,
    }
}

/// The most the edge of `u` stands off its image on the face, where that is proved: nothing for
/// a use with no record, which is exact to rounding ([`Use::bound`]). `None` where the record is
/// an estimate, or a mark that states no distance
/// ([`Recorded::stated`](scx_num::cert::Recorded::stated)): neither may narrow a lower bound.
fn proved_gap(u: Use<'_>) -> Option<f64> {
    let Some(b) = u.bound() else {
        return Some(0.0);
    };
    let cert = b.basis.proof()?;
    (cert.claim == Claim::PcurveOnSurface).then(|| b.acc.length().mm().max(cert.bound.mm()))
}

/// The most any trim of `face` stands off its edge: the largest [`proved_gap`] of its uses. `None` where one
/// has none: the edges then say nothing of how far the face reaches.
// perf: a face with an estimate or a mark on its rim keeps its cells' own bounds, so its search may take more
// cells (row PF7606; not measured)
fn trims_gap(face: Face<'_>) -> Option<f64> {
    face.uses()
        .try_fold(0.0_f64, |most, u| Some(most.max(proved_gap(u)?)))
}

/// The axis and the band of distances from it of the points of `face` over `uv`: a
/// cylinder's radius, or a screw sweep's with no radial law, read from the box of its
/// profile over `uv`'s `v` at one `u` (a screw turns about its axis and moves along it, so
/// every `u` keeps the same distances). `None` for other surfaces.
fn face_band(face: Face<'_>, uv: Extent2d) -> Option<(Point3, Vec3, f64, f64)> {
    match face.surface() {
        Surface::Cylinder(s) => {
            let r = s.radius().mm();
            Some((s.frame().origin(), s.frame().z().as_vec(), r, r))
        }
        Surface::Procedural(p) => {
            let Definition::Sweep(w) = p.definition() else {
                return None;
            };
            let Motion::Screw(m) = w.motion() else {
                return None;
            };
            if !m.law().is_none_or(RadialLaw::is_nought) {
                return None;
            }
            let (o, d) = (m.origin(), m.axis().as_vec());
            let u = uv.min().x;
            let at = Extent2d::from_bounds(u, uv.min().y, u, uv.max().y)?;
            let (lo, hi) = axis_reach(&face.surface().box_over(at)?, o, d)?;
            Some((o, d, lo, hi))
        }
        _ => None,
    }
}

/// The least and greatest distance from the line through `o` along the unit `d` of a point
/// of box `b`: the least by interval arithmetic over the box, the greatest at a corner.
/// `None` when not finite.
fn axis_reach(b: &Extent3d, o: Point3, d: Vec3) -> Option<(f64, f64)> {
    let (lo, hi) = (b.min(), b.max());
    let w = [
        Ivl::new(lo.x, hi.x) - Ivl::from(o.x),
        Ivl::new(lo.y, hi.y) - Ivl::from(o.y),
        Ivl::new(lo.z, hi.z) - Ivl::from(o.z),
    ];
    let k = [Ivl::from(d.x), Ivl::from(d.y), Ivl::from(d.z)];
    let cross = [
        w[1] * k[2] - w[2] * k[1],
        w[2] * k[0] - w[0] * k[2],
        w[0] * k[1] - w[1] * k[0],
    ];
    let least = cross.iter().map(|x| x.mig() * x.mig()).sum::<f64>().sqrt();
    let most = b
        .corners()
        .into_iter()
        .map(|p| off_line(p, o, d))
        .fold(0.0_f64, f64::max);
    (least.is_finite() && most.is_finite()).then_some((least, most))
}

/// How [`search`] pushes a pair: onto the heap, or set aside (marked on its side); with a lower
/// bound known for it (its parent's), the nearest pair so far and its axis. The bound it was
/// queued at, `None` where it was dropped or set aside.
type PushFn<'a, 'f> = dyn FnMut(
        &mut BinaryHeap<Pair<'a>>,
        &mut [bool; 2],
        Part<'a>,
        Part<'a>,
        f64,
        &Best,
        &mut Axis,
    ) -> Option<f64>
    + 'f;

/// Whether no point of cell `c` inside its face can be nearest to a point in `other`: the
/// derivative of `|S(u, v) - q|^2` along `u` or `v`, `2 (S - q) . S_u` (or `S_v`), or along the
/// one mix of the two that faces the other box, keeps one sign over the cell and the box
/// ([`Surface::along`] encloses the partials; at a least inside the face the derivative vanishes
/// every way at once, so any one mix of fixed weights will do: a disc hanging under a plane has
/// `u` and `v` turned any way about its axis, row PF6524). The least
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
    if sign(g(du)) || sign(g(dv)) {
        return true;
    }
    // the way from the other box to this one, along the axes they are apart on
    let off = d.map(|x| if x.mig() > 0.0 { x.mid() } else { 0.0 });
    if off == [0.0; 3] {
        return false;
    }
    let off = Vec3::new(off[0], off[1], off[2]);
    let part = |w: [Ivl; 3]| {
        let w = Vec3::new(w[0].mid(), w[1].mid(), w[2].mid());
        let k = off.dot(w) / w.dot(w);
        Ivl::from(if k.is_finite() { k } else { 0.0 })
    };
    let (a, b) = (part(du), part(dv));
    let mix = |u: Ivl, v: Ivl| a * u + b * v;
    sign(g([mix(x.du, x.dv), mix(y.du, y.dv), mix(z.du, z.dv)]))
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

/// A point of `face` near `p` this method finds: the surface's foot when it lies inside
/// the face, else the nearest point of the face's edges and vertices; `None` for a foot
/// outside a face with no edges. On a NURBS or procedural surface the foot is Newton's from
/// `start` (the cell's middle) alone, [`Surface::point_near`], not the certified global
/// search: a witness needs only points of the boundary, whose distance bounds the gap above
/// whichever they are, and the global search was nearly all of a tilted coil's contact (row
/// PF4304: 12 000 units a pair). The bracket's lower end does not read the foot. Other kinds
/// take their closed form foot, [`face_foot`].
fn onto(
    face: Face<'_>,
    p: Point3,
    start: Point2,
    ends: &mut Ends,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Spot>, BodyqError> {
    let inside = if let Surface::Nurbs(_) | Surface::Procedural(_) = face.surface() {
        budget.charge(1)?;
        face.surface()
            .point_near(p, start, budget, stop)
            .map_err(|e| BodyqError::of_surface(e, face.id()))?
            .filter(|&uv| face.contains_uv(uv) == Some(UvSide::Inside))
            .map(|uv| face.surface().point(uv))
    } else {
        let f = face_foot(face, p, budget, stop)?;
        (f.side == Some(UvSide::Inside)).then_some(f.point)
    };
    if let Some(q) = inside {
        return Ok(Some(Spot::body(Entity::Face(face.id()), q)));
    }
    let mut best: Option<(f64, Spot)> = None;
    for u in face.uses() {
        // an edge whose box is farther than a point already found holds no nearer one
        if let (Some((d, _)), Some(b)) = (best, u.edge().bounding_box())
            && b.min_distance_to_point(p) > d
        {
            continue;
        }
        let Some(foot) = onto_edge(u.edge(), p, None, ends, budget, stop)? else {
            continue;
        };
        let d = foot.point.distance(p);
        if best.is_none_or(|(e, _)| d < e) {
            best = Some((d, foot));
        }
    }
    Ok(best.map(|(_, foot)| foot))
}

/// The nearest point of `edge` to `p` this method finds: its curve's foot inside its
/// interval, else the nearer end ([`ends`]); `None` for a collapsed edge with no one place. On a NURBS curve of degree 2 or more the foot is
/// Newton's from `start` (a piece's middle), or from the nearest of [`EDGE_STARTS`] points
/// spread over the interval, alone ([`Curve::point_near`]), not the certified search: as on
/// a face ([`onto`]), a witness needs only points of the boundary (row PF4304).
fn onto_edge(
    edge: Edge<'_>,
    p: Point3,
    start: Option<f64>,
    ends: &mut Ends,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Spot>, BodyqError> {
    Ok(onto_edge_at(edge, p, start, ends, budget, stop)?.map(|(spot, _)| spot))
}

/// [`onto_edge`] with the curve parameter of the point where it is the curve's foot (`None`
/// where it is an end vertex): the start of the next call along a settle.
fn onto_edge_at(
    edge: Edge<'_>,
    p: Point3,
    start: Option<f64>,
    ends: &mut Ends,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Spot, Option<f64>)>, BodyqError> {
    let near = match edge.shape() {
        EdgeShape::Curve {
            curve: curve @ Curve::Nurbs(n),
            interval,
        } if n.degree() > 1 => Some((curve, interval)),
        _ => None,
    };
    let foot = if let Some((curve, interval)) = near {
        budget.charge(1)?;
        let (t0, t1) = (interval.min(), interval.max());
        let start = start.unwrap_or_else(|| {
            let at = |k: usize| t0 + (t1 - t0) * (k as f64 + 0.5) / EDGE_STARTS as f64;
            (0..EDGE_STARTS)
                .map(at)
                .min_by(|&a, &b| {
                    curve
                        .point(a)
                        .distance(p)
                        .total_cmp(&curve.point(b).distance(p))
                })
                .unwrap_or(0.5 * (t0 + t1))
        });
        curve
            .point_near(p, interval, start, budget, stop)
            .map_err(|e| match e {
                scx_curve::CurveError::Exhausted(x) => BodyqError::of_budget(x),
                scx_curve::CurveError::Stopped => BodyqError::Cancelled,
                _ => BodyqError::Unsupported(crate::error::BodyqUnsupported::Nurbs {
                    at: Entity::Edge(edge.id()),
                }),
            })?
            .map(|t| {
                let q = curve.point(t);
                (q.distance(p), q, t)
            })
    } else {
        edge_foot(edge, p, budget, stop)?.map(|(t, q, d)| (d, q, t))
    };
    let mut best = foot.map(|(d, q, t)| (d, Spot::body(Entity::Edge(edge.id()), q), Some(t)));
    for spot in ends.of(edge).into_iter().flatten() {
        let d = spot.point.distance(p);
        if best.is_none_or(|(e, _, _)| d < e) {
            best = Some((d, spot, None));
        }
    }
    Ok(best.map(|(_, foot, t)| (foot, t)))
}

/// Where the collapsed `edge` stands on its faces: a certified box of the points its uses' uv
/// have on their surfaces, and that point, `None` where two uses put it
/// apart; `None` for a vertex not finite. It is the vertex's
/// point where the uses reach it to rounding (a whole ball's pole, a corner at a pole, an apex);
/// where a rim stops short of the pole, the edge only closes the loop at the rim's end, and the
/// vertex stored at the pole is no point of the face (row PF6524: a cap's rim a zone from the
/// pole). A use with no box is taken to reach its vertex.
fn collapsed(edge: Edge<'_>) -> Option<(Extent3d, Option<Point3>)> {
    let v = edge.start().point();
    let here = Extent3d::from_point(v)?;
    let mut all: Option<Extent3d> = None;
    let mut at: Option<Point3> = None;
    let mut one = true;
    for u in edge.uses() {
        let (uv, on) = match u.geom() {
            UseGeom::Point(p) => (Extent2d::from_bounds(p.x, p.y, p.x, p.y), *p),
            UseGeom::Pcurve { curve, interval } => {
                let b = curve.point_over(Ivl::new(interval.min(), interval.max()));
                (
                    Extent2d::from_bounds(b.x.lo, b.y.lo, b.x.hi, b.y.hi),
                    curve.point(interval.min()),
                )
            }
        };
        let s = u.face().surface();
        let bx = uv.and_then(|uv| s.box_over(uv)).unwrap_or(here);
        let q = s.point(on);
        let near = 64.0 * ROUND * (1.0 + scale(&bx));
        let (bx, q) = if v.distance(q) <= near && (bx.max() - bx.min()).length() <= near {
            (here, v)
        } else {
            (bx, q)
        };
        one &= at.is_none_or(|p| p.distance(q) <= near);
        at = at.or(Some(q));
        all = Some(all.map_or(bx, |x| x.union(bx)));
    }
    Some(match all {
        Some(bx) => (bx, at.filter(|_| one)),
        None => (here, Some(v)),
    })
}

/// The ends of `edge` as points of its faces: where its curve ends, which is its vertex's point
/// to rounding or, where the vertex is stored a reach from the curve, not the vertex's; a
/// collapsed edge's one point ([`collapsed`]), none where its uses put it apart.
fn ends(edge: Edge<'_>) -> [Option<Spot>; 2] {
    let spot = |v: scx_brep::Vertex<'_>, q: Point3| {
        let held = v.point().distance(q) <= ROUND * v.point().to_vec().max_dimension();
        Spot::body(Entity::Vertex(v.id()), if held { v.point() } else { q })
    };
    let (start, end) = (edge.start(), edge.end());
    match edge.shape() {
        EdgeShape::Curve { curve, interval } => [
            Some(spot(start, curve.point(interval.min()))),
            Some(spot(end, curve.point(interval.max()))),
        ],
        EdgeShape::Collapsed => [
            collapsed(edge).and_then(|(_, q)| q).map(|q| spot(start, q)),
            None,
        ],
    }
}

/// The nearest point of the face, edge or probe curve a cell or piece is of, as [`onto`],
/// [`onto_edge`] and [`probe::onto_probe`] find it.
fn onto_part(
    part: &Part<'_>,
    p: Point3,
    ends: &mut Ends,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Spot>, BodyqError> {
    match part {
        Part::Node(_) => Ok(None),
        Part::Cell(c) => onto(c.face, p, c.uv.mid(), ends, budget, stop),
        Part::Piece(Piece {
            of: Of::Edge(edge),
            span,
            ..
        }) => onto_edge(
            *edge,
            p,
            span.map(|(_, t0, t1)| 0.5 * (t0 + t1)),
            ends,
            budget,
            stop,
        ),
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
    [ends_a, ends_b]: &mut [Ends; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), BodyqError> {
    let start = |p: &Part<'_>, ends: &mut Ends| match p {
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
            (None, Of::Edge(edge)) => {
                let [at, _] = ends.of(edge);
                at
            }
            (None, Of::Probe(..)) => None,
        },
        Part::Node(_) => None,
    };
    // the nearest pair found before this witness ran
    let before = best.upper;
    let (here, from_a) = match (start(pa, ends_a), start(pb, ends_b)) {
        (Some(s), _) => (s, true),
        (None, Some(s)) => (s, false),
        (None, None) => return Ok(()),
    };
    // (the part projected onto from the start's side, the start's own part)
    let (other, own) = if from_a { (pb, pa) } else { (pa, pb) };
    let (ends_other, ends_own) = if from_a {
        (ends_b, ends_a)
    } else {
        (ends_a, ends_b)
    };
    let keep = |s: Spot, t: Spot, best: &mut Best| keep_pair(from_a, s, t, best);
    // one round from a start-side point: its foot on the other part and the distance
    let mut round = |s: Spot,
                     best: &mut Best,
                     budget: &mut Budget|
     -> Result<Option<(Spot, f64)>, BodyqError> {
        let Some(t) = onto_part(other, s.point, ends_other, budget, stop)? else {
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
        let Some(back) = onto_part(own, t.point, ends_own, budget, stop)? else {
            return Ok(());
        };
        let _ = keep(back, t, best);
        // back where it started, to rounding: the two are square to each other there already, as
        // everywhere between walls a constant distance apart, and no step along the move helps
        if back.point.distance(s.point) <= ROUND * back.point.to_vec().max_dimension() {
            return Ok(());
        }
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
    let mut f = |k: f64, best: &mut Best, budget: &mut Budget| -> Result<f64, BodyqError> {
        let Some(s) = onto_part(own, s3.point + m1 * k, ends_own, budget, stop)? else {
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
    // perf: the golden section only polishes, so it runs only where this witness found a
    // pair nearer than any found before it. Polishing a pair another pair already matches
    // or beats changes no bound: on a coil about a post most line searches ended at or
    // above the best, and their polish was 80% of the search (row PF4304).
    if best.upper >= before {
        return Ok(());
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
    rims_a: &dyn Fn() -> Option<Vec<Part<'a>>>,
    rims_b: &dyn Fn() -> Option<Vec<Part<'a>>>,
    aim: Aim,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Found, ContactError<Found>> {
    // perf: a body's edges are boxed only once a pair is to be set aside on its side
    let (kept_a, kept_b) = (OnceCell::new(), OnceCell::new());
    let rims_a = || kept_a.get_or_init(rims_a).as_deref();
    let rims_b = || kept_b.get_or_init(rims_b).as_deref();
    // the lower bound past which a pair is never cut: no pair is, where the aim is a width
    let enough = match aim {
        Aim::Width(_) => f64::INFINITY,
        Aim::Against(allowance) | Aim::Decide { allowance, .. } | Aim::Bound { allowance, .. } => {
            allowance
        }
    };
    // the bound along the nearest pair that can help end the search: one past the allowance less
    // the width. A lower one is left unused: it would only put the pairs beside the nearest one,
    // which are the likeliest to better it, behind every other pair of the crossing they lie on
    // (two balls crossing in a circle, row PF6524)
    let telling = match aim {
        Aim::Width(_) => 0.0,
        Aim::Against(allowance) => allowance,
        Aim::Decide { allowance, width } | Aim::Bound { allowance, width } => allowance - width,
    };
    let mut heap: BinaryHeap<Pair<'a>> = BinaryHeap::new();
    let mut seq = 0_u64;
    // whether a pair was set aside for each body's boundary (see `no_inner_least`)
    let mut aside = [false, false];
    // the pairs the search starts from
    let started = (tops_a.len() * tops_b.len()) as u64;
    let mut push = |heap: &mut BinaryHeap<Pair<'a>>,
                    aside: &mut [bool; 2],
                    pa: Part<'a>,
                    pb: Part<'a>,
                    floor: f64,
                    best: &Best,
                    axis: &mut Axis|
     -> Option<f64> {
        // perf: boxes further apart than the aim asks settle a pair the search starts from, and
        // boxes no nearer than the best pair settle any other, before the other bounds are read
        let mut lo = box_gap(&pa.bx(), &pb.bx()).max(floor);
        // (a pair cut from others is asked whatever its boxes say, even no nearer than the best:
        // the edges a part is set aside for find a crossing that cells only close on, two balls'
        // by their seams)
        if lo <= enough || seq >= started {
            for (i, (p, q)) in [(&pa, &pb), (&pb, &pa)].into_iter().enumerate() {
                if let Part::Cell(c) = p
                    && no_inner_least(c, &q.bx())
                    // the edges must stand for all of the boundary, or the cell stays
                    && (if i == 0 { rims_a() } else { rims_b() }).is_some()
                {
                    if let Some(f) = aside.get_mut(i) {
                        *f = true;
                    }
                    return None;
                }
            }
        }
        if lo >= best.upper {
            return None;
        }
        if lo <= enough {
            lo = lo.max(lower(&pa, &pb));
            if lo < best.upper {
                let along = axis.gap(&pa, &pb, false).filter(|&g| g > telling);
                lo = lo.max(along.unwrap_or(0.0));
            }
            // perf: at most two normals and four ranges, only for a pair no other bound parts.
            // Walls a gap `g` apart part in cells of size `sqrt(g r)`, not `g`
            if lo <= telling {
                lo = lo.max(square_gap(&pa, &pb));
            }
        }
        heap.push(Pair {
            lower: lo,
            keys: (pa.key(), pb.key()),
            seq,
            a: pa,
            b: pb,
        });
        seq += 1;
        Some(lo)
    };
    let mut best = Best {
        upper: f64::INFINITY,
        witness: None,
    };
    let mut axis = Axis::default();
    for &pa in tops_a {
        for &pb in tops_b {
            push(&mut heap, &mut aside, pa, pb, 0.0, &best, &mut axis);
        }
    }
    // once a pair is set aside on a body's side, that body's edges stand for its faces'
    // boundaries: each against the other body's tops and, once both sides are, the other
    // body's edges (each pair pushed once)
    let mut rimmed = [false, false];
    let mut add_rims = |heap: &mut BinaryHeap<Pair<'a>>,
                        aside: &mut [bool; 2],
                        push: &mut PushFn<'a, '_>,
                        best: &Best,
                        axis: &mut Axis,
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
                (rims_a(), tops_b, other_rimmed.then(rims_b))
            } else {
                (rims_b(), tops_a, other_rimmed.then(rims_a))
            };
            // (a side is set aside only where its edges are all boxed, so both are there)
            let theirs = theirs.flatten().unwrap_or_default();
            for &e in mine.unwrap_or_default() {
                budget.charge(1)?;
                let others = tops.iter().chain(theirs);
                for &o in others {
                    if first {
                        push(heap, aside, e, o, 0.0, best, axis);
                    } else {
                        push(heap, aside, o, e, 0.0, best, axis);
                    }
                }
            }
        }
    };
    let size = |tops: &[Part<'a>]| tops.iter().map(|p| scale(&p.bx())).fold(0.0, f64::max);
    let reach = size(tops_a) + size(tops_b);
    // the least lower bound of a pair that cannot be cut finer
    let mut stuck = f64::INFINITY;
    // each body's cells' sides, kept for the search
    let (mut sides_a, mut sides_b) = (Sides::default(), Sides::default());
    let mut ends = [Ends::default(), Ends::default()];
    // how the witnesses between each two faces or edges have fared
    let mut turns: BTreeMap<[Option<Entity>; 2], Turns> = BTreeMap::new();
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
    if let Err(e) = add_rims(&mut heap, &mut aside, &mut push, &best, &mut axis, budget) {
        // the rims not yet queued bound nothing: the queue's least is no bound of the whole, and
        // an empty queue is no missing boundary
        let now = reached(&heap, &best, 0.0).ok_or(ContactError::Query(BodyqError::Defect(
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
        let Some(mut top) = heap.pop() else {
            return Err(ContactError::Short {
                reached: now,
                why: Short::Precision,
            });
        };
        if top.lower >= best.upper {
            continue;
        }
        // a witness found since the pair was queued can part it uncut; it goes back at that
        // bound, so the heap's first is still the least (the pin's requeue)
        axis.follow(&best);
        if let Some(g) = axis
            .gap(&top.a, &top.b, true)
            .filter(|&g| g > top.lower && g > telling)
        {
            top.lower = g;
            heap.push(top);
            continue;
        }
        let step = (|| -> Result<(), BodyqError> {
            stop.check()?;
            budget.charge(1)?;
            // looks for a witness, unless it is one to pass over (`Turns`) and `last` is not said:
            // that no part of this pair comes after it to be looked at instead
            let mut seen =
                |last: bool, best: &mut Best, budget: &mut Budget| -> Result<(), BodyqError> {
                    if matches!(top.a, Part::Node(_)) || matches!(top.b, Part::Node(_)) {
                        return Ok(());
                    }
                    let turn = turns.entry([source(&top.a), source(&top.b)]).or_default();
                    if !turn.due() && !last {
                        return Ok(());
                    }
                    let before = best.upper;
                    witness(&top.a, &top.b, best, &mut ends, budget, stop)?;
                    // (an infinite `before` is always a gain, a NaN never)
                    turn.ran(before - best.upper > GAIN * (before - top.lower));
                    Ok(())
                };
            // the first witness of all comes before the split: the pairs are dropped against it
            let first = best.witness.is_none();
            if first {
                seen(true, &mut best, budget)?;
            }
            // split the larger part; a cell that cannot be cut gives way to the other
            let bigger_a = top.a.bx().max_length() >= top.b.bx().max_length();
            let order = if bigger_a {
                [true, false]
            } else {
                [false, true]
            };
            for split_a in order {
                let (part, body, sides) = if split_a {
                    (&top.a, a, &mut sides_a)
                } else {
                    (&top.b, Some(b), &mut sides_b)
                };
                let Some(kids) = split(part, body, budget, sides)? else {
                    continue;
                };
                let mut open = false;
                for k in kids {
                    let (ka, kb) = if split_a { (k, top.b) } else { (top.a, k) };
                    let lower = push(&mut heap, &mut aside, ka, kb, top.lower, &best, &mut axis);
                    open |= lower.is_some_and(|lo| lo <= enough);
                }
                // perf: a pair whose parts are all proved past the allowance, dropped or set
                // aside holds nothing a witness could decide by, so none is looked for: walls a
                // constant distance apart are popped mostly at the size their parts part at
                if open && !first {
                    seen(false, &mut best, budget)?;
                }
                return Ok(());
            }
            if !first {
                seen(true, &mut best, budget)?;
            }
            stuck = stuck.min(top.lower);
            Ok(())
        })();
        let step = step
            .and_then(|()| add_rims(&mut heap, &mut aside, &mut push, &best, &mut axis, budget));
        if let Err(e) = step {
            let now = reached(&heap, &best, stuck.min(top.lower)).unwrap_or(now);
            return Err(cut(e, now));
        }
    }
}

/// When the next witness between two faces or edges is due ([`search`]). A witness that gains
/// nothing leaves the bracket as it was, and where the least gap holds along a whole line or
/// face every pair after the first is such a one: a tube coped round another ran 4 500
/// witnesses for 150 projections each after its first had the answer (PF6170). So after the
/// `m`th witness in a row without a gain the next `m` pairs of the same two are split
/// without one, and a gain starts the count again. `n` pairs that gain nothing run about
/// `sqrt(2 n)` witnesses. The upper end only comes later for it, never wrong.
#[derive(Default)]
struct Turns {
    /// The witnesses in a row that gained nothing.
    missed: u32,
    /// The pairs still to pass over.
    skip: u32,
}

impl Turns {
    /// Whether this pair runs a witness; counts it passed over if not.
    fn due(&mut self) -> bool {
        let due = self.skip == 0;
        self.skip = self.skip.saturating_sub(1);
        due
    }

    /// Notes a witness that ran and whether it gained.
    fn ran(&mut self, gained: bool) {
        self.missed = if gained { 0 } else { self.missed + 1 };
        self.skip = self.missed;
    }
}

/// The face or edge a cell or piece is of; `None` for a node and a probe.
fn source(p: &Part<'_>) -> Option<Entity> {
    match p {
        Part::Cell(c) => Some(Entity::Face(c.face.id())),
        Part::Piece(Piece {
            of: Of::Edge(e), ..
        }) => Some(Entity::Edge(e.id())),
        _ => None,
    }
}

/// The parts `part` of `body` splits into: a node's two children or, for a leaf, its
/// faces' cells; a cell's quarters; a piece's halves. `None` for a cell or piece that
/// cannot be cut, or of which some part has no box: the parts together cover it, or it stays.
fn split<'a>(
    part: &Part<'a>,
    body: Option<&'a Brep>,
    budget: &mut Budget,
    sides: &mut Sides<'a>,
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
                    && let Some(c) = face_cell(face, Some(bx), sides)?
                {
                    out.push(Part::Cell(c));
                }
            }
            Ok(Some(out))
        }
        Part::Cell(c) => {
            Ok(quarters(c, budget, sides)?.map(|q| q.into_iter().map(Part::Cell).collect()))
        }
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
                let Some(k) = piece(e.of, Some((c, lo, hi))) else {
                    return Ok(None);
                };
                out.push(Part::Piece(k));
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
    Ok(class_material(body, classify_point(body, p, budget, stop)?))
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

impl scx_brep::Located for BoundaryGap {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        self.witness.loci()
    }
}

impl scx_brep::Located for Foot {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        [self.entity.loci(), self.point.loci()].concat()
    }
}

impl scx_brep::Located for Witness {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        [self.a.loci(), self.b.loci()].concat()
    }
}

impl<R: scx_brep::Located> scx_brep::Located for ContactError<R> {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::Short { reached, .. } => reached.loci(),
            Self::Query(c0) => c0.loci(),
        }
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    //! [`arc_box`] against points of the arc (row PF4304).

    use super::{
        Of, Part, Piece, Sides, arc_box, band_gap, face_reach, part_reach, rim_box, rims, search,
        split, tops, whole_edge,
    };
    use scx_brep::{Brep, Document, EdgeShape, Face, UseGeom};
    use scx_curve::{Circle, Circle2, Curve, Curve2, Line};
    use scx_num::budget::{Budget, Stop};
    use scx_num::cert::{Basis, Cert, Claim, Method, Owed, Reads, Recorded};
    use scx_num::extent1d::Extent1d;
    use scx_num::extent3d::Extent3d;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::{Accuracy, Length};
    use scx_num::vector3d::{Point3, Vec3};
    use scx_surface::{Aim, Surface};
    use scx_testkit::bodies::made::{block, cylinder};
    use std::sync::Arc;

    /// A circle of radius 10 in a frame turned 35 degrees about z and tipped, run either
    /// way: over whole turns and over arcs, its box holds every sampled point, and its
    /// sides come within rounding of the sampled extremes (the interval form's are up to
    /// `sqrt 2` times too wide here).
    #[test]
    fn an_arcs_box_holds_it_and_is_tight_in_a_turned_frame() {
        let frame = Frame::new(
            Point3::new(3.0, -2.0, 1.0),
            Vec3::new(0.1, -0.2, 1.0),
            Vec3::new(0.817_868_193_157_977_4, 0.575_405_612_260_173_8, 0.0),
        )
        .unwrap();
        for sense in [Sense::Forward, Sense::Reversed] {
            let k = Circle::new(frame, Length::from_mm(10.0), sense).unwrap();
            for (t0, t1) in [
                (0.0, core::f64::consts::TAU),
                (0.3, 1.9),
                (-2.0, 0.4),
                (5.0, 8.0),
            ] {
                let b = arc_box(&k, t0, t1);
                let n = 20_000;
                let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
                for i in 0..=n {
                    let p = k.point(t0 + (t1 - t0) * f64::from(i) / f64::from(n));
                    for (j, (x, c)) in [p.x, p.y, p.z].into_iter().zip([b.x, b.y, b.z]).enumerate()
                    {
                        assert!(
                            c.lo <= x && x <= c.hi,
                            "{t0}..{t1} axis {j}: {x} outside {c:?}"
                        );
                        lo[j] = lo[j].min(x);
                        hi[j] = hi[j].max(x);
                    }
                }
                for (j, c) in [b.x, b.y, b.z].into_iter().enumerate() {
                    assert!(
                        lo[j] - c.lo < 1e-6 && c.hi - hi[j] < 1e-6,
                        "{t0}..{t1} axis {j}: {c:?}"
                    );
                }
            }
        }
    }

    /// A body whose edges cannot all be boxed sets no cell aside: the search closes on its cells
    /// alone, on the same distance. Two blocks corner to corner, 3 by 4 by 12 apart.
    #[test]
    fn a_side_without_all_its_rims_sets_nothing_aside() {
        let doc = Document::default();
        let cube = |lo: Point3| {
            let frame = Frame::new(lo, Vec3::Z, Vec3::X).unwrap();
            block(&frame, [Length::from_mm(1.0); 3], &doc).unwrap().body
        };
        let (a, b) = (cube(Point3::ORIGIN), cube(Point3::new(4.0, 5.0, 13.0)));
        let (ta, tb) = (tops(&a, None).unwrap(), tops(&b, None).unwrap());
        for (has_a, has_b) in [(true, true), (true, false), (false, true), (false, false)] {
            let gap = search(
                Some(&a),
                &b,
                &ta,
                &tb,
                &|| rims(&a, None).filter(|_| has_a),
                &|| rims(&b, None).filter(|_| has_b),
                Aim::Width(1e-3),
                &mut Budget::new(1_000_000),
                &Stop::new(),
            )
            .unwrap()
            .gap;
            assert!(
                gap.lower() <= 13.0 && 13.0 <= gap.upper() + 1e-12 && gap.width() <= 1e-3,
                "{has_a} {has_b}: {gap:?}"
            );
        }
    }

    /// A piece one of whose halves has no box is not cut: the half that has one does not stand
    /// for it.
    #[test]
    fn a_piece_is_not_cut_where_a_half_has_no_box() {
        let line = Curve::Line(Line::new(Point3::ORIGIN, Vec3::X).unwrap());
        let over = Extent1d::new(0.0, f64::MAX).unwrap();
        for (end, parts) in [(8.0, Some(2)), (f64::MAX, None)] {
            let whole = Part::Piece(Piece {
                of: Of::Probe(&line, over),
                span: Some((&line, 0.0, end)),
                bx: Extent3d::from_bounds(0.0, 0.0, 0.0, end, 0.0, 0.0).unwrap(),
            });
            let kids = split(&whole, None, &mut Budget::new(10), &mut Sides::default()).unwrap();
            assert_eq!(kids.map(|k| k.len()), parts, "{end}");
        }
    }

    /// How far the records below stand their edges off: under the resolution, so a use may carry
    /// the mark of a debt alone.
    const OFF: f64 = 5.5e-7;

    /// A record that states no distance, one that estimates `OFF`, and one that proves it.
    fn records() -> [(&'static str, Recorded); 3] {
        let off = Accuracy::new(Length::from_mm(OFF)).unwrap();
        let owed = Owed::PointClass;
        let cert = Cert {
            claim: Claim::PcurveOnSurface,
            bound: Length::from_mm(OFF),
            method: Method::Interval,
            reads: Reads::NONE,
        };
        [
            (
                "mark",
                Recorded {
                    acc: Accuracy::ZERO,
                    basis: Basis::Sampled { owed },
                },
            ),
            (
                "estimate",
                Recorded {
                    acc: off,
                    basis: Basis::Sampled { owed },
                },
            ),
            (
                "proof",
                Recorded {
                    acc: off,
                    basis: Basis::Certified(cert),
                },
            ),
        ]
    }

    fn post(radius: f64) -> Brep {
        let r = Length::from_mm(radius);
        let h = Length::from_mm(10.0);
        cylinder(&Frame::WORLD, r, h, &Document::default())
            .unwrap()
            .body
    }

    /// A post of radius 20 whose two discs are trimmed at 20 + 5.5e-7, their uses carrying `record`.
    fn trimmed_past_its_edge(record: Recorded) -> Brep {
        let inner = post(20.0);
        let caps: Vec<_> = inner
            .faces()
            .filter(|f| matches!(f.surface(), Surface::Plane(_)))
            .map(Face::id)
            .collect();
        let mut d = inner.edit();
        for &id in &caps {
            let uses = d.face_mut(id).unwrap().loops.iter_mut();
            for u in uses.flat_map(|l| &mut l.uses) {
                u.bound = Some(Arc::new(record));
                let UseGeom::Pcurve {
                    curve: Curve2::Circle(k),
                    ..
                } = &mut u.geom
                else {
                    panic!("a cap's trim is a circle");
                };
                let r = Length::from_mm(k.radius().mm() + OFF);
                *k = Circle2::new(*k.frame(), r, k.sense()).unwrap();
            }
        }
        d.finish(&Document::default()).unwrap().0
    }

    /// The first cell of the face of `body` that `is` picks, over its whole uv box.
    fn cell_of(body: &Brep, is: fn(&Surface) -> bool) -> Part<'_> {
        let face = body.faces().find(|f| is(f.surface())).unwrap().id();
        tops(body, Some(&[face])).unwrap().remove(0)
    }

    /// A line 5.5e-7 outside the cylinder of radius 20 its images lie on, within a wall of
    /// radius 22 about the same axis: 1.99999945 apart. The bound of the two, either way about,
    /// is no more than that, whatever the uses' records say; a mark read as a distance of 0 made
    /// it 2.
    #[test]
    fn an_edge_off_its_cylinder_is_no_nearer_the_axis_than_is_proved() {
        let outer = post(22.0);
        let wall = cell_of(&outer, |s| matches!(s, Surface::Cylinder(_)));
        for (name, record) in records() {
            let inner = post(20.0);
            let seam = inner
                .edges()
                .find(|e| {
                    matches!(
                        e.shape(),
                        EdgeShape::Curve {
                            curve: Curve::Line(_),
                            ..
                        }
                    )
                })
                .unwrap()
                .id();
            let face = inner
                .faces()
                .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
                .unwrap()
                .id();
            let mut d = inner.edit();
            let EdgeShape::Curve { curve, .. } = &mut d.edge_mut(seam).unwrap().shape else {
                panic!("the seam is a line");
            };
            let Curve::Line(l) = &*curve else {
                panic!("the seam is a line");
            };
            let o = l.origin();
            let out = Vec3::new(o.x, o.y, 0.0).normalized().unwrap().as_vec();
            *curve = Curve::Line(Line::new(o + out * OFF, l.direction()).unwrap());
            let uses = d.face_mut(face).unwrap().loops.iter_mut();
            for u in uses.flat_map(|l| &mut l.uses).filter(|u| u.edge == seam) {
                u.bound = Some(Arc::new(record));
            }
            let (inner, _) = d.finish(&Document::default()).unwrap();
            let line = Part::Piece(whole_edge(inner.edge(seam).unwrap()).unwrap());
            for (r, x) in [(&line, &wall), (&wall, &line)] {
                if let Some(low) = band_gap(r, x) {
                    assert!(low <= 2.0 - OFF, "{name}: {low}");
                    assert!(low > 2.0 - 3.0 * OFF, "{name}: {low}");
                }
            }
            assert!(band_gap(&wall, &line).is_some(), "{name}");
            assert_eq!(band_gap(&line, &wall).is_some(), name == "proof", "{name}");
        }
    }

    /// A disc trimmed at radius 20 + 5.5e-7 whose stored edge is the circle of radius 20: the
    /// disc reaches the trim's radius, not the edge's, and is 1.99999945 from a wall of radius 22.
    #[test]
    fn a_disc_reaches_its_trim_and_not_its_edge() {
        let outer = post(22.0);
        let wall = cell_of(&outer, |s| matches!(s, Surface::Cylinder(_)));
        for (name, record) in records() {
            let inner = trimmed_past_its_edge(record);
            let cap = cell_of(&inner, |s| matches!(s, Surface::Plane(_)));
            let (_, most) = part_reach(&cap, &cap.bx(), Point3::ORIGIN, Vec3::Z).unwrap();
            assert!(most >= 20.0 + OFF, "{name}: {most}");
            let low = band_gap(&wall, &cap).unwrap();
            assert!(low <= 2.0 - OFF, "{name}: {low}");
            if name == "proof" {
                assert!(low > 2.0 - 1.5 * OFF, "{name}: {low}");
            }
        }
    }

    /// The disc of [`a_disc_reaches_its_trim_and_not_its_edge`], trimmed at radius 20 + 5.5e-7 with the circle
    /// of radius 20 stored: a box or a reach of the whole face read from its edges holds the trim, or there
    /// is none. Only a proof of the gap gives one: a mark read as a distance of 0 left the trim outside.
    #[test]
    fn a_face_s_box_and_reach_hold_its_trim_or_are_not_known() {
        for (name, record) in records() {
            let disc = trimmed_past_its_edge(record);
            let Part::Cell(cap) = cell_of(&disc, |s| matches!(s, Surface::Plane(_))) else {
                panic!("a face's cell");
            };
            let far = 20.0 + OFF;
            let bx = rim_box(cap.face);
            let along = face_reach(cap.face, Vec3::X);
            if let Some(b) = bx {
                assert!(b.max().x >= far && b.min().y <= -far, "{name}: {b:?}");
            }
            if let Some(r) = along {
                assert!(r.hi >= far && r.lo <= -far, "{name}: {r:?}");
            }
            let proved = name == "proof";
            assert_eq!([bx.is_some(), along.is_some()], [proved; 2], "{name}");
        }
        let plain = post(20.0);
        let Part::Cell(cap) = cell_of(&plain, |s| matches!(s, Surface::Plane(_))) else {
            panic!("a face's cell");
        };
        // no record: exact to rounding
        assert!(rim_box(cap.face).unwrap().max().x < 20.0 + 1e-9);
        assert!(face_reach(cap.face, Vec3::X).unwrap().hi < 20.0 + 1e-9);
    }
}
