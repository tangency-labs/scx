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
//! search as pieces, each with the trims of its faces that may stand off it (`contact/trim.rs`),
//! against the other body's tree (and against the other's edges once it has them too).
//! This is what closes a gap whose least is on an edge, such as a peg in a hole. Two whole faces are set aside where
//! they are proved nearest at an edge, both bodies' edges in the search: cylinders along some rulings
//! (`contact/ruled.rs`), and, once a search has queued many pairs, a pin that leans in its bore and the plate round it,
//! whose walls no cell's own bounds part before it is as small as the gap (`contact/nested.rs`, issue 521).
//!
//! **Lower bounds** are proved and rounded down: the distance between the parts' certified
//! boxes ([`Surface::box_over`] of a cell, a curve's enclosure over a piece, the tree's
//! box of a node); the gap between the parts' certified ranges along the line joining
//! their boxes' centres ([`Surface::range_along`] for a cell, a mean-value form for a
//! piece), which closes in second order as the parts shrink; for a cell of a sphere or
//! cylinder, the other part's least reach along the normal less the radius; and for two
//! round parts (a cylinder or sphere cell, a circle piece, a cell of a face inside a circle) the
//! gap between their axes or centres less their radii; for a cylinder's or cone's face beside a ball, a ring, an edge
//! or another such face, whichever way they lean, one bound of the two whole faces (`contact/wall.rs`); for a spline edge beside a cylinder, the certified range of its
//! distance from the axis (`contact/cylinder.rs`), exact along the rims of a coped tube, where
//! the others close only as the parts shrink all along it (PF6170); and the gap between the
//! certified ranges along the line of the
//! nearest pair of points found so far, asked when a pair is made and again when it comes up
//! (the pin's `pair_lower` along the witness's `axis`). The bracket's lower end is the least
//! lower bound still on the heap. A bracket near its rounding that no longer narrows ends the
//! search ([`Held`]), and so does a full heap ([`MOST_WAITING`]).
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
//! boundaries' certified ranges keep apart to within coincidence, and the rounding of the
//! coordinates there, proves them disjoint, as does a cylinder of a cylindrical face of either body that keeps one body inside it and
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
use scx_num::expansion::{Expansion, difference3, dot3, vec3};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::interval::Ivl;
use scx_num::tol::coincidence_reach_3d;
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::bezier::{patch_on, spans_within};
use scx_nurbs_surface::hull::Hull;
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_surface::{Aim, Bracket, Definition, Motion, PastSteps, RadialLaw, Short, Surface};

use crate::along::{Pay, metered};
use crate::classify::classify_point;
use crate::error::{BodyqDefect, BodyqError, BodyqRefusal};
use crate::geom::{coincidence, edge_foot, face_foot};
use crate::range_along::{round_range_along, round_range_from};
use crate::reads::{class_material, outward_normal};
use trim::{Rim, Trim};

mod cylinder;
mod nested;
mod planar;
mod probe;
mod profile;
mod ruled;
mod sampled;
mod trim;
mod tube;
mod wall;

// a search of its own, for every nearest place
mod places;
pub use places::{
    GapRate, NearestPlaces, Place, RateBracket, Run, RunSide, SmallMotion, SomePlaces, Spread,
    nearest_places,
};
pub use probe::{CurveGap, CurveWitness, curve_contact};

// a search of its own, over a whole motion
mod first;
pub use first::{FirstContact, Passing, Travel, first_contact};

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

/// The control points of a net read between two looks at the stop.
const NET_BLOCK: usize = 256;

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
/// [`ContactError::Short`] with the bracket reached when the budget runs out (or the memory a
/// search may hold), `stop` is set, or the bracket cannot be cut finer, or no longer narrows near
/// its rounding, before `aim` holds (an interiors test cut short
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
    let strays = [a, b].map(|x| Strays {
        body: Some(x),
        faces: None,
    });
    let closest = search(
        Some(a),
        b,
        &tops_a,
        &tops_b,
        &rims_a,
        &rims_b,
        strays,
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
    let strays = [(a, faces_a), (b, faces_b)].map(|(x, faces)| Strays {
        body: Some(x),
        faces: Some(faces),
    });
    search(
        Some(a),
        b,
        &tops_a,
        &tops_b,
        &rims_a,
        &rims_b,
        strays,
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
        for kid in split(part, Some(body), budget, sides, stop)?.unwrap_or_default() {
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
    /// A whole edge with the trims along it that may stand off it.
    Rim(Rim<'a>),
    /// A stretch of one of those trims.
    Trim(Trim<'a>),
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
    /// How far `point`, as computed, may lie from the stored face's or curve's own point.
    off: f64,
}

impl Spot {
    /// A point of a body's face, edge or vertex.
    fn body(entity: Entity, point: Point3, off: f64) -> Self {
        Self {
            on: On::Body(entity),
            point,
            off,
        }
    }

    /// The point as a witness keeps it.
    fn mark(self) -> Mark {
        Mark {
            on: self.on,
            point: self.point,
        }
    }
}

/// A point of a kept witness and where it lies: its rounding is in the gap's upper end already.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Mark {
    on: On,
    point: Point3,
}

impl Mark {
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
    witness: Option<[Mark; 2]>,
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
            Self::Rim(r) => r.bx,
            Self::Trim(t) => t.bx,
        }
    }

    /// The least face id under the part: the heap's tie-break after the lower bound.
    fn key(&self) -> Option<FaceId> {
        match self {
            Self::Node(n) => n.faces().iter().map(|f| f.0).min(),
            Self::Cell(c) => Some(c.face.id()),
            Self::Piece(_) | Self::Rim(_) => None,
            Self::Trim(t) => Some(t.face().id()),
        }
    }
}

/// `v` as intervals.
fn exact(v: Vec3) -> Vec3<Ivl> {
    v.map(Ivl::from)
}

/// The distances from its axis or centre of the points of a round surface or curve of radius
/// `r`: its frame's axes are unit and square to a few ulps.
fn radii(r: f64) -> Ivl {
    Ivl::new(r * (1.0 - ROUND), r * (1.0 + ROUND))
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

/// The edges of `body` (of the listed faces only, given a list), each with its faces' trims where they
/// may stand off it ([`trim::rim`]): the
/// parts that stand for the faces' boundaries once a cell has been set aside for them (see
/// [`no_inner_least`]). `None` where one has no box: without it they do not cover
/// the boundary, so no cell may be set aside for them.
fn rims<'a>(body: &'a Brep, list: Option<&'a [FaceId]>) -> Option<Vec<Part<'a>>> {
    edges_of(body, list)
        .into_iter()
        .map(|edge| trim::rim(edge, list))
        .collect()
}

/// The edges of `body`, or of the listed faces, each once.
fn edges_of<'a>(body: &'a Brep, list: Option<&[FaceId]>) -> Vec<Edge<'a>> {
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
}

/// The faces one side of a [`search`] starts from (all of the body's for `None`), for what their edges add to them;
/// no body where the side has none.
#[derive(Clone, Copy)]
struct Strays<'a> {
    body: Option<&'a Brep>,
    faces: Option<&'a [FaceId]>,
}

impl<'a> Strays<'a> {
    /// How far an edge may stand off its faces ([`trim::stray`]).
    fn off(self) -> f64 {
        self.body.map_or(0.0, |b| trim::stray(b, self.faces))
    }

    /// The edges that may stand off their faces, alone, without their trims: what the faces' cells do not hold, where
    /// none of those was set aside. `None` where one has no box, not of its control points either.
    fn edges(self) -> Option<Vec<Part<'a>>> {
        let mut out = Vec::new();
        for e in self.body.map_or_else(Vec::new, |b| edges_of(b, self.faces)) {
            if trim::stray_of(e, self.faces) > 0.0 {
                let whole = match e.shape() {
                    EdgeShape::Curve { curve, interval } => {
                        hulled(Of::Edge(e), (curve, interval.min(), interval.max()))
                    }
                    EdgeShape::Collapsed => whole_edge(e),
                };
                out.push(Part::Piece(whole?));
            }
        }
        Some(out)
    }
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
    boxed(of, span, p)
}

/// [`piece`], boxed by the curve's control points where its interval form encloses nothing, as over the many knots of
/// a long spline.
fn hulled<'a>(of: Of<'a>, span: (&'a Curve, f64, f64)) -> Option<Piece<'a>> {
    let (c, t0, t1) = span;
    piece(of, Some(span)).or_else(|| boxed(of, Some(span), c.enclose_over(t0, t1)))
}

/// The piece of `of` over `span` in the box `p`; `None` when that is not finite.
fn boxed<'a>(of: Of<'a>, span: Option<(&'a Curve, f64, f64)>, p: Point3<Ivl>) -> Option<Piece<'a>> {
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
/// And each plane face's [`rim_box`], for the cells near its boundary; and how far the trims along each edge are
/// proved to stand off it, for the edges whose records do not say ([`Rim::measure`]).
#[derive(Default)]
struct Sides<'a>(
    BTreeMap<FaceId, scx_brep::CellSides<'a>>,
    BTreeMap<FaceId, Option<Extent3d>>,
    BTreeMap<EdgeId, Option<f64>>,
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

    /// `r` with the gap its records do not prove, where that is proved in `zone` now.
    fn measured(
        &mut self,
        r: &Rim<'a>,
        zone: Length,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Rim<'a>>, BodyqError> {
        let Some(edge) = r.edge().filter(|_| r.unmeasured()) else {
            return Ok(None);
        };
        let gap = if let Some(g) = self.2.get(&edge.id()) {
            *g
        } else {
            let g = r.measure(zone, budget, stop)?;
            self.2.insert(edge.id(), g);
            g
        };
        Ok(gap.map(|g| r.measured(g)))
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

/// The edge a trim, or a whole edge with its trims, stands along, and how far it is proved to stand off it at most.
fn off_edge<'a>(p: &Part<'a>) -> Option<(Part<'a>, f64)> {
    match p {
        Part::Rim(r) => r.off_edge(),
        Part::Trim(t) => t.off_edge(),
        _ => None,
    }
}

/// The largest coordinate magnitude of `part`: a spline piece's by its control hull too, as the
/// box of a rational one may reach far past its curve until the piece is cut (1e40 on an edge a
/// unit long: over most of a span its weight is enclosed from next to nothing).
fn size(part: &Part<'_>) -> f64 {
    let by_box = scale(&part.bx());
    let Part::Piece(Piece {
        span: Some((c, t0, t1)),
        ..
    }) = part
    else {
        return by_box;
    };
    let p = c.enclose_over(*t0, *t1);
    by_box.min(p.x.mag().max(p.y.mag()).max(p.z.mag()))
}

/// A proved lower bound on the distance between a point of `a` and one of `b`.
/// The most of the boxes' distance ([`boxes_apart`]), the parts' ranges along the line between
/// the boxes' middles, [`level_gap`], [`round_gap`] and the profiles about a shared axis
/// ([`profile::profile_gap`]).
///
/// A trim, or an edge with its trims, is at least as far as the edge less the gap between them, where
/// that is proved: the edge has bounds of its own (a circle's levels) that a trim does not. And a trim is at least as
/// far as the part of its face's surface it lies on, which has a wall's.
fn lower(a: &Part<'_>, b: &Part<'_>) -> f64 {
    // (a trim that is a circle has one's bounds)
    let round = |p: &Part<'_>, x: &Part<'_>| {
        let Part::Trim(t) = p else { return None };
        let (k, [from, to], slack) = t.circle()?;
        let (k, over) = (Curve::Circle(k), Extent1d::new(from, to)?);
        let of = piece(Of::Probe(&k, over), Some((&k, from, to)))?;
        Some(lower(&Part::Piece(of), x) - slack)
    };
    let less = |lo: f64, g: f64| (lo - g) * (1.0 - ROUND) - ROUND * g;
    let mut lo = lower_own(a, b);
    if let Part::Trim(t) = a {
        lo = lo.max(lower_own(&t.cell(), b));
    }
    if let Part::Trim(t) = b {
        lo = lo.max(lower_own(a, &t.cell()));
    }
    if let (Part::Trim(s), Part::Trim(t)) = (a, b) {
        lo = lo.max(lower_own(&s.cell(), &t.cell()));
    }
    if let Some(g) = round(a, b).or_else(|| round(b, a)) {
        lo = lo.max(g);
    }
    if let Some((e, g)) = off_edge(a) {
        lo = lo.max(less(lower(&e, b), g));
    } else if let Some((e, g)) = off_edge(b) {
        lo = lo.max(less(lower(a, &e), g));
    }
    lo
}

/// [`lower`] by the parts' own boxes, ranges and levels.
fn lower_own(a: &Part<'_>, b: &Part<'_>) -> f64 {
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
        Part::Cell(c) => round_gap(c.face.surface(), x),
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
        Part::Node(_) | Part::Rim(_) => None,
        Part::Cell(c) => c.face.surface().normal(c.uv.mid(), [Approach::Above; 2]),
        Part::Trim(t) => {
            let n = t.face().surface().normal(t.mid_uv(), [Approach::Above; 2]);
            n.map(UnitVec3::as_vec)
                .and_then(|n| n.cross(t.run()?).normalized())
        }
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
        Part::Rim(r) => r.range(n),
        Part::Trim(t) => t.range(n),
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
fn round_gap(r: &Surface, x: &Part<'_>) -> Option<f64> {
    let xb = x.bx();
    let m = xb.mid();
    let (o, rad, n, slack) = match r {
        Surface::Sphere(s) => {
            let o = s.frame().origin();
            (o, s.radius().mm(), (m - o).normalized()?.as_vec(), 0.0)
        }
        Surface::Cylinder(c) => {
            let (o, d) = (c.frame().origin(), c.frame().z().as_vec());
            // taken off twice: from an origin far along the axis the first leaves the
            // rounding of all that way
            let across = |w: Vec3| w - d * w.dot(d);
            let n = across(across(m - o)).normalized()?.as_vec();
            // `n` is across the axis to rounding: what is left of it along the axis, times
            // how far along the axis `x` reaches
            let along = exact(n).dot(exact(d)) * heights(&xb, o, d);
            (o, c.radius().mm(), n, along.mag())
        }
        _ => return None,
    };
    let (lo, n) = (range(x, n)?.lo, exact(n));
    let reach = (Ivl::from(lo) - n.dot(exact(o.to_vec()))) / n.norm();
    Some((reach - radii(rad) - Ivl::from(slack)).lo)
}

/// The heights along the unit `d` from `o` of the points of box `b`, enclosed.
fn heights(b: &Extent3d, o: Point3, d: Vec3) -> Ivl {
    let (lo, hi) = (b.min(), b.max());
    let w = Vec3::new(
        Ivl::new(lo.x, hi.x),
        Ivl::new(lo.y, hi.y),
        Ivl::new(lo.z, hi.z),
    );
    (w - exact(o.to_vec())).dot(exact(d))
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
/// box of it is, PF6170), for a stretch of a trim by its own ([`Trim::radii`]), and for a plane cell by its face's edges (the distance from a line is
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
    if let Part::Trim(t) = x
        && let Some((s0, s1)) = t.radii(o, d)
    {
        let round = ROUND * (scale(xb) + o.to_vec().max_dimension());
        m0 = m0.max(s0 - round);
        m1 = m1.min(s1 + round);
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
        let t = heights(b, o, d);
        let off = |t: f64| {
            let w = exact(o.to_vec()) - exact(o2.to_vec()) + exact(d) * Ivl::from(t);
            // the axis is unit to a few ulps
            (w.cross(exact(d2)).norm() * radii(1.0)).hi
        };
        off(t.lo).max(off(t.hi))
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
        &mut Queue<'a>,
        &mut [bool; 2],
        Part<'a>,
        Part<'a>,
        f64,
        &Best,
        &mut Axis,
        &mut Budget,
    ) -> Result<Option<f64>, BodyqError>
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
/// with the partials nonzero. A cell that ends on a crease is read past it ([`past_steps`]): a
/// ridge is nearest with no partial vanishing, each side's of one sign (PF10912).
fn no_inner_least(c: &Cell<'_>, other: &Extent3d) -> bool {
    if c.side != UvSide::Near || on_domain_end(c) {
        return false;
    }
    let s = c.face.surface();
    let over = past_steps(c);
    let (Some(x), Some(y), Some(z)) = (
        s.along(Vec3::X, over.uv),
        s.along(Vec3::Y, over.uv),
        s.along(Vec3::Z, over.uv),
    ) else {
        return false;
    };
    let du = [x.du, y.du, z.du].map(|d| over.told(ParamAxis::U, d));
    let dv = [x.dv, y.dv, z.dv].map(|d| over.told(ParamAxis::V, d));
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
    let ([ux, uy, uz], [vx, vy, vz]) = (du, dv);
    sign(g([mix(ux, vx), mix(uy, vy), mix(uz, vz)]))
}

/// The box a cell's partials are read over: past a side on a line where one may step
/// ([`Surface::past_steps`]), so that of the cells meeting there one holds both sides' partials.
fn past_steps(c: &Cell<'_>) -> PastSteps {
    let region = c.face.uv_box().unwrap_or(c.uv);
    c.face.surface().past_steps(c.uv, region)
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
    let apart = |ra: f64, rb: f64, e: Ivl| (Ivl::from((radii(ra) - radii(rb)).mig()) - e).lo;
    match (la, lb) {
        (Level::Axis(oa, da, ra), Level::Axis(ob, db, rb)) => {
            // over either box: |p - q| >= |d(p, A) - d(q, A)| for p on A, q on B, and by
            // symmetry either part's box will do
            let [x, y] = [ba, bb].map(|b| axis_spread(b, oa, da, ob, db));
            Some(apart(ra, rb, Ivl::from(x.min(y))))
        }
        (Level::Centre(oa, ra), Level::Centre(ob, rb)) => Some(apart(
            ra,
            rb,
            (exact(ob.to_vec()) - exact(oa.to_vec())).norm(),
        )),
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
            .map(|uv| surface_spot(face, uv))
    } else {
        let f = face_foot(face, p, budget, stop)?;
        (f.side == Some(UvSide::Inside)).then(|| {
            let off = surface_rounding(face.surface(), f.uv, f.point);
            Spot::body(Entity::Face(face.id()), f.point, off)
        })
    };
    if inside.is_some() {
        return Ok(inside);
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
    let mut best = foot.map(|(d, q, t)| {
        let spot = Spot::body(Entity::Edge(edge.id()), q, edge_rounding(edge, t, q));
        (d, spot, Some(t))
    });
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
    let spot = |v: scx_brep::Vertex<'_>, t: f64, q: Point3| {
        let held = v.point().distance(q) <= ROUND * v.point().to_vec().max_dimension();
        let at = if held { v.point() } else { q };
        Spot::body(Entity::Vertex(v.id()), at, edge_rounding(edge, t, at))
    };
    let (start, end) = (edge.start(), edge.end());
    match edge.shape() {
        EdgeShape::Curve { curve, interval } => {
            let (t0, t1) = (interval.min(), interval.max());
            [
                Some(spot(start, t0, curve.point(t0))),
                Some(spot(end, t1, curve.point(t1))),
            ]
        }
        // (its one point is at every parameter)
        EdgeShape::Collapsed => [
            collapsed(edge)
                .and_then(|(_, q)| q)
                .map(|q| spot(start, 0.0, q)),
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
        Part::Rim(r) => onto_part(&Part::Piece(r.edge), p, ends, budget, stop),
        Part::Trim(t) => {
            budget.charge(1)?;
            Ok(Some(t.near(p)))
        }
    }
}

/// The best witness so far.
#[derive(Clone, Copy)]
struct Best {
    upper: f64,
    witness: Option<[Mark; 2]>,
}

/// Keeps the pair of points the parts' faces or edges have beside `at`: its foot on the one, that point's on the
/// other, and that one's back; from either side.
fn witness_at(
    at: Point3,
    pa: &Part<'_>,
    pb: &Part<'_>,
    best: &mut Best,
    [ends_a, ends_b]: &mut [Ends; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), BodyqError> {
    for from_a in [true, false] {
        let (own, other, ends_own, ends_other) = if from_a {
            (pa, pb, &mut *ends_a, &mut *ends_b)
        } else {
            (pb, pa, &mut *ends_b, &mut *ends_a)
        };
        let Some(s) = onto_part(own, at, ends_own, budget, stop)? else {
            continue;
        };
        let Some(t) = onto_part(other, s.point, ends_other, budget, stop)? else {
            continue;
        };
        let _ = keep_pair(from_a, s, t, best);
        if let Some(back) = onto_part(own, t.point, ends_own, budget, stop)? {
            let _ = keep_pair(from_a, back, t, best);
        }
    }
    Ok(())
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
                .then(|| surface_spot(c.face, m))
        }
        Part::Piece(e) => match (e.span, e.of) {
            (Some((c, t0, t1)), Of::Edge(edge)) => {
                let t = 0.5 * (t0 + t1);
                let q = c.point(t);
                Some(Spot::body(
                    Entity::Edge(edge.id()),
                    q,
                    curve_rounding(c, t, q),
                ))
            }
            (Some((c, t0, t1)), Of::Probe(..)) => {
                let t = 0.5 * (t0 + t1);
                let point = c.point(t);
                Some(Spot {
                    on: On::Probe(t),
                    point,
                    off: curve_rounding(c, t, point),
                })
            }
            (None, Of::Edge(edge)) => {
                let [at, _] = ends.of(edge);
                at
            }
            (None, Of::Probe(..)) => None,
        },
        Part::Trim(t) => Some(t.middle()),
        // (it is cut into its edge and its trims, which have points of their own)
        Part::Node(_) | Part::Rim(_) => None,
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

/// The rounding of the point `q` worked out from an origin of largest coordinate `origin`.
fn rounding(q: Point3, origin: f64) -> f64 {
    ROUND * q.max_dimension().max(origin)
}

/// The most a computed point may lie from the stored one, `off` enclosing the way between them:
/// infinite where it encloses nothing, and a pair with such a point bounds no gap ([`keep_pair`]).
fn astray(off: Vec3<Ivl>) -> f64 {
    let off = off.norm().hi;
    if off.is_finite() { off } else { f64::INFINITY }
}

/// Where `uv` lies on `face`, with its rounding.
fn surface_spot(face: Face<'_>, uv: Point2) -> Spot {
    let s = face.surface();
    let q = s.point(uv);
    Spot::body(Entity::Face(face.id()), q, surface_rounding(s, uv, q))
}

/// The rounding of the surface's point `q` at `uv`. A NURBS or procedural surface's is read from
/// its own formula there in intervals: a basis of high degree, a wide pole or a far axis each
/// round by more than the point's own size tells.
fn surface_rounding(s: &Surface, uv: Point2, q: Point3) -> f64 {
    match s {
        Surface::Nurbs(_) | Surface::Procedural(_) => {
            surface_astray(s, [uv.x, uv.y].map(Ivl::from), uv, q)
        }
        _ => rounding(q, surface_origin(s)),
    }
}

/// The most the point `q`, computed near `near`, may lie from a point of the surface over `over`.
fn surface_astray(s: &Surface, over: [Ivl; 2], near: Point2, q: Point3) -> f64 {
    let [u, v] = over;
    match s {
        // (less `q` in the sum itself: the poles far out would each round by their distance)
        Surface::Nurbs(n) => astray(Vec3::from_array(n.point_less(
            [u, v],
            [Approach::Above; 2],
            q.to_array(),
        ))),
        Surface::Procedural(p) => astray(p.eval(u, v, near).to_vec() - exact(q.to_vec())),
        _ => {
            let over = Extent2d::from_corners(Point2::new(u.lo, v.lo), Point2::new(u.hi, v.hi));
            let along = |n: Vec3| s.range_along(n, over?);
            match [Vec3::X, Vec3::Y, Vec3::Z].map(along) {
                [Some(x), Some(y), Some(z)] => astray(Vec3::new(x, y, z) - exact(q.to_vec())),
                _ => f64::INFINITY,
            }
        }
    }
}

/// The rounding of the curve's point `q` at `t`, a NURBS one's as [`surface_rounding`] reads it.
fn curve_rounding(c: &Curve, t: f64, q: Point3) -> f64 {
    match c {
        Curve::Nurbs(n) => astray(Vec3::from_array(n.point_less(
            Ivl::from(t),
            Approach::Above,
            q.to_array(),
        ))),
        _ => rounding(q, curve_origin(c)),
    }
}

/// The rounding of the point `q` of `edge` at `t`: its curve's, or for a collapsed edge the most
/// of its uses' surfaces', on which its one point is.
fn edge_rounding(edge: Edge<'_>, t: f64, q: Point3) -> f64 {
    match edge.shape() {
        EdgeShape::Curve { curve, .. } => curve_rounding(curve, t, q),
        EdgeShape::Collapsed => edge
            .uses()
            .map(|u| {
                let uv = match u.geom() {
                    UseGeom::Point(p) => *p,
                    UseGeom::Pcurve { curve, interval } => curve.point(interval.min()),
                };
                surface_rounding(u.face().surface(), uv, q)
            })
            .fold(0.0, f64::max),
    }
}

/// The largest of the numbers an analytic surface's points are summed from, which may cancel in a
/// point near the world's origin: its frame's origin's coordinates, a cone's radius
/// (`r + slope v` by its apex), a torus's major radius (by the middle of its hole).
fn surface_origin(s: &Surface) -> f64 {
    match s {
        Surface::Plane(s) => s.frame().origin().max_dimension(),
        Surface::Cylinder(s) => s.frame().origin().max_dimension(),
        Surface::Cone(s) => s.frame().origin().max_dimension().max(s.radius().mm()),
        Surface::Sphere(s) => s.frame().origin().max_dimension(),
        Surface::Torus(s) => s.frame().origin().max_dimension().max(s.major().mm()),
        // (read from their own formula: [`surface_rounding`])
        _ => 0.0,
    }
}

/// The largest coordinate of an analytic curve's origin.
fn curve_origin(c: &Curve) -> f64 {
    match c {
        Curve::Line(k) => k.origin().max_dimension(),
        Curve::Circle(k) => k.frame().origin().max_dimension(),
        Curve::Ellipse(k) => k.frame().origin().max_dimension(),
        Curve::Parabola(k) => k.frame().origin().max_dimension(),
        Curve::Hyperbola(k) => k.frame().origin().max_dimension(),
        // (read from its own formula: [`curve_rounding`])
        _ => 0.0,
    }
}

/// Keeps the pair of a start-side point `s` and its foot `t` when nearer than `best` (the
/// start on the first body when `from_a`), and returns their distance rounded up.
fn keep_pair(from_a: bool, s: Spot, t: Spot, best: &mut Best) -> f64 {
    let (pa, pb) = if from_a { (s, t) } else { (t, s) };
    let (p, q) = (pa.point, pb.point);
    let up = p.distance(q) * (1.0 + ROUND) + s.off + t.off;
    if up < best.upper {
        *best = Best {
            upper: up,
            witness: Some([pa.mark(), pb.mark()]),
        };
    }
    up
}

/// The best-first search from `tops_a` and `tops_b` until `aim` holds, with at most [`MOST_WAITING`]
/// pairs held.
///
/// The parts hold the faces, and an edge may stand off its faces: `strays` says how far on each side
/// ([`trim::stray`]). Until a side's edges ([`rims`]) are in the search themselves, every bracket it gives is lowered
/// by that, and an answer that the lowering leaves open has them brought in.
fn search<'a>(
    a: Option<&'a Brep>,
    b: &'a Brep,
    tops_a: &[Part<'a>],
    tops_b: &[Part<'a>],
    rims_a: &dyn Fn() -> Option<Vec<Part<'a>>>,
    rims_b: &dyn Fn() -> Option<Vec<Part<'a>>>,
    strays: [Strays<'a>; 2],
    aim: Aim,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Found, ContactError<Found>> {
    let most = MOST_WAITING;
    search_within(
        a, b, tops_a, tops_b, rims_a, rims_b, strays, aim, budget, stop, most,
    )
}

/// [`search`] with at most `most` pairs held at once.
fn search_within<'a>(
    a: Option<&'a Brep>,
    b: &'a Brep,
    tops_a: &[Part<'a>],
    tops_b: &[Part<'a>],
    rims_a: &dyn Fn() -> Option<Vec<Part<'a>>>,
    rims_b: &dyn Fn() -> Option<Vec<Part<'a>>>,
    strays: [Strays<'a>; 2],
    aim: Aim,
    budget: &mut Budget,
    stop: &Stop,
    most: usize,
) -> Result<Found, ContactError<Found>> {
    // perf: a body's edges are boxed only once a pair is to be set aside on its side
    let (kept_a, kept_b) = (OnceCell::new(), OnceCell::new());
    let rims_a = || kept_a.get_or_init(rims_a).as_deref();
    let rims_b = || kept_b.get_or_init(rims_b).as_deref();
    // each side's edges for the search: with their trims, or alone where a trim has no box and so no cell is set
    // aside for them
    let alone = [OnceCell::new(), OnceCell::new()];
    let [of_a, of_b] = strays;
    let [alone_a, alone_b] = &alone;
    let edges_a = || rims_a().or_else(|| alone_a.get_or_init(|| of_a.edges()).as_deref());
    let edges_b = || rims_b().or_else(|| alone_b.get_or_init(|| of_b.edges()).as_deref());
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
    let mut heap = Queue::new(most);
    // whether a pair was set aside for each body's boundary (see `no_inner_least`)
    let mut aside = [false, false];
    // the pairs the search starts from
    let started = (tops_a.len() * tops_b.len()) as u64;
    // the pairs after which it asks whether two faces come nearest at an edge
    let late = started.saturating_add(NESTED_AFTER);
    let (mut ruled_a, mut ruled_b) = (ruled::Ruled::default(), ruled::Ruled::default());
    // perf: how near two cells come away from the edges of both their faces, which then stand for the rest of them
    // ([`nested`], issue 521): asked once the search has queued many pairs, 0 before and where nothing is proved
    let inner_gap = |heap: &mut Queue<'a>, pa: &Part<'a>, pb: &Part<'a>| -> f64 {
        match (pa, pb) {
            (Part::Cell(x), Part::Cell(y)) if heap.queued >= late => {
                let gap = heap.nested.inner_gap(x.face, y.face);
                let boxed = gap > 0.0 && rims_a().is_some() && rims_b().is_some();
                if boxed { gap } else { 0.0 }
            }
            _ => 0.0,
        }
    };
    let mut push = |heap: &mut Queue<'a>,
                    aside: &mut [bool; 2],
                    pa: Part<'a>,
                    pb: Part<'a>,
                    floor: f64,
                    best: &Best,
                    axis: &mut Axis,
                    budget: &mut Budget|
     -> Result<Option<f64>, BodyqError> {
        let seq = heap.queued;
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
                    return Ok(None);
                }
            }
        }
        if lo >= best.upper {
            return Ok(None);
        }
        // two cylinders' cells of which one lies astride its face's edges, where the faces are nearest at an edge
        // of one or the other: the edges of both stand for them ([`ruled`], row PF8277)
        if (lo <= enough || seq >= started)
            && let (Part::Cell(x), Part::Cell(y)) = (&pa, &pb)
            && ((x.side == UvSide::Near && ruled_a.edges_nearest(x.face, y.face))
                || (y.side == UvSide::Near && ruled_b.edges_nearest(y.face, x.face)))
            && rims_a().is_some()
            && rims_b().is_some()
        {
            *aside = [true; 2];
            return Ok(None);
        }
        let inner = inner_gap(heap, &pa, &pb);
        if inner > lo {
            *aside = [true; 2];
            if inner >= best.upper {
                return Ok(None);
            }
            lo = inner;
        }
        if lo <= enough {
            lo = lo.max(lower(&pa, &pb));
            // a sphere's or ring torus's points all at its radius from a point or circle, a cylinder's or cone's on
            // one side of what stands in it or about it: closes in one read what cells close only one by one, such
            // as two linked rings ([`tube`]) or a rod leaned by a hair in a ring ([`wall`])
            if lo < best.upper
                && let Some(g) = heap
                    .tubes
                    .gap(&pa, &pb, heap.queued >= late, budget, stop)?
            {
                let round = ROUND * (scale(&pa.bx()) + scale(&pb.bx()));
                lo = lo.max(g * (1.0 - ROUND) - round);
            }
            if lo <= enough
                && lo < best.upper
                && let Some(g) = heap.discs.gap(&pa, &pb, budget, stop)?
            {
                let round = ROUND * (scale(&pa.bx()) + scale(&pb.bx()));
                lo = lo.max(g * (1.0 - ROUND) - round);
            }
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
        heap.queued += 1;
        Ok(Some(lo))
    };
    let mut best = Best {
        upper: f64::INFINITY,
        witness: None,
    };
    let mut axis = Axis::default();
    // the pairs not queued yet bound nothing where the budget or the stop ends it here
    let started_all = tops_a.iter().try_for_each(|&pa| {
        tops_b.iter().try_for_each(|&pb| {
            push(&mut heap, &mut aside, pa, pb, 0.0, &best, &mut axis, budget).map(|_| ())
        })
    });
    if let Err(e) = started_all {
        let gap = Bracket::new(0.0, f64::INFINITY).ok_or(ContactError::Query(
            BodyqError::Defect(BodyqDefect::NoBoundary),
        ))?;
        return Err(cut(e, Found { gap, witness: None }));
    }
    // once a pair is set aside on a body's side, that body's edges stand for its faces'
    // boundaries: each against the other body's tops and, once both sides are, the other
    // body's edges (each pair pushed once)
    let mut rimmed = [false, false];
    // the sides whose edges are all in the search, with every pair they were set aside for
    let covered = [OnceCell::new(), OnceCell::new()];
    let mut add_rims = |heap: &mut Queue<'a>,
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
                // (only now: the edges of the one side may still have needed the other's, and a call cut short
                // leaves both as they were before it)
                for (done, c) in rimmed.iter().zip(&covered) {
                    if *done {
                        c.get_or_init(|| ());
                    }
                }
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
                (edges_a(), tops_b, other_rimmed.then(edges_b))
            } else {
                (edges_b(), tops_a, other_rimmed.then(edges_a))
            };
            // (a side is set aside only where its edges are all boxed, so both are there)
            let theirs = theirs.flatten().unwrap_or_default();
            for &e in mine.unwrap_or_default() {
                budget.charge(1)?;
                let others = tops.iter().chain(theirs);
                for &o in others {
                    if first {
                        push(heap, aside, e, o, 0.0, best, axis, budget)?;
                    } else {
                        push(heap, aside, o, e, 0.0, best, axis, budget)?;
                    }
                }
            }
        }
    };
    let most_of = |tops: &[Part<'a>]| tops.iter().map(size).fold(0.0, f64::max);
    let reach = most_of(tops_a) + most_of(tops_b);
    // the least lower bound of a pair that cannot be cut finer
    let mut stuck = f64::INFINITY;
    // each body's cells' sides, kept for the search
    let (mut sides_a, mut sides_b) = (Sides::default(), Sides::default());
    let mut ends = [Ends::default(), Ends::default()];
    // how the witnesses between each two faces or edges have fared
    let mut turns: BTreeMap<[Option<Source>; 2], Turns> = BTreeMap::new();
    let began = budget.used();
    let mut held: Option<Held> = None;
    let reached = |heap: &Queue<'a>, best: &Best, stuck: f64| {
        let floor = heap.least().min(stuck).min(best.upper);
        Bracket::new(floor, best.upper).map(|gap| Found {
            gap,
            witness: best.witness,
        })
    };
    let kept = [OnceCell::new(), OnceCell::new()];
    // how far an edge not in the search yet may stand off the faces that are, on each side
    let astray = || -> [f64; 2] {
        core::array::from_fn(|i| match (covered.get(i), kept.get(i), strays.get(i)) {
            (Some(done), Some(kept), Some(of)) if done.get().is_none() => {
                *kept.get_or_init(|| of.off())
            }
            _ => 0.0,
        })
    };
    // what is proved of the edges too
    let with_edges = |now: Found| -> Found {
        let strays = astray();
        if strays == [0.0; 2] {
            return now;
        }
        let lower = less_strays(now.gap.lower(), strays);
        let gap = Bracket::new(lower, now.gap.upper()).unwrap_or(now.gap);
        Found { gap, ..now }
    };
    // perf: a width under what the edges may stand off is never met by the faces alone, whose cells close slowly on
    // a net, so the edges come in at once (row PF8153)
    if let Aim::Width(w) = aim
        && astray().iter().sum::<f64>() > w
    {
        for (i, off) in astray().into_iter().enumerate() {
            let boxed = off > 0.0 && if i == 0 { edges_a() } else { edges_b() }.is_some();
            if boxed && let Some(f) = aside.get_mut(i) {
                *f = true;
            }
        }
    }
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
        // the bounds are rounded by a few ulps of the coordinates each way: a bracket that
        // narrow is as narrow as this arithmetic makes it, and cutting finer only adds pairs
        let finest = now.gap.upper().is_finite()
            && now.gap.width() <= 4.0 * ROUND * (reach + now.gap.upper());
        let over =
            met(aim, &now.gap) || finest || (heap.pairs.is_empty() && !heap.spilled.is_finite());
        // nor does it narrow where a bound's own rounding holds it wider than that (watched once a witness is found)
        let mut stays = false;
        if !over
            && now.gap.upper().is_finite()
            && now.gap.width() <= NEAR_ROUNDING * ROUND * (reach + now.gap.upper())
        {
            let used = budget.used().saturating_sub(began);
            let next = used.saturating_mul(4).max(used.saturating_add(HELD_FIRST));
            let width = now.gap.width();
            let compared = held.get_or_insert(Held { next, width });
            if used >= compared.next {
                stays = width > 0.75 * compared.width;
                *compared = Held { next, width };
            }
        }
        if over || stays {
            let proved = with_edges(now);
            if met(aim, &proved.gap) {
                return Ok(proved);
            }
            // perf: the edges that may stand off their faces, against all of the other side, where the faces alone
            // do not settle the aim for them
            let mut more = false;
            for (i, off) in astray().into_iter().enumerate() {
                let boxed = off > 0.0 && if i == 0 { edges_a() } else { edges_b() }.is_some();
                if boxed && let Some(f) = aside.get_mut(i) {
                    *f = true;
                    more = true;
                }
            }
            if more {
                match add_rims(&mut heap, &mut aside, &mut push, &best, &mut axis, budget) {
                    Ok(()) => {
                        // (the bracket is another one with them, and is watched afresh)
                        held = None;
                        continue;
                    }
                    // (`now` holds none of the edges queued since: what was proved without them stands)
                    Err(e) => return Err(cut(e, proved)),
                }
            }
            return Err(ContactError::Short {
                reached: proved,
                why: Short::Precision,
            });
        }
        if heap.spilled.is_finite() {
            let limit = u64::try_from(most).unwrap_or(u64::MAX);
            return Err(ContactError::Short {
                reached: with_edges(now),
                why: Short::Exhausted(Exhausted { limit }),
            });
        }
        let Some(mut top) = heap.pairs.pop() else {
            return Err(ContactError::Short {
                reached: with_edges(now),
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
            // a pair queued before the search asked where its faces come nearest goes back at that bound, uncut
            if inner_gap(&mut heap, &top.a, &top.b) > top.lower {
                push(
                    &mut heap, &mut aside, top.a, top.b, top.lower, &best, &mut axis, budget,
                )?;
                return Ok(());
            }
            // where the two faces' own bound is met, looked at: beside a wall it nearly follows, a start moves by the
            // gap's share of the radius a round, and ends short. A place on a rim only once the search runs late: where
            // a whole ruling is as near, a depth is read from a point between the rims (`scx_boolean::interference`)
            if let Some(at) = heap.tubes.place(&top.a, &top.b, heap.queued >= late) {
                witness_at(at, &top.a, &top.b, &mut best, &mut ends, budget, stop)?;
            }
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
            // An edge with its trims goes first, however small it is beside the other: its bound is the edge's less the
            // gap, which no cut of the other part betters once the edge's own is met (a cope's rim against the seam
            // of a tube 400 long had the seam cut 37 000 times).
            let whole = |p: &Part<'_>| matches!(p, Part::Rim(_));
            let bigger_a = match (whole(&top.a), whole(&top.b)) {
                (true, _) => true,
                (_, true) => false,
                _ => top.a.bx().max_length() >= top.b.bx().max_length(),
            };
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
                let Some(kids) = split(part, body, budget, sides, stop)? else {
                    continue;
                };
                let mut open = false;
                for k in kids {
                    let (ka, kb) = if split_a { (k, top.b) } else { (top.a, k) };
                    let lower = push(
                        &mut heap, &mut aside, ka, kb, top.lower, &best, &mut axis, budget,
                    )?;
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
            return Err(cut(e, with_edges(now)));
        }
    }
}

/// The pairs a search holds, the least bound first, at most `most` of them.
struct Queue<'a> {
    pairs: BinaryHeap<Pair<'a>>,
    most: usize,
    /// The least lower bound of a pair there was no room for, infinite where there is none.
    spilled: f64,
    /// The pairs made, those there was no room for among them: each takes its number from it.
    queued: u64,
    /// How near the faces of the pairs come away from their edges, asked once many are made ([`NESTED_AFTER`]).
    nested: nested::Nested,
    /// The tube bounds of the faces and edges of the pairs ([`tube`]).
    tubes: tube::Tubes,
    /// The discs of their plane faces, for a cap beside another plane face.
    discs: profile::Discs,
}

impl<'a> Queue<'a> {
    fn new(most: usize) -> Self {
        Self {
            pairs: BinaryHeap::new(),
            most,
            spilled: f64::INFINITY,
            queued: 0,
            nested: nested::Nested::default(),
            tubes: tube::Tubes::default(),
            discs: profile::Discs::default(),
        }
    }

    /// Queues `p`, or keeps its bound alone where the queue is full: asked before the heap grows, so it
    /// never holds more, nor room for more.
    fn push(&mut self, p: Pair<'a>) {
        if self.pairs.len() < self.most {
            self.pairs.push(p);
        } else {
            self.spilled = self.spilled.min(p.lower);
        }
    }

    /// The least lower bound of all the pairs given it and not taken off.
    fn least(&self) -> f64 {
        let first = self.pairs.peek().map_or(f64::INFINITY, |p| p.lower);
        first.min(self.spilled)
    }
}

/// The most pairs a search holds at once, whatever its budget: 1.2 GB of them, where `2^28` units
/// would take over 40. A pair past them is not queued: its bound counts in the bracket's lower end, and
/// the search ends with that bracket as one whose budget ran out. The pin's `MAX_CONTACT_PAIRS`
/// is `2^18`.
const MOST_WAITING: usize = 1 << 22;

/// The width, in [`ROUND`]s of the coordinates, under which a bracket is watched ([`Held`]).
const NEAR_ROUNDING: f64 = 1024.0;

/// What is left of the lower bound `lower` for edges that may stand off by `strays` on the two sides: rounded down, 0 where
/// they may stand off further, or without a limit.
fn less_strays(lower: f64, [a, b]: [f64; 2]) -> f64 {
    if !(a.is_finite() && b.is_finite()) {
        return 0.0;
    }
    (Ivl::from(lower) - (Ivl::from(a) + Ivl::from(b)))
        .lo
        .max(0.0)
}

/// The least work between two looks at a watched bracket ([`Held`]).
const HELD_FIRST: u64 = 4096;

/// The pairs a search queues after those it starts from before it asks whether two faces come nearest at an edge
/// ([`nested`]). The edges cost a few hundred pairs, more than a straight pin takes in all, whose walls part by their
/// own bounds; a leaning one takes tens of thousands without them (issue 521). A search that ends sooner is as it was.
const NESTED_AFTER: u64 = 384;

/// A watched bracket (row PF8118): one near its rounding, [`NEAR_ROUNDING`], when last looked at.
/// The bounds are padded for the rounding of what they are worked out from. Where that pad is wider
/// than the bracket [`search`] ends at and the nearest points form a line, the pairs along the line
/// are all bounded by it, and cutting them only adds pairs: two posts side by side ran past
/// 300 s and 7 GB. So each time the work since the search began is four times what it was, the
/// bracket must be a quarter narrower, else the search ends [`Short::Precision`] with it. While a
/// bracket is not held so, cutting every pair in quarters is four times the work and at least
/// halves it: the bounds close in first order in a part's size or better. A resource policy, not a
/// proof that no cut would narrow it. A wider bracket is not watched: its least bound may wait for
/// large parts to be cut, and an aim that wide is met in time.
struct Held {
    /// The work since the search began at which the bracket is next compared.
    next: u64,
    /// Its width when last compared.
    width: f64,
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

/// A face or an edge, or the trim of a face along an edge.
type Source = (Entity, Option<EdgeId>);

/// The face, edge or trim a cell or piece is of; `None` for a node and a probe.
fn source(p: &Part<'_>) -> Option<Source> {
    match p {
        Part::Cell(c) => Some((Entity::Face(c.face.id()), None)),
        Part::Piece(Piece {
            of: Of::Edge(e), ..
        }) => Some((Entity::Edge(e.id()), None)),
        Part::Trim(t) => Some((Entity::Face(t.face().id()), Some(t.edge().id()))),
        _ => None,
    }
}

/// The parts `part` of `body` splits into: a node's two children or, for a leaf, its
/// faces' cells; a cell's quarters; a piece's or a trim's halves; an edge with trims into its own piece
/// and theirs. `None` for a cell or piece that
/// cannot be cut, or of which some part has no box: the parts together cover it, or it stays.
fn split<'a>(
    part: &Part<'a>,
    body: Option<&'a Brep>,
    budget: &mut Budget,
    sides: &mut Sides<'a>,
    stop: &Stop,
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
        // perf: where a trim may stand off its edge, three pieces for one from here on, for the pairs that
        // no bound on them together parts
        Part::Rim(r) => {
            if let Some(body) = body
                && let Some(r) = sides.measured(r, body.resolution().zone(), budget, stop)?
            {
                return Ok(Some(vec![Part::Rim(r)]));
            }
            let parts = r.parts();
            budget.charge(parts.as_ref().map_or(1, |p| p.len() as u64))?;
            Ok(parts)
        }
        Part::Trim(t) => {
            budget.charge(2)?;
            Ok(t.halves().map(|h| h.map(Part::Trim).to_vec()))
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
                let Some(k) = hulled(e.of, (c, lo, hi)) else {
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
    let from = closest.witness.map_or(Point3::ORIGIN, |w| w.a.point);
    if separated(a, b, normals, (from, tol), budget, stop)? {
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
        let p = v.point();
        if material(y, p, budget, stop)? == Some(true) && !on_at_reach([x, y], p, budget, stop)? {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Whether `p` of the first body is within the reach at which two places are one ([`coincident_at`])
/// of a face of the second, at the largest coordinate of the two: a corner drawn exactly the
/// resolution under a face is on it, though it reads a rounding deeper.
fn on_at_reach(
    [x, y]: [&Brep; 2],
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BodyqError> {
    // a stop since the vertex was classified is not answered with an overlap
    stop.check()?;
    let own = p.to_vec().max_dimension();
    let far = y.bounding_box().map_or(own, |bx| own.max(scale(&bx)));
    let Some(near) = Extent3d::from_point(p).and_then(|q| q.expanded(coincident_at([x, y], far)))
    else {
        return Ok(false);
    };
    let faces = faces_near(y, near, &mut metered(budget, stop))?;
    for face in faces {
        // the outline is read for the face's box
        pay_outline(face, &mut metered(budget, stop))?;
        let size = face.bounding_box().map_or(own, |bx| own.max(scale(&bx)));
        let foot = face_foot(face, p, budget, stop)?;
        if matches!(foot.side, Some(UvSide::Inside | UvSide::Near))
            && foot.distance <= coincident_at([x, y], size)
        {
            return Ok(true);
        }
    }
    Ok(false)
}

/// The faces of `body` whose box meets `near`, and those with no box, in id order, so that what is paid
/// for them doesn't hang on the tree. `pay` is asked before each box of the walk, those that turn out not
/// to meet `near` too, and once more when it is over. The search for the nearest points has read the
/// body's tree before.
fn faces_near<'a>(
    body: &'a Brep,
    near: Extent3d,
    pay: Pay<'_>,
) -> Result<Vec<Face<'a>>, BodyqError> {
    let mut ids = Vec::new();
    body.walk_faces_meeting(near, &mut *pay, |f| ids.push(f.id()))?;
    pay(ids.len())?;
    ids.sort_unstable();
    Ok(ids.into_iter().filter_map(|id| body.face(id)).collect())
}

/// Pays for the loops and uses of `face`, each loop asked for before its length is read.
fn pay_outline(face: Face<'_>, pay: Pay<'_>) -> Result<(), BodyqError> {
    for l in face.loops() {
        pay(1)?;
        pay(l.uses().len())?;
    }
    Ok(())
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

/// Whether a plane keeps the two boundaries apart to within `tol`, or to within the reach at which two
/// places are one ([`at_reach`], measured from `from`) where they are past it by a rounding: tried along the
/// witness's normals, then the normals of the flat faces of each body near the other, a net in a plane
/// among them: which faces hold the witness depends on the order the pairs were searched in.
fn separated(
    a: &Brep,
    b: &Brep,
    normals: Option<[Vec3; 2]>,
    (from, tol): (Point3, f64),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BodyqError> {
    let mut dirs: Vec<Vec3> = normals.map_or_default(|n| n.to_vec());
    for (x, y) in [(a, b), (b, a)] {
        let near = y.bounding_box().and_then(|bx| bx.expanded(tol));
        let faces: Vec<Face<'_>> = match near {
            Some(bx) => faces_near(x, bx, &mut metered(budget, stop))?,
            None => x.faces_by(metered(budget, stop))?,
        };
        for f in faces {
            stop.check()?;
            let net = match f.surface() {
                Surface::Plane(_) => None,
                Surface::Nurbs(s) => {
                    budget.charge(s.points().points().len() as u64)?;
                    Some(s)
                }
                _ => continue,
            };
            let Some(uv) = f.uv_box() else { continue };
            let Some(n) = f.surface().normal(uv.mid(), crate::geom::ABOVE) else {
                continue;
            };
            let n = n.as_vec();
            let flat = match net {
                None => true,
                Some(s) => {
                    let up = hull_reach(s, uv, n);
                    stop.check()?;
                    let down = hull_reach(s, uv, -n);
                    matches!((up, down), (Some(up), Some(down)) if up + down <= tol)
                }
            };
            if flat {
                dirs.push(n);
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
        stop.check()?;
        let Some(n) = n.normalized().map(UnitVec3::as_vec) else {
            continue;
        };
        budget.charge(tried.len() as u64)?;
        if tried
            .iter()
            .any(|t| (n - *t).length().min((n + *t).length()) * reach <= tol)
        {
            continue;
        }
        tried.push(n);
        for n in [n, -n] {
            let hi_a = support(a, n, budget, stop)?;
            let lo_b = -support(b, -n, budget, stop)?;
            let over = hi_a - lo_b;
            // read from the origin the heights may be out by more than the reach allows, so any pair
            // that reads less than twice `tol` in is measured again
            if over <= tol
                || (over <= 2.0 * tol
                    && at_reach([a, b], n, [hi_a, lo_b], (from, tol), budget, stop)?)
            {
                // a stop during the last reading is not answered with a separation
                stop.check()?;
                return Ok(true);
            }
        }
    }
    Ok(false)
}

/// How far apart two places of `bodies` may stand and be one, their largest coordinate `size`: the
/// reach the Full check reads a crossing past ([`coincidence_reach_3d`]).
fn coincident_at(bodies: [&Brep; 2], size: f64) -> f64 {
    let [x, y] = bodies
        .map(|b| coincidence_reach_3d(b.resolution(), Accuracy::ZERO, Accuracy::ZERO, size).mm());
    x.max(y)
}

/// Whether two bodies whose heights along `n` read more than `tol` into each other, the first up to
/// `hi_a` and the second down to `lo_b`, are no further in than the reach at which two places are one
/// ([`coincident_at`]) at the largest coordinate of the faces that do it: those of the first past
/// `lo_b` by more than `tol`, and those of the second below `hi_a` by more. Two bodies drawn exactly
/// the resolution into each other are that and a rounding of these coordinates; how far out the rest
/// of either body lies has no part in it. The Full check asks at the largest coordinate of the whole
/// body, so it allows this much and may allow more.
///
/// The faces are measured again from `from`, a point near them, each difference taken before it is
/// multiplied ([`top_from`]): read from the origin their heights are rounded by about as much as is
/// asked. What a net's hull is rounded by still counts against it, and a pair it leaves past the reach
/// is not told.
fn at_reach(
    [a, b]: [&Brep; 2],
    n: Vec3,
    [hi_a, lo_b]: [f64; 2],
    (from, tol): (Point3, f64),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BodyqError> {
    let mut size: f64 = 0.0;
    let mut over = Ivl::from(0.0);
    for (x, n, floor) in [(a, n, lo_b + tol), (b, -n, tol - hi_a)] {
        let mut past = Vec::new();
        each_height(x, n, floor, budget, stop, |f, hi| {
            if hi > floor {
                past.push(f);
            }
            floor
        })?;
        let mut top = f64::NEG_INFINITY;
        for f in past {
            let poles = match f.surface() {
                Surface::Nurbs(s) => s.points().points().len(),
                _ => 1,
            };
            let mut pay = metered(budget, stop);
            pay(poles)?;
            // the outline is read for the face's box
            pay_outline(f, &mut pay)?;
            // a face with no box says nothing of how far out it is
            size = size.max(f.bounding_box().map_or(0.0, |bx| scale(&bx)));
            top = top.max(top_from(f, n, from, &mut pay)?);
        }
        // the heights of the rest are within `tol` of all the other body's
        if top == f64::NEG_INFINITY {
            return Ok(true);
        }
        over = over + Ivl::from(top);
    }
    Ok(over.hi <= coincident_at([a, b], size))
}

/// A certified upper bound on `n . (p - from)` over `face`. A plane's is the greatest of its box's
/// corners, summed exactly; a net's is [`net_top_from`]; a cylinder's or a cone's is by its axis
/// ([`round_range_from`]); any other face's is its height ([`top_of`]) less that of `from`.
fn top_from(face: Face<'_>, n: Vec3, from: Point3, pay: Pay<'_>) -> Result<f64, BodyqError> {
    let far = || {
        let at = [n.x * from.x, n.y * from.y, n.z * from.z];
        let round = ROUND * at.map(f64::abs).iter().sum::<f64>();
        top_of(face, n) - at.iter().sum::<f64>() + round
    };
    let Some(uv) = face.uv_box() else {
        return Ok(f64::INFINITY);
    };
    Ok(match face.surface() {
        Surface::Plane(p) => {
            let (f, n) = (p.frame(), vec3(n));
            let foot = dot3(&difference3(f.origin(), from), &n);
            let along = |x: UnitVec3| dot3(&vec3(x.as_vec()), &n);
            let (x, y) = (along(f.x()), along(f.y()));
            let at = |u: f64, v: f64| {
                let out = Expansion::of(u).mul(&x).add(&Expansion::of(v).mul(&y));
                let top = foot.add(&out).enclosure().hi;
                if top.is_nan() { f64::INFINITY } else { top }
            };
            let (lo, hi) = (uv.min(), uv.max());
            [(lo.x, lo.y), (lo.x, hi.y), (hi.x, lo.y), (hi.x, hi.y)]
                .into_iter()
                .fold(f64::NEG_INFINITY, |top, (u, v)| top.max(at(u, v)))
        }
        Surface::Nurbs(s) => {
            if let Some(top) = net_top_from(s, uv, n, from, pay)? {
                top
            } else {
                pay(1)?;
                far()
            }
        }
        _ => round_range_from(face, n, from).map_or_else(far, |r| r.hi.min(far())),
    })
}

/// [`top_from`] over the net `s` on `uv`: `from` is taken off its control points first, and the patches
/// are cut at `uv`'s own ends, so what they are rounded by goes with how far the points lie from
/// `from` and not from the origin, and nothing of the net past the face counts. `None` where `uv`
/// reaches past the net or a patch has no hull. The caller has paid for the control points; `pay` is asked
/// between blocks of them, and for the points of each patch before it is cut.
fn net_top_from(
    s: &NurbsSurface<3>,
    uv: Extent2d,
    n: Vec3,
    from: Point3,
    pay: Pay<'_>,
) -> Result<Option<f64>, BodyqError> {
    if !uv.is_contained_by(&s.domain(), 0.0) {
        return Ok(None);
    }
    let (n, from) = (n.to_array(), from.to_array());
    let along = |p: [f64; 3]| -> f64 { p.iter().zip(n).map(|(p, n)| (p * n).abs()).sum() };
    let mut round: f64 = 0.0;
    let poles = s.points();
    let mut near = Vec::with_capacity(poles.points().len());
    for block in poles.points().chunks(NET_BLOCK) {
        pay(0)?;
        for &p in block {
            let [x, y, z] = p;
            let [a, b, c] = from;
            let q = [x - a, y - b, z - c];
            // each difference, and its product with a weight, is rounded once; a rational net's own
            // point is its weighted one, divided by the weight
            let own = if s.weights().is_some() { along(p) } else { 0.0 };
            round = round.max(f64::EPSILON * (along(q) + own));
            near.push(q);
        }
    }
    let Some(near) = Net::new(poles.nrows(), poles.ncols(), near)
        .ok()
        .and_then(|near| s.with_points(near).ok())
    else {
        return Ok(None);
    };
    let spans = |axis: ParamAxis, lo: f64, hi: f64| {
        spans_within(&near, axis, lo, hi, near.knots(axis).len())
    };
    let (Some(us), Some(vs)) = (
        spans(ParamAxis::U, uv.x_min(), uv.x_max()),
        spans(ParamAxis::V, uv.y_min(), uv.y_max()),
    ) else {
        return Ok(None);
    };
    let size = (near.degree(ParamAxis::U) + 1) * (near.degree(ParamAxis::V) + 1);
    let mut top = f64::NEG_INFINITY;
    for &(su, a, b) in &us {
        for &(sv, c, d) in &vs {
            pay(size)?;
            let hull = patch_on(&near, su, sv, Point2::new(a, c), Point2::new(b, d))
                .and_then(|patch| Hull::of(&patch, 0.0));
            let Some(hull) = hull else {
                return Ok(None);
            };
            top = top.max(hull.range_along(Vec3::from_array(n)).hi);
        }
    }
    // no span of any width holds nothing to bound
    Ok((top > f64::NEG_INFINITY).then_some(top + round))
}

/// A certified upper bound on `n . p` over the boundary of `body`: the greatest of its
/// faces' ([`each_height`]). Infinite when a face cannot be ranged.
fn support(body: &Brep, n: Vec3, budget: &mut Budget, stop: &Stop) -> Result<f64, BodyqError> {
    let mut best = f64::NEG_INFINITY;
    each_height(body, n, best, budget, stop, |_, hi| {
        best = best.max(hi);
        best
    })?;
    Ok(best)
}

/// A certified upper bound on `n . p` over each face of `body` that may reach past `floor`, by
/// [`Surface::range_along`] over its uv box, told to `each` with the face. `each` gives the floor from there on; the face tree skips what cannot reach past it.
fn each_height<'a>(
    body: &'a Brep,
    n: Vec3,
    mut floor: f64,
    budget: &mut Budget,
    stop: &Stop,
    mut each: impl FnMut(Face<'a>, f64) -> f64,
) -> Result<(), BodyqError> {
    let range = |face: Face<'a>, budget: &mut Budget| -> Result<f64, BodyqError> {
        stop.check()?;
        budget.charge(1)?;
        Ok(top_of(face, n))
    };
    let tree = body.face_tree();
    for &id in tree.unboxed() {
        if let Some(f) = body.face(id) {
            floor = each(f, range(f, budget)?);
        }
    }
    let reach = |bx: &Extent3d| bx.span_along(Point3::ORIGIN, n)[1] + ROUND * scale(bx);
    let mut stack: Vec<FaceNode<'_>> = tree.root().into_iter().collect();
    while let Some(node) = stack.pop() {
        if reach(&node.bounding_box()) <= floor {
            continue;
        }
        if let Some(kids) = node.children() {
            stack.extend(kids);
            continue;
        }
        for &(id, bx) in node.faces() {
            if reach(&bx) <= floor {
                continue;
            }
            if let Some(f) = body.face(id) {
                floor = each(f, range(f, budget)?);
            }
        }
    }
    Ok(())
}

/// A certified upper bound on `n . p` over `face`; infinite where it cannot be ranged.
fn top_of(face: Face<'_>, n: Vec3) -> f64 {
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
        // a cylinder's or a cone's by its axis: along it the range over the uv box is loose
        // where the body lies at an angle to the coordinates
        _ => round_range_along(face, n).map_or(f64::INFINITY, |r| r.hi),
    };
    hi.min(round)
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

    use super::*;
    use scx_brep::Document;
    use scx_curve::{Circle, Circle2, Curve2, Line, Line2};
    use scx_num::budget::Exhausted;
    use scx_num::cert::{Basis, Cert, Claim, Method, Owed, Reads, Recorded};
    use scx_num::frame::{Frame, Sense};
    use scx_num::math::Affine;
    use scx_num::units::{Accuracy, Length};
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_surface::{Cylinder, Procedural, Revolution, Torus};
    use scx_testkit::bodies::made::{block, cylinder};
    use scx_testkit::bodies::{Kind, generate};
    use std::sync::Arc;
    use std::sync::atomic::{AtomicBool, Ordering};

    /// A corner in the middle of a box is near none of its faces: the search that finds none asks the stop
    /// and pays for the box it looked at all the same (issue 3991).
    #[test]
    fn a_corner_near_no_face_is_paid_for_and_stopped() {
        let up = |o: f64| Frame::new(Point3::new(o, o, o), Vec3::Z, Vec3::X).unwrap();
        let boxed = |o: f64, size: f64| {
            let size = [Length::from_mm(size); 3];
            block(&up(o), size, &Document::default()).unwrap().body
        };
        let (x, y) = (boxed(10.0, 30.0), boxed(0.0, 20.0));
        let p = Point3::new(10.0, 10.0, 10.0);
        let ask = |limit: u64, stop: &Stop| {
            let mut budget = Budget::new(limit);
            let got = on_at_reach([&x, &y], p, &mut budget, stop);
            (got, budget.used())
        };
        let (got, used) = ask(1000, &Stop::new());
        assert!(!got.unwrap());
        assert!(used > 0);
        assert!(!ask(used, &Stop::new()).0.unwrap());
        for grant in 0..used {
            let got = ask(grant, &Stop::new()).0;
            assert!(matches!(got, Err(BodyqError::Exhausted { .. })), "{grant}");
        }
        let stop = Stop::new();
        stop.set();
        let got = ask(1000, &stop).0;
        assert!(matches!(got, Err(BodyqError::Cancelled)));
        let mut budget = Budget::new(5_000_000);
        let got = vertices_in(&x, &y, &mut budget, &stop);
        assert!(matches!(got, Err(BodyqError::Cancelled)));
    }

    /// Where many faces meet in one point, each is paid for before it is listed: with no grant none is come
    /// to, four times the faces cost about four times the work, and a stop set within the walk ends it at
    /// the next box (issue 3991).
    #[test]
    fn a_crowd_of_faces_at_a_point_is_paid_for_as_it_is_walked() {
        let mut work = Vec::new();
        for n in [64, 256] {
            let made = generate(Kind::Cone, 0, n).unwrap();
            let doc = Document::default();
            let y = made.draft.finish(&doc).map_err(|u| u.cause).unwrap().0;
            let tip = Point3::new(0.0, 0.0, 1.0);
            let near = Extent3d::from_point(tip).unwrap().expanded(1e-5).unwrap();
            // the tree is read before, as the search for the nearest points does
            assert_eq!(y.faces_meeting(near).len(), n);

            let mut asked = 0;
            let found = faces_near(&y, near, &mut |units| {
                asked += units;
                Ok(())
            });
            let ids: Vec<FaceId> = found.unwrap().iter().map(|f| f.id()).collect();
            assert_eq!(ids.len(), n);
            assert!(ids.is_sorted());
            assert!(asked >= 2 * n, "{asked} for {n}");
            work.push(asked);

            let mut budget = Budget::new(0);
            let got = on_at_reach([&y, &y], tip, &mut budget, &Stop::new());
            assert!(matches!(got, Err(BodyqError::Exhausted { .. })));

            // the stop is set at the `at`th look: the walk asks once more and no further
            for at in [1, n / 2, n] {
                let (stop, mut looks) = (Stop::new(), 0);
                let got = faces_near(&y, near, &mut |_| {
                    stop.check()?;
                    looks += 1;
                    if looks == at {
                        stop.set();
                    }
                    Ok(())
                });
                assert!(matches!(got, Err(BodyqError::Cancelled)), "{at} of {n}");
                assert_eq!(looks, at);
            }
        }
        let [few, many] = work[..] else {
            panic!("{work:?}")
        };
        assert!(3 * few < many && many < 5 * few, "{few} and {many}");
    }

    /// A net measured again asks between blocks of its points and before each patch, and a stop there comes
    /// out as itself: it is no height (issue 3991).
    #[test]
    fn a_stop_while_a_net_is_measured_again_is_no_height() {
        let n = 40;
        let points = (0..n * n).map(|k| [f64::from(k / n), f64::from(k % n), 2.0]);
        let size = usize::try_from(n).unwrap();
        let points = Net::new(size, size, points.collect()).unwrap();
        let knots = || {
            let inner = (0..n).map(f64::from);
            let ends = [0.0, f64::from(n - 1)];
            let all = std::iter::once(ends[0]).chain(inner).chain([ends[1]]);
            KnotVector::new(1, all.collect()).unwrap()
        };
        let net = NurbsSurface::new(knots(), knots(), points, None).unwrap();
        let uv = net.domain();
        let from = Point3::new(0.0, 0.0, 1.0);
        let mut looks = 0;
        let whole = net_top_from(&net, uv, Vec3::Z, from, &mut |_| {
            looks += 1;
            Ok(())
        });
        let whole = whole.unwrap().unwrap();
        assert!((1.0..1.0 + 1e-12).contains(&whole), "{whole}");
        let blocks = (size * size).div_ceil(NET_BLOCK);
        assert_eq!(looks, blocks + (size - 1) * (size - 1));
        for at in [1, blocks, blocks + 1, looks] {
            let mut left = at;
            let got = net_top_from(&net, uv, Vec3::Z, from, &mut |_| {
                left -= 1;
                if left == 0 {
                    return Err(BodyqError::Cancelled);
                }
                Ok(())
            });
            assert!(matches!(got, Err(BodyqError::Cancelled)), "look {at}");
        }
    }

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
                [Strays {
                    body: None,
                    faces: None,
                }; 2],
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
            let kids = split(
                &whole,
                None,
                &mut Budget::new(10),
                &mut Sides::default(),
                &Stop::new(),
            )
            .unwrap();
            assert_eq!(kids.map(|k| k.len()), parts, "{end}");
        }
    }

    /// A search with room for a few pairs ends as out of work with a bracket that holds the gap: the
    /// pairs it had no room for count in it, those it starts from too.
    #[test]
    fn a_full_heap_ends_the_search_with_a_true_bracket() {
        let at = |x: f64, y: f64| Frame::new(Point3::new(x, y, 0.0), Vec3::Z, Vec3::X).unwrap();
        let rod = |x: f64, y: f64| {
            let (r, h) = (Length::from_mm(5.0), Length::from_mm(10.0));
            let body = cylinder(&at(x, y), r, h, &Document::default())
                .unwrap()
                .body;
            crate::nurbs_twin(&body, &[]).unwrap().body
        };
        let (a, b) = (rod(100.0, 0.0), rod(109.0, 9.0));
        let all = |b: &Brep| b.faces().map(Face::id).collect::<Vec<_>>();
        let (fa, fb) = (all(&a), all(&b));
        let (ta, tb) = (tops(&a, Some(&fa)).unwrap(), tops(&b, Some(&fb)).unwrap());
        let want = 162.0_f64.sqrt() - 10.0;
        for most in [1, 4, 64, 1000] {
            let mut budget = Budget::new(1_000_000);
            let ended = search_within(
                Some(&a),
                &b,
                &ta,
                &tb,
                &|| rims(&a, Some(&fa)),
                &|| rims(&b, Some(&fb)),
                [(&a, &fa), (&b, &fb)].map(|(x, faces)| Strays {
                    body: Some(x),
                    faces: Some(faces.as_slice()),
                }),
                Aim::Width(1e-9),
                &mut budget,
                &Stop::new(),
                most,
            );
            let Err(ContactError::Short {
                reached,
                why: Short::Exhausted(Exhausted { limit }),
            }) = ended
            else {
                panic!("{most} pairs are not enough");
            };
            assert_eq!(limit, u64::try_from(most).unwrap());
            let gap = reached.gap;
            assert!(
                gap.lower() <= want && want <= gap.upper() + 1e-12,
                "{most}: {gap:?}"
            );
        }
    }

    /// A search that ends early, for want of room or work or stopped, states no more than is proved of the edges: a wall of
    /// radius 20 with its seam 5.5e-7 out, and a box touching the seam. The wall's own cells are 5.5e-7 from the box,
    /// which was the lower end given (rows PF8118 and PF7697 joined, PF8153).
    #[test]
    fn a_search_that_ends_early_states_no_gap_to_edges_it_has_not_searched() {
        let doc = Document::default();
        let [_, _, (_, proof)] = records();
        let inner = post(20.0);
        let wall = inner
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
            .unwrap()
            .id();
        let seam = inner
            .edges()
            .find(|e| {
                let EdgeShape::Curve { curve, .. } = e.shape() else {
                    return false;
                };
                matches!(curve, Curve::Line(_))
            })
            .unwrap()
            .id();
        let mut d = inner.edit();
        let EdgeShape::Curve { curve, .. } = &mut d.edge_mut(seam).unwrap().shape else {
            panic!("the seam is a line");
        };
        let Curve::Line(l) = &*curve else {
            panic!("the seam is a line");
        };
        // (it stands at x = 20)
        *curve = Curve::Line(Line::new(l.origin() + Vec3::X * OFF, l.direction()).unwrap());
        let uses = d.face_mut(wall).unwrap().loops.iter_mut();
        for u in uses.flat_map(|l| &mut l.uses).filter(|u| u.edge == seam) {
            u.bound = Some(Arc::new(proof));
        }
        let (inner, _) = d.finish(&doc).unwrap();
        let at = Frame::new(Point3::new(20.0 + OFF, -0.5, 4.0), Vec3::Z, Vec3::X).unwrap();
        let beside = block(&at, [1.0; 3].map(Length::from_mm), &doc)
            .unwrap()
            .body;
        let (f, g) = ([wall], beside.faces().map(Face::id).collect::<Vec<_>>());
        let (ta, tb) = (
            tops(&inner, Some(&f)).unwrap(),
            tops(&beside, Some(&g)).unwrap(),
        );
        let strays = [(&inner, f.as_slice()), (&beside, g.as_slice())].map(|(x, faces)| Strays {
            body: Some(x),
            faces: Some(faces),
        });
        assert!(strays[0].off() >= OFF);
        let ask = |most: usize, work: u64, stop: &Stop| {
            let ended = search_within(
                Some(&inner),
                &beside,
                &ta,
                &tb,
                &|| rims(&inner, Some(&f)),
                &|| rims(&beside, Some(&g)),
                strays,
                Aim::Against(1.5 * OFF),
                &mut Budget::new(work),
                stop,
                most,
            );
            match ended {
                Ok(found) => (found.gap, None),
                Err(ContactError::Short { reached, why }) => (reached.gap, Some(why)),
                Err(ContactError::Query(e)) => panic!("{most} pairs, {work} units: {e}"),
            }
        };
        for most in [1, 2, 4] {
            let (gap, why) = ask(most, 1_000_000, &Stop::new());
            assert!(matches!(why, Some(Short::Exhausted(_))), "{most} pairs");
            assert!(gap.lower() <= 1e-13, "{most} pairs: {gap:?}");
        }
        for work in 0..64 {
            let (gap, _) = ask(MOST_WAITING, work, &Stop::new());
            assert!(gap.lower() <= 1e-13, "{work} units: {gap:?}");
        }
        let stop = Stop::new();
        stop.set();
        let (gap, why) = ask(MOST_WAITING, 1_000_000, &stop);
        assert!(matches!(why, Some(Short::Stopped)));
        assert!(gap.lower() <= 1e-13, "stopped: {gap:?}");
    }

    /// A search stopped while the edges come in, after one side's and before the other's, states no more than was
    /// proved before the step (t2, review 1259Z). `A` is `[0, 3] x [0, 1]` at z = 0 with its edge at x = 3 raised by
    /// 5.5e-7, `B` is `[2, 3 - 2e-7] x [0, 1]` at that height: the faces are 5.5e-7 apart, the two edges at their right
    /// 2e-7. The first cut of `A` needs `A`'s edges, and those need `B`'s.
    #[test]
    fn a_search_stopped_between_the_two_sides_edges_states_no_gap_to_them() {
        const APART: f64 = 2e-7;
        let doc = Document::default();
        let [(_, mark), ..] = records();
        let made = |at: Point3, size: [f64; 3]| {
            let at = Frame::new(at, Vec3::Z, Vec3::X).unwrap();
            block(&at, size.map(Length::from_mm), &doc).unwrap().body
        };
        let level = |body: &Brep, z: f64| {
            let flat = |f: &Face<'_>| {
                let bx = tops(body, Some(&[f.id()])).unwrap().remove(0).bx();
                (bx.min().z - z).abs() < 1e-9 && (bx.max().z - z).abs() < 1e-9
            };
            body.faces().find(flat).unwrap().id()
        };
        let low = made(Point3::new(0.0, 0.0, -1.0), [3.0, 1.0, 1.0]);
        let top = level(&low, 0.0);
        let at_right = |e: &Edge<'_>| {
            e.uses().any(|u| u.face().id() == top) && whole_edge(*e).unwrap().bx.min().x > 2.9
        };
        let right = low.edges().find(at_right).unwrap().id();
        let mut d = low.edit();
        let EdgeShape::Curve { curve, .. } = &mut d.edge_mut(right).unwrap().shape else {
            panic!("a block's edge is a line");
        };
        let Curve::Line(l) = &*curve else {
            panic!("a block's edge is a line");
        };
        *curve = Curve::Line(Line::new(l.origin() + Vec3::Z * OFF, l.direction()).unwrap());
        let uses = d.face_mut(top).unwrap().loops.iter_mut();
        for u in uses.flat_map(|l| &mut l.uses).filter(|u| u.edge == right) {
            u.bound = Some(Arc::new(mark));
        }
        let (low, _) = d.finish(&doc).unwrap();
        let high = made(Point3::new(2.0, 0.0, OFF), [1.0 - APART, 1.0, 1.0]);
        let (low, high) = ((&low, [top]), (&high, [level(&high, OFF)]));
        let off = |(body, faces): &(&Brep, [_; 1])| trim::stray(body, Some(faces));
        assert_eq!((off(&low), off(&high)), (f64::INFINITY, 0.0));
        let mut over = Vec::new();
        for (low_first, a, b) in [(true, &low, &high), (false, &high, &low)] {
            let (ta, tb) = (
                tops(a.0, Some(&a.1)).unwrap(),
                tops(b.0, Some(&b.1)).unwrap(),
            );
            // the lower end, whether the work ran out, and whether each side's edges were asked for
            let ask = |work: u64| {
                let asked = [AtomicBool::new(false), AtomicBool::new(false)];
                let ended = search(
                    Some(a.0),
                    b.0,
                    &ta,
                    &tb,
                    &|| {
                        asked[0].store(true, Ordering::Relaxed);
                        rims(a.0, Some(&a.1))
                    },
                    &|| {
                        asked[1].store(true, Ordering::Relaxed);
                        rims(b.0, Some(&b.1))
                    },
                    [a, b].map(|(x, faces)| Strays {
                        body: Some(*x),
                        faces: Some(faces.as_slice()),
                    }),
                    Aim::Against(1e-6),
                    &mut Budget::new(work),
                    &Stop::new(),
                );
                let (gap, out) = match ended {
                    Ok(found) => (found.gap, false),
                    Err(ContactError::Short { reached, why }) => {
                        (reached.gap, matches!(why, Short::Exhausted(_)))
                    }
                    Err(ContactError::Query(e)) => panic!("{work} units: {e}"),
                };
                (gap.lower(), out, asked.map(AtomicBool::into_inner))
            };
            let runs: Vec<_> = (0..64).map(ask).collect();
            for (work, (lower, ..)) in runs.iter().enumerate() {
                if *lower > APART + 1e-13 {
                    over.push(format!("low first {low_first}, {work} units: {lower:e}"));
                }
            }
            if !low_first {
                // (the raised block second: the other is set aside first, and its edges alone settle the aim)
                assert!(runs.iter().all(|(.., [_, q])| !q));
                continue;
            }
            // the raised block's four edges, a unit each, are what first asks for the other's: three units past that
            // the last of the four is in, and the other's four are not
            let both = runs.iter().position(|(.., asked)| *asked == [true; 2]);
            let both = both.unwrap();
            let (_, out, [p, q]) = runs[both - 1];
            assert!(
                out && p != q,
                "{both} units: one side's edges are asked for first"
            );
            for (_, out, _) in &runs[both..=both + 3] {
                assert!(out, "{both} units on: between the two sides");
            }
        }
        assert!(over.is_empty(), "{over:#?}");
    }

    /// Two strays whose sum rounds low: in units of 2^-20 mm, 0.5 and 0.5 + 2^-53 off a lower bound of 1 + 2^-52 leave 2^-53, and no more
    /// is stated (t2, review 1257J). None leaves the bound to rounding, and one without a limit leaves 0.
    #[test]
    fn strays_are_taken_off_a_bound_rounded_down() {
        let unit = 1.0 / 1_048_576.0;
        let (e52, e53) = (f64::EPSILON, 0.5 * f64::EPSILON);
        let left = less_strays((1.0 + e52) * unit, [0.5 * unit, (0.5 + e53) * unit]);
        assert!((0.0..=e53 * unit).contains(&left), "{left:e}");
        assert_eq!(less_strays(1.0, [0.0, f64::INFINITY]), 0.0);
        assert_eq!(less_strays(1.0, [2.0, 0.0]), 0.0);
        let left = less_strays(1.0, [0.25, 0.25]);
        assert!(0.5 - 1e-14 < left && left <= 0.5, "{left}");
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
        trimmed_off_its_edge(record, OFF)
    }

    /// [`trimmed_past_its_edge`] with the discs trimmed at 20 + `off`.
    fn trimmed_off_its_edge(record: Recorded, off: f64) -> Brep {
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
                let r = Length::from_mm(k.radius().mm() + off);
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

    /// A gap that no record proves is proved when the search comes to it: the disc's trim stands 5.5e-7 off its
    /// edge whether the use says so, marks it or gives an estimate.
    #[test]
    fn a_gap_with_no_proof_on_record_is_measured() {
        for (name, record) in records() {
            let disc = trimmed_past_its_edge(record);
            let zone = disc.resolution().zone();
            let mut seen = 0;
            for part in rims(&disc, None).unwrap() {
                let Part::Rim(r) = part else { continue };
                seen += 1;
                let gap = r
                    .measure(zone, &mut Budget::new(10_000), &Stop::new())
                    .unwrap()
                    .unwrap();
                let most = OFF + zone.mm() / 64.0 + 1e-13;
                assert!(OFF - 1e-13 <= gap && gap <= most, "{name}: {gap}");
                assert!(!r.measured(gap).unmeasured());
            }
            assert_eq!(seen, 2, "{name}: the rims of both caps");
        }
    }

    /// How near the disc trimmed at radius 20 + 5.5e-7, with the circle of radius 20 stored, comes to a wall
    /// about it of radius 22: 2 - 5.5e-7, at its trim, whatever its record says and whichever body is
    /// asked first. The stored circle alone is 2 away, and a bracket about 2 is a false lower bound; an
    /// allowance between the two is passed.
    #[test]
    fn a_disc_s_distance_is_from_its_trim_and_not_its_edge() {
        let outer = post(22.0);
        let wall = outer
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cylinder(_)));
        let wall = wall.unwrap().id();
        let want = 2.0 - OFF;
        for (name, record) in records() {
            let inner = trimmed_past_its_edge(record);
            let cap = inner
                .faces()
                .find(|f| matches!(f.surface(), Surface::Plane(_)));
            let cap = cap.unwrap().id();
            for (a, f, b, g) in [(&inner, cap, &outer, wall), (&outer, wall, &inner, cap)] {
                for aim in [Aim::Width(1e-8), Aim::Against(2.0 - 0.5 * OFF)] {
                    let mut budget = Budget::new(1_000_000);
                    let found = faces_contact(a, &[f], b, &[g], aim, &mut budget, &Stop::new());
                    let gap = found.unwrap().gap;
                    let hold = gap.lower() <= want + 1e-13 && want <= gap.upper() + 1e-13;
                    assert!(hold, "{name} {aim:?}: {gap:?}");
                    match aim {
                        Aim::Against(most) => assert!(gap.upper() <= most, "{name}: {gap:?}"),
                        _ => assert!(gap.width() <= 1e-8, "{name}: {gap:?}"),
                    }
                }
            }
        }
    }

    /// The other way about: the disc trimmed at radius 20 - 5.5e-7, short of the circle of radius 20 stored. The
    /// face's edge is part of it, and is 2 from a plane face across its nearest point, which the disc's own cells
    /// are not: no bracket is above 2, whatever the record says, whichever body is asked first and wherever the
    /// budget ends, and an allowance between the two is not passed.
    #[test]
    fn a_disc_trimmed_short_is_as_near_as_its_edge() {
        let doc = Document::default();
        let at = Frame::new(Point3::new(22.0, -5.0, -5.0), Vec3::Z, Vec3::X).unwrap();
        let size = [1.0, 10.0, 10.0].map(Length::from_mm);
        let beside = block(&at, size, &doc).unwrap().body;
        let wall = beside
            .faces()
            .find(|f| f.uses().all(|u| (u.start().point().x - 22.0).abs() < 1e-12));
        let wall = wall.unwrap().id();
        for (name, record) in records() {
            let inner = trimmed_off_its_edge(record, -OFF);
            // (the disc at the foot, whose nearest point the wall is across)
            let cap = inner.faces().find(|f| {
                matches!(f.surface(), Surface::Plane(_))
                    && f.uses().all(|u| u.start().point().z == 0.0)
            });
            let cap = cap.unwrap().id();
            for (a, f, b, g) in [(&inner, cap, &beside, wall), (&beside, wall, &inner, cap)] {
                for aim in [Aim::Width(1e-8), Aim::Against(2.0 + 0.5 * OFF)] {
                    let ask = |work: u64| {
                        let mut budget = Budget::new(work);
                        faces_contact(a, &[f], b, &[g], aim, &mut budget, &Stop::new())
                    };
                    let gap = ask(1_000_000).unwrap().gap;
                    assert!(
                        gap.lower() <= 2.0 && 2.0 <= gap.upper() + 1e-13,
                        "{name} {aim:?}: {gap:?}"
                    );
                    match aim {
                        Aim::Against(most) => assert!(gap.upper() <= most, "{name}: {gap:?}"),
                        _ => assert!(gap.width() <= 1e-8, "{name}: {gap:?}"),
                    }
                    for work in 0..64 {
                        let gap = match ask(work) {
                            Ok(found) => found.gap,
                            Err(ContactError::Short { reached, .. }) => reached.gap,
                            Err(e) => panic!("{name} {aim:?}: {e}"),
                        };
                        assert!(gap.lower() <= 2.0, "{name} {aim:?}, {work} units: {gap:?}");
                    }
                }
            }
        }
    }

    /// Two such discs in one plane, their stored circles 2 apart and their trims 2 + 1.1e-6: the edges of both sides
    /// have to come in, and no bracket is above 2 wherever the budget ends, between the one side and the other too.
    #[test]
    fn two_discs_trimmed_short_are_as_near_as_their_edges() {
        let doc = Document::default();
        for (name, record) in records() {
            let a = trimmed_off_its_edge(record, -OFF);
            let mut moved = a.edit();
            let by = Affine::translation(Vec3::new(42.0, 0.0, 0.0));
            moved.transform(&by, &doc).unwrap();
            let b = moved.finish(&doc).unwrap().0;
            let foot = |x: &Brep| {
                let of = x.faces().find(|f| {
                    matches!(f.surface(), Surface::Plane(_))
                        && f.uses().all(|u| u.start().point().z == 0.0)
                });
                of.unwrap().id()
            };
            let (f, g) = (foot(&a), foot(&b));
            for aim in [Aim::Width(1e-3), Aim::Against(2.0 + OFF)] {
                for work in (0..200).chain([1_000_000]) {
                    let mut budget = Budget::new(work);
                    let gap =
                        match faces_contact(&a, &[f], &b, &[g], aim, &mut budget, &Stop::new()) {
                            Ok(found) => found.gap,
                            Err(ContactError::Short { reached, .. }) => reached.gap,
                            Err(e) => panic!("{name} {aim:?}: {e}"),
                        };
                    assert!(
                        gap.lower() <= 2.0 && 2.0 <= gap.upper() + 1e-12,
                        "{name} {aim:?}, {work} units: {gap:?}"
                    );
                }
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

    /// The sum of `x[i] y[i]`, to its last digit.
    fn sum(terms: &[(f64, f64)]) -> f64 {
        terms
            .iter()
            .map(|&(x, y)| Expansion::of(x).mul(&Expansion::of(y)))
            .fold(Expansion::of(0.0), |s, t| s.add(&t))
            .enclosure()
            .mid()
    }

    /// The bound of a cylinder is under the gap of their stored numbers wherever
    /// on the axis the origin was put: far off, `n . o` is large and cancels.
    #[test]
    fn a_far_origin_leaves_the_bound_under_the_gap() {
        for k in 0..40_u32 {
            let t = 0.1 + f64::from(k) * 0.15;
            let z = Vec3::new(scx_num::fmath::cos(t), scx_num::fmath::sin(t), 0.3 * t);
            let f = Frame::new(Point3::new(3.0, -5.0, 2.0), z, Vec3::Z).unwrap();
            let (x, z) = (f.x().as_vec(), f.z().as_vec());
            let c = f.origin() + z * 7.0 + x * 9.0;
            let curve = Curve::Line(Line::new(c, x * 1e-6).unwrap());
            let part = Part::Piece(
                piece(
                    Of::Probe(&curve, Extent1d::new(0.0, 1.0).unwrap()),
                    Some((&curve, 0.0, 1.0)),
                )
                .unwrap(),
            );
            for far in [0.0, 1e3, 1e6] {
                let on = Frame::new(f.origin() + z * far, z, x).unwrap();
                let (o, d) = (on.origin(), on.z().as_vec());
                let across = |p: f64, q: f64, u: f64, v: f64, a: f64, b: f64| {
                    sum(&[(p, v), (-u, v), (-q, b), (a, b)])
                };
                // (c - o) x d, component by component
                let w = [
                    across(c.y, c.z, o.y, d.z, o.z, d.y),
                    across(c.z, c.x, o.z, d.x, o.x, d.z),
                    across(c.x, c.y, o.x, d.y, o.y, d.x),
                ];
                let wall = Vec3::from_array(w).length() - 2.4;
                let s = Cylinder::new(on, Length::from_mm(2.4), Sense::Forward).unwrap();
                let g = round_gap(&Surface::Cylinder(s), &part).unwrap();
                assert!(g <= wall + 8e-15, "{k} {far}: {g} {wall}");
                assert!(wall - g <= 32.0 * ROUND * (far + 20.0), "{k} {far}");
            }
        }
    }

    /// Two parallel lines whose origins lie far down them: their witness's distance, rounded
    /// up, is no less than their own.
    #[test]
    fn a_far_origin_leaves_the_witness_over_the_gap() {
        for k in 0..40_u32 {
            let t = 0.1 + f64::from(k) * 0.15;
            let z = Vec3::new(scx_num::fmath::cos(t), scx_num::fmath::sin(t), 0.3 * t);
            let f = Frame::new(Point3::new(3.0, -5.0, 2.0), z, Vec3::Z).unwrap();
            let (x, d) = (f.x().as_vec(), f.z().as_vec());
            let far = 1e6;
            let [o, q] = [0.0, 5.0].map(|h| f.origin() + x * h - d * far);
            let lines = [o, q].map(|p| Curve::Line(Line::new(p, d).unwrap()));
            let [a, b] = lines.each_ref().map(|c| {
                let over = Extent1d::new(far, far + 10.0).unwrap();
                let span = Some((c, far, far + 10.0));
                Part::Piece(piece(Of::Probe(c, over), span).unwrap())
            });
            let across = |i: usize, j: usize| {
                let (o, q, d) = (o.to_vec().to_array(), q.to_vec().to_array(), d.to_array());
                sum(&[(q[i], d[j]), (-o[i], d[j]), (-q[j], d[i]), (o[j], d[i])])
            };
            let gap = Vec3::new(across(1, 2), across(2, 0), across(0, 1)).length() / d.length();
            let mut best = Best {
                upper: f64::INFINITY,
                witness: None,
            };
            let mut ends = [Ends::default(), Ends::default()];
            let mut budget = Budget::new(1_000);
            witness(&a, &b, &mut best, &mut ends, &mut budget, &Stop::new()).unwrap();
            assert!(best.upper >= gap - 4e-15, "{k}: {} {gap}", best.upper);
            assert!(best.upper - gap <= 64.0 * ROUND * far, "{k}");
        }
    }

    /// Two plates 3 apart, the lower one's top face with an edge whose line starts 1e6 back along
    /// it, clear of the nearest points: the gap is met to 1e-9, which the rounding of that
    /// edge's own points is past.
    #[test]
    fn a_far_edge_origin_does_not_widen_a_gap_inside_the_face() {
        let doc = Document::default();
        let plate = |o: Point3, side: f64| {
            let on = Frame::new(o, Vec3::Z, Vec3::X).unwrap();
            let sizes = [side, side, 2.0].map(Length::from_mm);
            block(&on, sizes, &doc).unwrap()
        };
        let (low, high) = (
            plate(Point3::ORIGIN, 10.0),
            plate(Point3::new(2.0, 2.0, 5.0), 6.0),
        );
        let top = low.faces.top;
        let far = 1e6;
        let edge = low.body.face(top).unwrap().uses().next().unwrap().edge();
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            panic!("a plate's edge is a line")
        };
        let [p, q] = [interval.min(), interval.max()].map(|t| curve.point(t));
        let along = (q - p).normalized().unwrap().as_vec();
        let back = Curve::Line(Line::new(p - along * far, along).unwrap());
        let over = Extent1d::new(far, far + p.distance(q)).unwrap();
        let id = edge.id();
        let mut d = low.body.edit();
        d.attach_curve(id, back, over).unwrap();
        // its images in its faces run by the same parameter
        for face in low.body.edge(id).unwrap().uses().map(|u| u.face().id()) {
            let uses = d.face_mut(face).unwrap().loops.iter_mut();
            for u in uses.flat_map(|l| &mut l.uses).filter(|u| u.edge == id) {
                let UseGeom::Pcurve { curve, interval } = &u.geom else {
                    panic!("a line's image is a line")
                };
                let [a, b] = [interval.min(), interval.max()].map(|t| curve.point(t));
                let along = (b - a) / p.distance(q);
                let curve = Curve2::Line(Line2::new(a - along * far, along).unwrap());
                u.geom = UseGeom::Pcurve {
                    curve,
                    interval: over,
                };
            }
        }
        let body = d.finish(&doc).unwrap().0;
        assert!(edge_rounding(body.edge(id).unwrap(), 0.0, p) > 1e-9);
        let g = faces_contact(
            &body,
            &[top],
            &high.body,
            &[high.faces.bottom],
            Aim::Width(1e-9),
            &mut Budget::new(10_000),
            &Stop::new(),
        )
        .unwrap()
        .gap;
        assert!(g.lower() <= 3.0 && 3.0 <= g.upper(), "{g:?}");
        assert!(g.width() <= 1e-9, "{g:?}");
    }

    /// The point of a surface revolved about an axis whose origin lies 1e6 down it is within its
    /// stated rounding of its generator's distance from the axis, and past the rounding of its
    /// own coordinates.
    #[test]
    fn a_revolved_point_far_from_its_origin_is_within_its_rounding() {
        let mut past = 0;
        for k in 0..40_u32 {
            let t = 0.1 + f64::from(k) * 0.15;
            let z = Vec3::new(scx_num::fmath::cos(t), scx_num::fmath::sin(t), 0.3 * t);
            let f = Frame::new(Point3::new(3.0, -5.0, 2.0), z, Vec3::Z).unwrap();
            let (x, d) = (f.x().as_vec(), f.z().as_vec());
            let c = f.origin() + x * 5.0;
            let line = Curve::Line(Line::new(c, d).unwrap());
            let over = Extent1d::new(0.0, 10.0).unwrap();
            let turned = Revolution::new(&line, over, f.origin() - d * 1e6, d).unwrap();
            let (o, d) = (turned.origin(), turned.axis().as_vec());
            // |(p - o) x d|, each component to its last digit
            let from_axis = |p: Point3| {
                let w = |a: f64, b: f64, u: f64, v: f64, s: f64, t: f64| {
                    sum(&[(a, t), (-u, t), (-b, s), (v, s)])
                };
                Vec3::new(
                    w(p.y, p.z, o.y, o.z, d.y, d.z),
                    w(p.z, p.x, o.z, o.x, d.z, d.x),
                    w(p.x, p.y, o.x, o.y, d.x, d.y),
                )
                .length()
            };
            let s = Surface::Procedural(Arc::new(Procedural::new(turned).unwrap()));
            let uv = Point2::new(0.2, 0.0);
            let p = s.point(uv);
            let off = (from_axis(p) - from_axis(c)).abs();
            let stated = surface_rounding(&s, uv, p);
            assert!(off <= stated && stated < 1e-7, "{k}: {off} {stated}");
            past += u32::from(off > rounding(p, 0.0));
        }
        assert!(past > 0);
    }

    /// A straight rational spline 1 over a cube of 10, inside a wall about the cube's middle,
    /// asked from a hair inside its ends: its whole box reaches past 1e6, what its bounds lose
    /// goes by its own coordinates, and its gap is met.
    #[test]
    fn a_rational_spline_with_an_oversized_box_is_cut_until_its_gap_is_met() {
        let knots = KnotVector::new(3, [[0.0; 4], [1.0; 4]].concat()).unwrap();
        let poles = [-4.0, -1.0, 1.0, 4.0].map(|x| [x, 0.0, 11.0]).to_vec();
        let weights = Some(vec![1.0, 0.5, 0.5, 1.0]);
        let curve = Curve::Nurbs(Arc::new(NurbsCurve::new(knots, poles, weights).unwrap()));
        let (lo, hi) = (1e-13, 1.0 - 1e-13);
        let over = Extent1d::new(lo, hi).unwrap();
        let line = piece(Of::Probe(&curve, over), Some((&curve, lo, hi))).unwrap();
        let line = Part::Piece(line);
        assert!(scale(&line.bx()) > 1e6, "{:?}", line.bx());
        assert!(size(&line) <= 11.0 + 1e-9);

        let on = Frame::new(Point3::new(-5.0, -5.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        let cube = block(&on, [Length::from_mm(10.0); 3], &Document::default()).unwrap();

        // all the faces: a first witness leaves pairs with the whole spline on the heap
        let faces: Vec<_> = cube.body.faces().map(Face::id).collect();
        let near = curve_contact(
            &curve,
            over,
            &cube.body,
            &faces,
            &[],
            Aim::Width(1e-9),
            &mut Budget::new(10_000),
            &Stop::new(),
        );
        let g = near.unwrap().gap;
        assert!(g.lower() <= 1.0 && 1.0 <= g.upper(), "{g:?}");
    }

    /// A point near the world's origin summed from large numbers that cancel is within its stated
    /// rounding of the stored surface, and past the rounding of its own coordinates: on a cone
    /// by its apex, in the hole of a torus nearly closed, on a wide NURBS sheet.
    #[test]
    fn a_point_summed_from_large_numbers_is_within_its_rounding() {
        let mm = Length::from_mm;
        let square = |x: f64| Expansion::of(x).mul(&Expansion::of(x));
        let (mut cones, mut tori, mut sheets) = (0, 0, 0);
        let held = |s: &Surface, uv: Point2, off: f64, past: &mut i32| {
            let q = s.point(uv);
            let stated = surface_rounding(s, uv, q);
            assert!(off <= stated, "{uv:?}: {off:e} {stated:e}");
            assert!(stated < 1e-11, "{stated:e}");
            *past += i32::from(off > rounding(q, 0.0));
        };
        let whole = |r: f64, h: f64| {
            let doc = Document::default();
            scx_testkit::bodies::made::cone(&Frame::WORLD, [mm(r), mm(0.0)], mm(h), &doc)
        };
        let made = whole(1e3, 1.0).unwrap();
        let cone = made.body.face(made.faces.wall).unwrap().surface().clone();
        let Surface::Cone(k) = &cone else {
            panic!("a cone's wall")
        };
        let ring = Torus::new(Frame::WORLD, mm(1e3), mm(999.9), Sense::Forward).unwrap();
        let ring = Surface::Torus(ring);
        let knots = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let corners = [-1000.3, 999.1, -998.7, 1001.9];
        let poles = corners.map(|x| [x, 0.0, 0.0]).to_vec();
        let net = Net::new(2, 2, poles).unwrap();
        let sheet = NurbsSurface::new(knots(), knots(), net, None).unwrap();
        let sheet = Surface::Nurbs(Arc::new(sheet));
        for i in 1..200_u32 {
            let t = f64::from(i);
            // off the generator `r + slope v`, exact but for the root's last digit
            let uv = Point2::new(0.0, 1.0 - 1e-5 * t);
            let q = cone.point(uv);
            let stored = Expansion::of(k.slope())
                .mul(&Expansion::of(uv.y))
                .add(&Expansion::of(k.radius().mm()));
            let off = stored.sub(&Expansion::of(scx_num::fmath::hypot(q.x, q.y)));
            held(&cone, uv, off.enclosure().mag(), &mut cones);
            // off the tube, `(rho - R)^2 + z^2 - r^2` over `2 r`
            let uv = Point2::new(0.0, 0.5 + 1e-7 * t);
            let q = ring.point(uv);
            let across = Expansion::difference(scx_num::fmath::hypot(q.x, q.y), 1e3);
            let off = across.mul(&across).add(&square(q.z)).sub(&square(999.9));
            held(&ring, uv, off.enclosure().mag() / 1999.8, &mut tori);
            // off the sheet's own sum
            let (u, v) = (0.5 + 1e-6 * t, 0.5 - 1.3e-6 * t);
            let q = sheet.point(Point2::new(u, v));
            let rest = |x: f64| Expansion::difference(1.0, x);
            let at = |x: f64, a: Expansion, b: Expansion| Expansion::of(x).mul(&a).mul(&b);
            let [a, b, c, d] = corners;
            let stored = at(a, rest(u), rest(v))
                .add(&at(b, rest(u), Expansion::of(v)))
                .add(&at(c, Expansion::of(u), rest(v)))
                .add(&at(d, Expansion::of(u), Expansion::of(v)));
            let off = stored.sub(&Expansion::of(q.x)).enclosure().mag();
            held(&sheet, Point2::new(u, v), off, &mut sheets);
        }
        assert!(
            cones > 0 && tori > 0 && sheets > 0,
            "{cones} {tori} {sheets}"
        );
    }

    /// A clamped Bezier of degree 31 over `[0, 17/16]`, `x = y = s` and `z` rising by 31/32, whose
    /// first basis values round up by 15 last digits at `s`'s size just past its start (t2's).
    fn steep_basis(s: f64) -> (KnotVector, Vec<[f64; 3]>) {
        let knots = [[0.0; 32], [17.0 / 16.0; 32]].concat();
        let poles = (0..32).map(|i| [s, s, f64::from(i) / 32.0]).collect();
        (KnotVector::new(31, knots).unwrap(), poles)
    }

    #[test]
    fn a_witness_on_a_spline_counts_the_rounding_of_its_basis() {
        let s = f64::from(1_u32 << 31);
        let e = f64::EPSILON;
        let (knots, poles) = steep_basis(s);
        let curve = NurbsCurve::new(knots.clone(), poles.clone(), None).unwrap();
        let curve = Curve::Nurbs(Arc::new(curve));
        // every point of the curve has x = y = s, as the basis sums to one
        let off = |q: Point3| Vec3::new(q.x - s, q.y - s, 0.0).length();
        let q = curve.point(0.5 * e);
        assert!(off(q) > rounding(q, s), "{q:?}");
        assert!(off(q) <= curve_rounding(&curve, 0.5 * e, q));
        let across = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let rows = poles
            .iter()
            .flat_map(|&[x, y, z]| [[x, y, z], [x, y, z + 1.0]]);
        let net = Net::new(32, 2, rows.collect()).unwrap();
        let sheet = Surface::Nurbs(Arc::new(
            NurbsSurface::new(knots, across, net, None).unwrap(),
        ));
        let uv = Point2::new(0.5 * e, 0.25);
        let q = sheet.point(uv);
        assert!(off(q) > rounding(q, s), "{q:?}");
        assert!(off(q) <= surface_rounding(&sheet, uv, q));
    }

    #[test]
    fn a_witness_on_a_rational_spline_counts_the_rounding_of_its_poles() {
        // stored as `w P` with `P` between two numbers: both divided poles, and every point
        // worked out, come to `a`, where the stored line is a third of a last digit short of it
        let (s, e) = (
            f64::from(1_u32 << 19) * f64::from(1_u32 << 19),
            f64::EPSILON,
        );
        let (a, b) = (s * (1.25 + e), s * (1.875 + e));
        let gap = s * e / 3.0;
        let line = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let stored = [[b, 0.0, 0.0], [b, 0.0, 1.5]];
        let short = NurbsCurve::from_homogeneous(line(), stored.to_vec(), vec![1.5; 2]).unwrap();
        let poles = vec![[a, 0.0, 0.0], [a, 0.0, 1.0]];
        let other = NurbsCurve::new(line(), poles, None).unwrap();
        let [short, other] = [short, other].map(|c| Curve::Nurbs(Arc::new(c)));
        let none = || Best {
            upper: f64::INFINITY,
            witness: None,
        };
        let part = |c| {
            // (over the whole length its weight is enclosed from 0, which leaves no box)
            let over = Extent1d::new(0.25, 0.75).unwrap();
            Part::Piece(piece(Of::Probe(c, over), Some((c, 0.25, 0.75))).unwrap())
        };
        let mut ends = [Ends::default(), Ends::default()];
        let mut budget = Budget::new(1_000);
        let mut best = none();
        let (x, y) = (part(&short), part(&other));
        witness(&x, &y, &mut best, &mut ends, &mut budget, &Stop::new()).unwrap();
        assert!(best.witness.is_some() && best.upper.is_finite());
        assert!(best.upper >= gap, "{} {gap}", best.upper);

        // the line drawn out along y
        let rows = stored
            .iter()
            .flat_map(|&[x, _, z]| [[x, 0.0, z], [x, 1.5, z]]);
        let net = Net::new(2, 2, rows.collect()).unwrap();
        let weights = Net::new(2, 2, vec![1.5; 4]).unwrap();
        let sheet = NurbsSurface::from_homogeneous(line(), line(), net, weights).unwrap();
        let sheet = Surface::Nurbs(Arc::new(sheet));
        let spot = |point: Point3, off: f64| Spot {
            on: On::Probe(0.5),
            point,
            off,
        };
        let uv = Point2::new(0.5, 0.0);
        let (p, q) = (sheet.point(uv), other.point(0.5));
        let mut best = none();
        let on_sheet = spot(p, surface_rounding(&sheet, uv, p));
        let on_line = spot(q, curve_rounding(&other, 0.5, q));
        keep_pair(true, on_sheet, on_line, &mut best);
        assert!(best.witness.is_some() && best.upper.is_finite());
        assert!(best.upper >= gap, "{} {gap}", best.upper);
    }

    #[test]
    fn a_gap_to_a_spline_of_high_degree_holds_the_true_one() {
        let s = f64::from(1_u32 << 31);
        let e = f64::EPSILON;
        let (knots, poles) = steep_basis(s);
        let curve = NurbsCurve::new(knots, poles, None).unwrap();
        let curve = Curve::Nurbs(Arc::new(curve));
        // a block whose upright edge stands where the curve's computed point falls
        let x = s * (1.0 + 15.0 * e);
        let mm = Length::from_mm;
        let doc = Document::default();
        let f = Frame::new(Point3::new(x, x, -5.0), Vec3::Z, Vec3::X).unwrap();
        let made = block(&f, [mm(10.0), mm(10.0), mm(10.0)], &doc).unwrap();
        let body = &made.body;
        let faces: Vec<_> = body.faces().map(Face::id).collect();
        let edges: Vec<_> = body.edges().map(Edge::id).collect();
        let least = (x - s) * 2.0_f64.sqrt();
        let (mut budget, stop) = (Budget::new(20_000), Stop::new());
        let over = Extent1d::new(0.0, e).unwrap();
        let got = curve_contact(
            &curve,
            over,
            body,
            &faces,
            &edges,
            Aim::Width(1e-9),
            &mut budget,
            &stop,
        );
        let gap = match got {
            Ok(g) => g.gap,
            Err(ContactError::Short { reached, .. }) => reached.gap,
            Err(e) => panic!("{e:?}"),
        };
        assert!(
            gap.lower() <= least && least <= gap.upper(),
            "{least} {gap:?}"
        );
    }
}
