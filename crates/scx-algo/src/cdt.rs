// Written for solidcorex. Apache-2.0.
//! A constrained Delaunay triangulation in the plane (research 72 D4): points and
//! constraint segments in, the triangles of the region the constraints bound out, with no
//! point added.
//!
//! Every decision is an exact predicate ([`scx_num::predicates`]), so the triangles are a
//! function of the input bits. The points are inserted in an order fixed by their
//! coordinates whatever order they come in (along a Hilbert curve over their box, ties in
//! `(x, y)` order), and the segments in an order fixed by their ends, so the result is a
//! function of the point set and the segment set alone; a cocircular tie keeps the edge it
//! has (no flip on an exact zero), which the fixed order makes a fixed rule.
//!
//! - **Delaunay.** Incremental insertion into a triangle enclosing every point, located by
//!   a visibility walk from the last triangle made, then Lawson's flips. Between constraints
//!   the walk can go round for ever; then each triangle is looked at once.
//! - **Constraints.** Each segment's crossed edges are flipped away (Sloan, 1993: flip a
//!   crossed edge whose quadrilateral is strictly convex, else requeue it), then the new
//!   edges are made Delaunay again by Lawson's flips, never flipping a constraint. A point
//!   exactly on a segment splits it. Two segments crossing are refused ([`CdtError::Crossing`]).
//! - **Inside.** A walk over the triangles from the enclosing triangle's corner, the side
//!   toggling across each constraint used an odd number of times; the triangles on the
//!   odd side are the region's. A constraint used twice (a slit) does not toggle.
//!
//! Every triangle out is counter-clockwise, strictly: a point is inserted strictly inside a
//! triangle or on an edge, and a flip is made only across a strictly convex quadrilateral.

mod replay;
pub use replay::InsertionCache;
use replay::Watch;

use core::cmp::Ordering;
use core::fmt;
use std::collections::VecDeque;

use scx_num::budget::{Budget, Exhausted};
use scx_num::error::ErrorKind;
use scx_num::predicates::{incircle, orient2d};
use scx_num::vector2d::Point2;

const NONE: u32 = u32::MAX;

/// The triangles looked at for one unit of budget where a walk goes round: a look is about 25 ns,
/// so a unit is near the 1 us of [`Budget`]'s.
const LOOKS: usize = 32;

/// Permanent vertex ids for the three enclosing corners. The bound
/// on input length reserves these ids. NONE names a missing triangle,
/// never a missing vertex.
const OUTER: [u32; 3] = [u32::MAX - 2, u32::MAX - 1, u32::MAX];

/// Store the enclosing corners first, followed by input points in
/// index order. Adding three modulo 2^32 puts OUTER at slots 0..3;
/// every input index shifts by three without wrapping. An insert
/// then appends without renumbering corners in the existing triangles.
const fn slot(v: u32) -> usize {
    v.wrapping_add(3) as usize
}

/// The Hilbert curve's cells per side.
const SIDE: u32 = 1 << 16;

/// Why a triangulation did not finish.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum CdtError {
    /// A point with a coordinate that is not finite.
    NotFinite {
        /// The point's index.
        point: u32,
    },
    /// More points than a triangulation holds: `2^31 - 1` at most, and on a 32-bit target
    /// `2^25 - 1`, where the table of triangles is as large as an allocation can be.
    TooLarge {
        /// The points given.
        points: usize,
    },
    /// A segment that names a point not given.
    NoSuchPoint {
        /// The segment's index.
        segment: usize,
    },
    /// Two distinct points at the same coordinates.
    Duplicate {
        /// The lesser index.
        first: u32,
        /// The greater index.
        second: u32,
    },
    /// Two segments cross. (A segment through a point that is not its end is split there.)
    Crossing,
    /// A point given to [`Triangulation::insert`] outside the triangle enclosing the points
    /// the triangulation started with (more than three times their box's span past it).
    Outside {
        /// The point's index.
        point: u32,
    },
    /// Points so near the largest `f64`, or so far apart, that the enclosing triangle the
    /// triangulation starts from has a corner past it. Another triangle may still enclose them.
    TooFar,
    /// The structure lost a triangle it should hold: a bug.
    Lost,
    /// A triangle is on both sides of the constraints: a bug, or segments that bound no
    /// region.
    Parity,
    /// The budget ran out.
    Exhausted(Exhausted),
}

impl CdtError {
    /// The kind: the input's faults are refusals, `Lost` and `Parity` defects.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::NotFinite { .. }
            | Self::TooLarge { .. }
            | Self::NoSuchPoint { .. }
            | Self::Duplicate { .. }
            | Self::Crossing
            | Self::Outside { .. }
            | Self::TooFar => ErrorKind::Refused,
            Self::Lost | Self::Parity => ErrorKind::Defect,
            Self::Exhausted(e) => e.kind(),
        }
    }
}

impl fmt::Display for CdtError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match *self {
            Self::NotFinite { point } => write!(f, "point {point}: a coordinate is not finite"),
            Self::TooLarge { points } => {
                write!(f, "{points} points: more than a triangulation holds")
            }
            Self::NoSuchPoint { segment } => {
                write!(f, "segment {segment}: names a point not given")
            }
            Self::Duplicate { first, second } => {
                write!(f, "points {first} and {second}: at the same coordinates")
            }
            Self::Crossing => write!(f, "two segments cross"),
            Self::Outside { point } => {
                write!(
                    f,
                    "point {point}: outside the triangulation's enclosing triangle"
                )
            }
            Self::TooFar => write!(
                f,
                "the points reach too far for the triangulation's enclosing triangle"
            ),
            Self::Lost => write!(f, "the triangulation lost a triangle"),
            Self::Parity => write!(f, "a triangle lies on both sides of the segments"),
            Self::Exhausted(e) => e.fmt(f),
        }
    }
}

impl std::error::Error for CdtError {}

impl From<Exhausted> for CdtError {
    fn from(e: Exhausted) -> Self {
        Self::Exhausted(e)
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
// perf: a triangle fills half a cache line, so it never lies across two.
#[repr(align(32))]
struct Tri {
    /// Corners, counter-clockwise.
    v: [u32; 3],
    /// The neighbour across the side opposite each corner.
    n: [u32; 3],
    /// How many times the side opposite each corner is a constraint.
    c: [u8; 3],
}

/// `a` turned so that its entry `k` (0, 1 or 2) comes first.
fn turn<T: Copy>(a: [T; 3], k: usize) -> [T; 3] {
    let [x, y, z] = a;
    match k {
        0 => [x, y, z],
        1 => [y, z, x],
        _ => [z, x, y],
    }
}

/// Entry `k` (0, 1 or 2) of `a`.
fn nth<T: Copy>(a: [T; 3], k: usize) -> T {
    let [x, ..] = turn(a, k);
    x
}

impl Tri {
    /// The same triangle with corner `k` first.
    fn turned(self, k: usize) -> Self {
        Self {
            v: turn(self.v, k),
            n: turn(self.n, k),
            c: turn(self.c, k),
        }
    }

    /// Counts one more constraint use on the side opposite corner `k`.
    fn bump(&mut self, k: usize) {
        let [a, b, c] = &mut self.c;
        let c = match k % 3 {
            0 => a,
            1 => b,
            _ => c,
        };
        *c = c.saturating_add(1);
    }
}

/// The triangles of the region `segments` bound, each counter-clockwise by index into
/// `points`, with no point added: the constrained Delaunay triangulation of `points` with
/// `segments` kept as edges, and of it the triangles inside an odd number of times (a
/// segment given twice is a slit and bounds nothing). The order of `points` and
/// `segments` changes the indices out, never the triangles.
///
/// One unit of `budget` per point and per flip.
///
/// # Errors
///
/// - [`CdtError::NotFinite`], [`CdtError::TooLarge`] and [`CdtError::NoSuchPoint`] for
///   input that is not points and segments between them; [`CdtError::Duplicate`] for two
///   points at one place; [`CdtError::Crossing`] for two segments that cross;
///   [`CdtError::TooFar`] when the enclosing triangle it starts from overflows (never below
///   `1e306`).
/// - [`CdtError::Exhausted`] when the budget runs out.
/// - [`CdtError::Parity`] for segments that do not bound a region (a triangle on both
///   sides), and [`CdtError::Lost`] for a bug.
pub fn triangulate(
    points: &[Point2],
    segments: &[[u32; 2]],
    budget: &mut Budget,
) -> Result<Vec<[u32; 3]>, CdtError> {
    triangulate_as(points, segments, Lenient::No, budget)
}

/// Whether [`triangulate_as`] leaves out the segments that cross one already kept (the pin's
/// `Fill::lenient`): the last resort of a display plan for a face whose boundary crosses
/// itself in its `uv` (scx-tess's `plan`), so the display has no hole.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Lenient {
    /// Two segments crossing are refused ([`CdtError::Crossing`]).
    #[default]
    No,
    /// A segment, or the part of one past a point it runs through, that crosses a segment
    /// already kept is left out, and the triangles inside are those an odd number of kept
    /// segments from the outside along the first path that reaches them: no
    /// [`CdtError::Parity`], and a triangle on the enclosing triangle's corners is left out.
    Yes,
}

/// [`triangulate`], or with `lenient` its lenient fill ([`Lenient::Yes`]).
pub fn triangulate_as(
    points: &[Point2],
    segments: &[[u32; 2]],
    lenient: Lenient,
    budget: &mut Budget,
) -> Result<Vec<[u32; 3]>, CdtError> {
    Triangulation::new(points, segments, lenient, budget)?.triangles()
}

/// A constrained Delaunay triangulation kept to take more points ([`Triangulation::insert`]),
/// for a mesher that refines by adding points: each point added costs its own insertion and
/// flips, not a triangulation of every point again (row PF2823).
///
/// Its triangles are those of [`triangulate_as`] on the points and segments it started with
/// and, after an insert, a constrained Delaunay triangulation of all its points with the same
/// segments kept as edges, the region's the same: the same triangles as a fresh run but where
/// four or more points are cocircular, where each run keeps the edge it met first. Its
/// triangles are a function of the points given to `new` and of each insert's, in turn.
#[derive(Clone)]
pub struct Triangulation {
    t: Cdt,
    lenient: Lenient,
}

impl fmt::Debug for Triangulation {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("Triangulation")
            .field("points", &self.t.n)
            .field("triangles", &self.t.tris.len())
            .field("lenient", &self.lenient)
            .finish()
    }
}

impl Triangulation {
    /// The triangulation of `points` with `segments` kept as edges, as [`triangulate_as`]
    /// makes it.
    ///
    /// One unit of `budget` per point and per flip.
    ///
    /// # Errors
    ///
    /// As [`triangulate`]'s, but [`CdtError::Parity`], which [`Triangulation::triangles`]
    /// finds.
    pub fn new(
        points: &[Point2],
        segments: &[[u32; 2]],
        lenient: Lenient,
        budget: &mut Budget,
    ) -> Result<Self, CdtError> {
        Self::build(points, segments, lenient, budget, None)
    }

    /// As [`Self::new`], retaining independent blocks of point insertions
    /// across edits. Checked before any segment or refinement is applied.
    ///
    /// # Errors
    ///
    /// As [`Self::new`]. If a block could exhaust the budget, its individual
    /// charges run normally so even the first failing charge is preserved.
    pub fn new_cached(
        points: &[Point2],
        segments: &[[u32; 2]],
        lenient: Lenient,
        budget: &mut Budget,
        cache: &mut InsertionCache,
    ) -> Result<Self, CdtError> {
        Self::build(points, segments, lenient, budget, Some(cache))
    }

    fn build(
        points: &[Point2],
        segments: &[[u32; 2]],
        lenient: Lenient,
        budget: &mut Budget,
        cache: Option<&mut InsertionCache>,
    ) -> Result<Self, CdtError> {
        check_size(points.len())?;
        if let Some(point) = (0..)
            .zip(points)
            .find_map(|(i, q): (u32, &Point2)| (!(q.x.is_finite() && q.y.is_finite())).then_some(i))
        {
            return Err(CdtError::NotFinite { point });
        }
        if let Some(segment) = segments
            .iter()
            .position(|s| s.iter().any(|&v| v as usize >= points.len()))
        {
            return Err(CdtError::NoSuchPoint { segment });
        }
        let mut t = Cdt::new(points)?;
        // Insertion along a Hilbert curve over the points' box, so each walk is short; ties
        // on the curve in `(x, y)` order, which puts equal points side by side.
        let pts = t.p.get(3..).ok_or(CdtError::Lost)?;
        let order = hilbert_order(pts);
        for w in order.windows(2) {
            if let [i, j] = *w
                && pts.get(i as usize) == pts.get(j as usize)
            {
                return Err(CdtError::Duplicate {
                    first: i.min(j),
                    second: i.max(j),
                });
            }
        }
        t.make_room(order.len(), budget);
        if let Some(cache) = cache {
            cache.build(&mut t, &order, budget)?;
        } else {
            // Each insertion drains the stack of sides to legalize.
            // Keep its allocation for the next point in this batch.
            let mut todo = Vec::new();
            for &i in &order {
                budget.charge(1)?;
                t.insert(i, &mut todo, budget)?;
            }
        }
        // Segments by their ends' places in the point order, so the order they come in, and
        // the indices the points have, change nothing.
        let mut rank = vec![0_u32; order.len()];
        for (r, &i) in (0..).zip(&order) {
            if let Some(slot) = rank.get_mut(i as usize) {
                *slot = r;
            }
        }
        let mut segs = Vec::with_capacity(segments.len());
        for &[a, b] in segments {
            let (Some(&ra), Some(&rb)) = (rank.get(a as usize), rank.get(b as usize)) else {
                return Err(CdtError::Lost);
            };
            if a != b {
                segs.push([ra.min(rb), ra.max(rb)]);
            }
        }
        segs.sort_unstable();
        for [ra, rb] in segs {
            let (Some(&a), Some(&b)) = (order.get(ra as usize), order.get(rb as usize)) else {
                return Err(CdtError::Lost);
            };
            t.constrain(a, b, lenient, budget)?;
        }
        Ok(Self { t, lenient })
    }

    /// The number of points held: those given to `new`, then each insert's.
    #[must_use]
    pub fn len(&self) -> usize {
        self.t.n as usize
    }

    /// Whether it holds no point.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.t.n == 0
    }

    /// The triangles of the region the segments bound, each counter-clockwise by index into
    /// the points held, as [`triangulate_as`] gives them.
    ///
    /// # Errors
    ///
    /// [`CdtError::Parity`] for segments that do not bound a region, [`CdtError::Lost`] for
    /// a bug.
    pub fn triangles(&self) -> Result<Vec<[u32; 3]>, CdtError> {
        self.t.inside(self.lenient)
    }

    /// Adds `points` after those held, indexed on from [`Triangulation::len`], each inserted
    /// into the constrained triangulation and made Delaunay again by flips that keep every
    /// segment (a point on a segment splits it, as in a fresh run). The points go in along a
    /// Hilbert curve over their own box, so each walk is short. On an error the triangulation
    /// is not to be used again.
    ///
    /// One unit of `budget` per point and per flip, and one per 16 triangles held for a point
    /// whose walk goes round between constraints.
    ///
    /// # Errors
    ///
    /// - [`CdtError::NotFinite`] and [`CdtError::TooLarge`] as [`triangulate`];
    ///   [`CdtError::Duplicate`] for a point at a point held or given before it;
    ///   [`CdtError::Outside`] for a point not strictly inside the triangle enclosing the
    ///   points `new` was given (the points' box, three times its span on each side, holds).
    /// - [`CdtError::Exhausted`] when the budget runs out; [`CdtError::Lost`] for a bug.
    pub fn insert(&mut self, points: &[Point2], budget: &mut Budget) -> Result<(), CdtError> {
        let n = self.t.n;
        let total = n as usize + points.len();
        check_size(total)?;
        let k = u32::try_from(points.len()).map_err(|_| CdtError::TooLarge { points: total })?;
        let [s0, s1, s2] = OUTER.map(|v| self.t.pt(v));
        let (s0, s1, s2) = (s0?, s1?, s2?);
        for (i, q) in (n..).zip(points) {
            if !(q.x.is_finite() && q.y.is_finite()) {
                return Err(CdtError::NotFinite { point: i });
            }
            let q = Point2::new(q.x + 0.0, q.y + 0.0);
            if [(s0, s1), (s1, s2), (s2, s0)]
                .iter()
                .any(|&(a, b)| orient2d(a, b, q) != Ordering::Greater)
            {
                return Err(CdtError::Outside { point: i });
            }
        }
        self.t.grow(points)?;
        let order = hilbert_order(self.t.p.get(slot(n)..slot(n + k)).ok_or(CdtError::Lost)?);
        self.t.make_room(order.len(), budget);
        let mut todo = Vec::new();
        for i in order {
            budget.charge(1)?;
            self.t.insert(n + i, &mut todo, budget)?;
        }
        debug_assert_eq!(self.t.n, n + k);
        Ok(())
    }

    /// Adds `at` after the points held, as [`Triangulation::insert`] does, and where the side
    /// from `a` to `b` is a segment, makes the segment two, from `a` to the point and from
    /// the point to `b`, as a fresh run given those halves would: for a point at a segment's
    /// middle that rounding has put just off it, which an insert would leave beside a whole
    /// segment. A side that is no segment, or no side at all, only has the point inserted.
    ///
    /// `budget` as [`Triangulation::insert`]'s.
    ///
    /// # Errors
    ///
    /// As [`Triangulation::insert`]'s; [`CdtError::NoSuchPoint`] (segment 0) for an end not
    /// held; [`CdtError::Crossing`] where a half would cross another segment and the
    /// triangulation is not lenient.
    pub fn split(
        &mut self,
        [a, b]: [u32; 2],
        at: Point2,
        budget: &mut Budget,
    ) -> Result<(), CdtError> {
        let n = self.t.n;
        if a >= n || b >= n {
            return Err(CdtError::NoSuchPoint { segment: 0 });
        }
        let uses = if a == b { 0 } else { self.t.unmark(a, b)? };
        self.insert(&[at], budget)?;
        for _ in 0..uses {
            self.t.constrain(a, n, self.lenient, budget)?;
            self.t.constrain(n, b, self.lenient, budget)?;
        }
        Ok(())
    }

    /// The points held, those given to `new` then each insert's, in index order.
    #[must_use]
    pub fn points(&self) -> &[Point2] {
        self.t.p.get(3..).unwrap_or_default()
    }

    /// Delaunay refinement of the region's triangles to the smallest angle `rule` asks, every
    /// segment kept whole (the pin's flat fill: spade's `refine` with its constraint edges
    /// kept and its outer faces left out, `solidcore_tess::mesher::cdt::triangulate_impl`). A
    /// triangle of the region whose circumradius is more than `1 / (2 sin angle)` of its
    /// shortest side, and whose area is at least `rule.least_area`, gets a point at its
    /// circumcentre, unless the circumcentre lies across a segment from the triangle, outside
    /// the region, on a segment or a point, or inside the diametral circle of a segment the
    /// point's insertion would reach (its cavity's): such a triangle is left as it is.
    /// Triangles are taken first in index order, then as each point makes them, until none is
    /// left or `rule.most` points are added.
    /// Returns the points added (indexed on from the points held before, [`Triangulation::points`]).
    ///
    /// One unit of `budget` per triangle looked at, on top of each insertion's.
    ///
    /// # Errors
    ///
    /// [`CdtError::Parity`] for segments that bound no region (a lenient triangulation is not
    /// refined: nothing is added); [`CdtError::Exhausted`] when the budget runs out;
    /// [`CdtError::Lost`] for a bug.
    pub fn refine_kept(&mut self, rule: &Refine, budget: &mut Budget) -> Result<usize, CdtError> {
        self.refine_kept_observing(rule, budget, |_| {})
    }

    /// Like [`Self::refine_kept`], reporting each area tested against
    /// [`Refine::least_area`], including triangles later replaced.
    /// Repeating the same comparisons preserves the full refinement walk.
    ///
    /// # Errors
    ///
    /// As for [`Self::refine_kept`].
    pub fn refine_kept_observing(
        &mut self,
        rule: &Refine,
        budget: &mut Budget,
        mut observe: impl FnMut(f64),
    ) -> Result<usize, CdtError> {
        if self.lenient == Lenient::Yes || rule.most == 0 {
            return Ok(0);
        }
        let sin = scx_num::fmath::sin(rule.angle);
        if sin.partial_cmp(&0.0) != Some(Ordering::Greater) {
            return Ok(0);
        }
        // Circumradius over shortest side, squared, past which a triangle is refined.
        let limit = (0.5 / sin) * (0.5 / sin);
        let mut inner = self.t.sides(self.lenient)?;
        let mut queue: VecDeque<u32> = (0..)
            .zip(&inner)
            .filter_map(|(t, &i): (u32, &bool)| i.then_some(t))
            .collect();
        let mut todo = Vec::new();
        let mut added = 0usize;
        while added < rule.most
            && let Some(t) = queue.pop_front()
        {
            budget.charge(1)?;
            if !inner.get(t as usize).copied().unwrap_or(false) {
                continue;
            }
            let [a, b, c] = self.t.tri(t)?.v;
            let (pa, pb, pc) = (self.t.pt(a)?, self.t.pt(b)?, self.t.pt(c)?);
            let Some(centre) = circumcentre(pa, pb, pc) else {
                continue;
            };
            let area = 0.5 * ((pb.x - pa.x) * (pc.y - pa.y) - (pb.y - pa.y) * (pc.x - pa.x)).abs();
            observe(area);
            if area < rule.least_area {
                continue;
            }
            let d2 = |p: Point2, q: Point2| (p.x - q.x) * (p.x - q.x) + (p.y - q.y) * (p.y - q.y);
            let shortest = d2(pa, pb).min(d2(pb, pc)).min(d2(pc, pa));
            if d2(centre, pa).partial_cmp(&(limit * shortest)) != Some(Ordering::Greater) {
                continue;
            }
            let Some(found) = self.t.takes(t, centre, &inner, &mut todo, budget)? else {
                continue;
            };
            // A strictly interior point has a unique containing triangle.
            // On a side either neighbour can be reached first. Keep the
            // original walk there so the split and flip order stay fixed.
            if let Found::Inside(hit) = found {
                self.t.last = hit;
            }
            let q = self.t.n;
            // A circumcentre is finite and `takes` has checked it against
            // the enclosing triangle. One point needs no Hilbert order.
            // Reuse the emptied cavity stack for the insertion's flips.
            check_size(q as usize + 1)?;
            self.t.grow(&[centre])?;
            self.t.make_room(1, budget);
            budget.charge(1)?;
            self.t.insert(q, &mut todo, budget)?;
            added += 1;
            inner.resize(self.t.tris.len(), false);
            self.t.visit_fan(q, |r| {
                if let Some(slot) = inner.get_mut(r.t as usize) {
                    *slot = true;
                }
                queue.push_back(r.t);
            })?;
        }
        Ok(added)
    }
}

/// Refuses more points than a table of triangles can hold, so that no insertion grows it past
/// what one allocation or the triangles' numbers allow.
fn check_size(total: usize) -> Result<(), CdtError> {
    if total > most_points(isize::MAX as usize) {
        return Err(CdtError::TooLarge { points: total });
    }
    Ok(())
}

/// The most triangles in a table of at most `bytes` bytes, each with a number below [`NONE`].
const fn most_triangles(bytes: usize) -> usize {
    let fit = bytes / size_of::<Tri>();
    if fit < NONE as usize {
        fit
    } else {
        NONE as usize
    }
}

/// The most points whose triangles are in such a table: each adds two to the first one.
const fn most_points(bytes: usize) -> usize {
    most_triangles(bytes).saturating_sub(1) / 2
}

/// The room a table with room for `held` triangles gets when it has to hold `need`: twice what
/// it had, so that adding points one by one stays cheap, but no more than `most` unless needed.
fn table_room(need: usize, held: usize, most: usize) -> usize {
    need.max(held.saturating_mul(2).min(most))
}

/// What [`Triangulation::refine_kept`] aims for and how far it may go.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Refine {
    /// The smallest angle (radians) a triangle keeps, where its segments allow.
    pub angle: f64,
    /// Triangles of smaller area are left as they are.
    pub least_area: f64,
    /// The most points added.
    pub most: usize,
}

/// The centre of the circle through `a`, `b`, `c`; none for three in a line.
fn circumcentre(a: Point2, b: Point2, c: Point2) -> Option<Point2> {
    let (bx, by) = (b.x - a.x, b.y - a.y);
    let (cx, cy) = (c.x - a.x, c.y - a.y);
    let d = 2.0 * (bx * cy - by * cx);
    if d == 0.0 || !d.is_finite() {
        return None;
    }
    let (b2, c2) = (bx * bx + by * by, cx * cx + cy * cy);
    let x = a.x + (cy * b2 - by * c2) / d;
    let y = a.y + (bx * c2 - cx * b2) / d;
    (x.is_finite() && y.is_finite()).then(|| Point2::new(x, y))
}

/// Whether `q` lies strictly inside the circle on the segment from `a` to `b` as diameter
/// (spade's `is_encroaching_edge`).
fn encroaches(a: Point2, b: Point2, q: Point2) -> bool {
    let (mx, my) = (0.5 * (a.x + b.x), 0.5 * (a.y + b.y));
    let r2 = 0.25 * ((a.x - b.x) * (a.x - b.x) + (a.y - b.y) * (a.y - b.y));
    (q.x - mx) * (q.x - mx) + (q.y - my) * (q.y - my) < r2
}

/// The indices of `p` along a Hilbert curve over their box, ties in `(x, y)` order (equal
/// points side by side).
fn hilbert_order(p: &[Point2]) -> Vec<u32> {
    // The key above the index: most points are alone in their cell, so sorting these numbers
    // is most of the work.
    let mut keyed: Vec<u64> = (0..)
        .zip(hilbert_keys(p))
        .map(|(i, k): (u64, u32)| u64::from(k) << 32 | i)
        .collect();
    keyed.sort_unstable();
    let at = |v: u64| p.get(v as u32 as usize).map_or((0.0, 0.0), |q| (q.x, q.y));
    for cell in keyed.chunk_by_mut(|a, b| a >> 32 == b >> 32) {
        cell.sort_by(|&a, &b| {
            let ((ax, ay), (bx, by)) = (at(a), at(b));
            ax.total_cmp(&bx).then(ay.total_cmp(&by))
        });
    }
    keyed.into_iter().map(|v| v as u32).collect()
}

/// Each point's place on a Hilbert curve of order 16 over the points' bounding box.
fn hilbert_keys(p: &[Point2]) -> Vec<u32> {
    let (mut lo, mut hi) = (
        Point2::new(f64::MAX, f64::MAX),
        Point2::new(f64::MIN, f64::MIN),
    );
    for q in p {
        lo = Point2::new(lo.x.min(q.x), lo.y.min(q.y));
        hi = Point2::new(hi.x.max(q.x), hi.y.max(q.y));
    }
    let cell = |v: f64, lo: f64, hi: f64| {
        let w = hi - lo;
        if w > 0.0 {
            // A float to int cast saturates, so a rounding past either end is clamped.
            (((v - lo) / w * f64::from(SIDE)) as u32).min(SIDE - 1)
        } else {
            0
        }
    };
    let mut x: Vec<u32> = p.iter().map(|q| cell(q.x, lo.x, hi.x)).collect();
    let mut y: Vec<u32> = p.iter().map(|q| cell(q.y, lo.y, hi.y)).collect();
    let mut d = vec![0_u32; p.len()];
    // perf: all points one level of the curve down, then the next level, with no branch: the
    // compiler takes four points at a time.
    for level in (0..SIDE.ilog2()).rev() {
        for ((x, y), d) in x.iter_mut().zip(&mut y).zip(&mut d) {
            let (rx, ry) = (*x >> level & 1, *y >> level & 1);
            *d = *d << 2 | ((3 * rx) ^ ry);
            // Rotate the quadrant: half a turn in the last one, then the axes swapped, in it
            // and in the first.
            let turn = if (rx, ry) == (1, 0) { SIDE - 1 } else { 0 };
            let (a, b) = (*x ^ turn, *y ^ turn);
            (*x, *y) = if ry == 0 { (b, a) } else { (a, b) };
        }
    }
    d
}

#[derive(Clone)]
struct Cdt {
    p: Vec<Point2>,
    /// The number of input points, excluding the enclosing triangle.
    n: u32,
    tris: Vec<Tri>,
    /// A triangle at each point, once inserted.
    at: Vec<u32>,
    /// Where a walk starts: the last triangle made or a known interior hit.
    last: u32,
}

enum Found {
    Inside(u32),
    OnSide(u32, usize),
}

/// A triangle round a point: its index, the point's corner, and its corners from the
/// point's on.
#[derive(Clone, Copy)]
struct Round {
    t: u32,
    i: usize,
    v: [u32; 3],
}

impl Cdt {
    fn new(points: &[Point2]) -> Result<Self, CdtError> {
        let n = u32::try_from(points.len())
            .ok()
            .filter(|&n| n < NONE - 3)
            .ok_or(CdtError::Lost)?;
        let (mut lo, mut hi) = (
            Point2::new(f64::MAX, f64::MAX),
            Point2::new(f64::MIN, f64::MIN),
        );
        for q in points {
            if !(q.x.is_finite() && q.y.is_finite()) {
                return Err(CdtError::Lost);
            }
            lo = Point2::new(lo.x.min(q.x), lo.y.min(q.y));
            hi = Point2::new(hi.x.max(q.x), hi.y.max(q.y));
        }
        let (cx, cy) = (0.5 * lo.x + 0.5 * hi.x, 0.5 * lo.y + 0.5 * hi.y);
        let span = (hi.x - lo.x).max(hi.y - lo.y);
        // Every point lies within `span` of the centre on each axis, so inside the triangle
        // `x, y >= -m`, `x + y <= 2m` about it with room to spare. The rounding of the centre
        // and of the corners must not take that room: at most `m / 4` at a corner, for `m` at
        // least four units in the last place of the centre. Only points on a line, or within
        // such a unit of each other, are given more than their span asks.
        let c = cx.abs().max(cy.abs());
        let room = if span > 0.0 { 4.0 * span } else { 1.0 };
        let m = room.max(4.0 * (c.next_up() - c));
        let outer = [
            Point2::new(cx - m, cy - m),
            Point2::new(cx + 3.0 * m, cy - m),
            Point2::new(cx - m, cy + 3.0 * m),
        ];
        // With finite corners every point is strictly inside, and the walks and flips end.
        if !outer.iter().all(|s| s.x.is_finite() && s.y.is_finite()) {
            return Err(CdtError::TooFar);
        }
        let mut p = Vec::with_capacity(points.len() + 3);
        p.extend(outer);
        // `-0.0` as `0.0`, so equal points sort together.
        p.extend(points.iter().map(|q| Point2::new(q.x + 0.0, q.y + 0.0)));
        let mut at = Vec::with_capacity(p.len());
        at.extend([0; 3]);
        at.resize(p.len(), NONE);
        let tris = vec![Tri {
            v: OUTER,
            n: [NONE; 3],
            c: [0; 3],
        }];
        Ok(Self {
            p,
            n,
            tris,
            at,
            last: 0,
        })
    }

    /// Append the new points, not yet inserted.
    fn grow(&mut self, points: &[Point2]) -> Result<(), CdtError> {
        let k = u32::try_from(points.len()).map_err(|_| CdtError::Lost)?;
        self.p
            .extend(points.iter().map(|q| Point2::new(q.x + 0.0, q.y + 0.0)));
        self.n += k;
        self.at.resize(self.p.len(), NONE);
        Ok(())
    }

    /// Makes room for the triangles of those of the next `points` insertions that `budget` can
    /// pay for, one unit each at the least.
    fn make_room(&mut self, points: usize, budget: &Budget) {
        let paid = usize::try_from(budget.remaining()).unwrap_or(usize::MAX);
        let (len, held) = (self.tris.len(), self.tris.capacity());
        let need = len.saturating_add(points.min(paid).saturating_mul(2));
        if need > held {
            let room = table_room(need, held, most_triangles(isize::MAX as usize));
            self.tris.reserve_exact(room.saturating_sub(len));
        }
    }

    fn pt(&self, v: u32) -> Result<Point2, CdtError> {
        self.p.get(slot(v)).copied().ok_or(CdtError::Lost)
    }

    fn tri(&self, t: u32) -> Result<Tri, CdtError> {
        self.tris.get(t as usize).copied().ok_or(CdtError::Lost)
    }

    fn tri_mut(&mut self, t: u32) -> Result<&mut Tri, CdtError> {
        self.tris.get_mut(t as usize).ok_or(CdtError::Lost)
    }

    fn orient(&self, a: u32, b: u32, c: u32) -> Result<Ordering, CdtError> {
        Ok(orient2d(self.pt(a)?, self.pt(b)?, self.pt(c)?))
    }

    /// The neighbour `u` of `t` turned so its first corner faces `t`, and that corner's
    /// place in `u`.
    fn facing(&self, t: u32, u: u32) -> Result<(Tri, usize), CdtError> {
        let ut = self.tri(u)?;
        let j = ut.n.iter().position(|&x| x == t).ok_or(CdtError::Lost)?;
        Ok((ut.turned(j), j))
    }

    /// Points the neighbour `of`'s side that faced `old` at `new`.
    fn repoint(
        &mut self,
        of: u32,
        old: u32,
        new: u32,
        watch: &mut impl Watch,
    ) -> Result<(), CdtError> {
        if of == NONE {
            return Ok(());
        }
        watch.read(of, self.tri(of)?);
        if let Some(x) = self.tri_mut(of)?.n.iter_mut().find(|x| **x == old) {
            *x = new;
        }
        Ok(())
    }

    /// Makes `t` the triangle at the point `v`, for each `(v, t)` of `at` in turn. The next walk
    /// starts at `last`.
    fn anchor<const N: usize>(
        &mut self,
        at: [(u32, u32); N],
        last: u32,
        watch: &mut impl Watch,
    ) -> Result<(), CdtError> {
        for (v, t) in at {
            watch.write(v);
            *self.at.get_mut(slot(v)).ok_or(CdtError::Lost)? = t;
        }
        self.last = last;
        Ok(())
    }

    /// The index the triangle made `ahead` after the next will have.
    fn next_id(&self, ahead: usize) -> Result<u32, CdtError> {
        u32::try_from(self.tris.len() + ahead)
            .ok()
            .filter(|&t| t != NONE)
            .ok_or(CdtError::Lost)
    }

    fn locate_from(&self, t: u32, q: Point2, budget: &mut Budget) -> Result<Found, CdtError> {
        self.locate_recording(t, q, budget, &mut ())
    }

    /// The triangle `q` is in: by a walk from `t`, and when that goes round, by a look at each
    /// triangle, which alone is charged: one unit per [`LOOKS`] triangles, walked and looked at.
    fn locate_recording(
        &self,
        mut t: u32,
        q: Point2,
        budget: &mut Budget,
        watch: &mut impl Watch,
    ) -> Result<Found, CdtError> {
        // Where the walk goes depends on the triangle it is in and on nothing before it, so a
        // walk that ends is in no triangle twice.
        for _ in 0..self.tris.len() {
            let tri = self.tri(t)?;
            watch.read(t, tri);
            match self.look(t, tri, q)? {
                Ok(found) => return Ok(found),
                Err(k) => match nth(tri.n, k) {
                    NONE => return Err(CdtError::Lost),
                    u => t = u,
                },
            }
        }
        // The walk goes round for ever. It cannot in a Delaunay mesh, but it can where a side is
        // an edge only because it is a constraint.
        budget.charge((2 * self.tris.len()).div_ceil(LOOKS) as u64)?;
        for (t, &tri) in (0..NONE).zip(&self.tris) {
            watch.read(t, tri);
            if let Ok(found) = self.look(t, tri, q)? {
                return Ok(found);
            }
        }
        Err(CdtError::Lost)
    }

    /// Where in the triangle `t` (`tri`) the point `q` is, or the first side `q` is beyond.
    #[inline]
    fn look(&self, t: u32, tri: Tri, q: Point2) -> Result<Result<Found, usize>, CdtError> {
        let mut on = None;
        for k in 0..3 {
            let [_, a, b] = turn(tri.v, k);
            match orient2d(self.pt(a)?, self.pt(b)?, q) {
                Ordering::Less => return Ok(Err(k)),
                Ordering::Equal => on = Some(k),
                Ordering::Greater => {}
            }
        }
        Ok(Ok(on.map_or(Found::Inside(t), |k| Found::OnSide(t, k))))
    }

    fn insert(
        &mut self,
        q: u32,
        todo: &mut Vec<(u32, usize)>,
        budget: &mut Budget,
    ) -> Result<(), CdtError> {
        self.insert_recording(q, todo, budget, &mut ())
    }

    fn insert_recording(
        &mut self,
        q: u32,
        todo: &mut Vec<(u32, usize)>,
        budget: &mut Budget,
        watch: &mut impl Watch,
    ) -> Result<(), CdtError> {
        debug_assert!(todo.is_empty());
        match self.locate_recording(self.last, self.pt(q)?, budget, watch)? {
            Found::Inside(t) => {
                let Tri {
                    v: [a, b, c],
                    n: [na, nb, nc],
                    c: [ca, cb, cc],
                } = self.tri(t)?;
                let (t1, t2) = (self.next_id(0)?, self.next_id(1)?);
                *self.tri_mut(t)? = Tri {
                    v: [q, b, c],
                    n: [na, t1, t2],
                    c: [ca, 0, 0],
                };
                self.tris.push(Tri {
                    v: [q, c, a],
                    n: [nb, t2, t],
                    c: [cb, 0, 0],
                });
                self.tris.push(Tri {
                    v: [q, a, b],
                    n: [nc, t, t1],
                    c: [cc, 0, 0],
                });
                self.anchor([(c, t1), (q, t2), (a, t2), (b, t2)], t2, watch)?;
                self.repoint(nb, t, t1, watch)?;
                self.repoint(nc, t, t2, watch)?;
                todo.extend([(t, 0), (t1, 0), (t2, 0)]);
            }
            Found::OnSide(t, k) => {
                // A point at a corner is on two of its sides: met only by a point added to
                // a triangulation made ([`Triangulation::insert`]); a fresh run refuses
                // equal points before inserting any.
                let at = self.pt(q)?;
                for v in self.tri(t)?.v {
                    if self.pt(v)? == at {
                        return Err(CdtError::Duplicate {
                            first: v.min(q),
                            second: v.max(q),
                        });
                    }
                }
                let Tri {
                    v: [a, b, c],
                    n: [u, nb, nc],
                    c: [m, cb, cc],
                } = self.tri(t)?.turned(k);
                if u == NONE {
                    return Err(CdtError::Lost);
                }
                watch.read(u, self.tri(u)?);
                // u is (d, c, b).
                let Tri {
                    v: [d, ..],
                    n: [_, mc, mb],
                    c: [_, uc, ub],
                } = self.facing(t, u)?.0;
                let (t1, u1) = (self.next_id(0)?, self.next_id(1)?);
                *self.tri_mut(t)? = Tri {
                    v: [a, b, q],
                    n: [u1, t1, nc],
                    c: [m, 0, cc],
                };
                self.tris.push(Tri {
                    v: [a, q, c],
                    n: [u, nb, t],
                    c: [m, cb, 0],
                });
                *self.tri_mut(u)? = Tri {
                    v: [d, c, q],
                    n: [t1, u1, mb],
                    c: [m, 0, ub],
                };
                self.tris.push(Tri {
                    v: [d, q, b],
                    n: [t, mc, u],
                    c: [m, uc, 0],
                });
                self.anchor([(a, t1), (c, u), (d, u1), (q, u1), (b, u1)], u1, watch)?;
                self.repoint(nb, t, t1, watch)?;
                self.repoint(mc, u, u1, watch)?;
                todo.extend([(t, 2), (t1, 1), (u, 2), (u1, 1)]);
            }
        }
        self.legalize(todo, false, budget, watch)
    }

    /// Flips the side opposite corner `k` of `t`: `t = (a, b, c)` and its neighbour
    /// `(d, c, b)` become `(a, b, d)` (kept as `t`) and `(a, d, c)` (kept as the neighbour).
    fn flip(
        &mut self,
        t: u32,
        k: usize,
        budget: &mut Budget,
        watch: &mut impl Watch,
    ) -> Result<u32, CdtError> {
        budget.charge(1)?;
        let Tri {
            v: [a, b, c],
            n: [u, nb, nc],
            c: [_, cb, cc],
        } = self.tri(t)?.turned(k);
        if u == NONE {
            return Err(CdtError::Lost);
        }
        let Tri {
            v: [d, ..],
            n: [_, mc, mb],
            c: [_, uc, ub],
        } = self.facing(t, u)?.0;
        *self.tri_mut(t)? = Tri {
            v: [a, b, d],
            n: [mc, u, nc],
            c: [uc, 0, cc],
        };
        *self.tri_mut(u)? = Tri {
            v: [a, d, c],
            n: [mb, nb, t],
            c: [ub, cb, 0],
        };
        self.anchor([(b, t), (a, u), (d, u), (c, u)], u, watch)?;
        self.repoint(mc, u, t, watch)?;
        self.repoint(nb, t, u, watch)?;
        Ok(u)
    }

    /// Lawson's flips from `todo` until every side reached is locally Delaunay or a
    /// constraint. After a flip the two far sides are checked again, and with `all` the two
    /// near ones too: an insertion's todo has the new point at its corner, so its near sides
    /// are new and Delaunay already.
    fn legalize(
        &mut self,
        todo: &mut Vec<(u32, usize)>,
        all: bool,
        budget: &mut Budget,
        watch: &mut impl Watch,
    ) -> Result<(), CdtError> {
        while let Some((t, k)) = todo.pop() {
            let Tri {
                v: [a, b, c],
                n: [u, ..],
                c: [m, ..],
            } = self.tri(t)?.turned(k);
            if u == NONE || m > 0 {
                continue;
            }
            watch.read(u, self.tri(u)?);
            let [d, ..] = self.facing(t, u)?.0.v;
            if incircle(self.pt(a)?, self.pt(b)?, self.pt(c)?, self.pt(d)?) == Ordering::Greater {
                let u = self.flip(t, k, budget, watch)?;
                todo.extend([(t, 0), (u, 0)]);
                if all {
                    todo.extend([(t, 2), (u, 1)]);
                }
            }
        }
        Ok(())
    }

    /// The triangles round `v`, counter-clockwise from the one `at` holds: a full turn for
    /// an inserted point.
    fn visit_fan(&self, v: u32, mut visit: impl FnMut(Round)) -> Result<(), CdtError> {
        let start = *self.at.get(slot(v)).ok_or(CdtError::Lost)?;
        let mut t = start;
        for _ in 0..=self.tris.len() {
            let tri = self.tri(t)?;
            let i = tri.v.iter().position(|&x| x == v).ok_or(CdtError::Lost)?;
            visit(Round {
                t,
                i,
                v: turn(tri.v, i),
            });
            // Across the side (v, tri.v[i + 2]): the next triangle counter-clockwise.
            t = nth(tri.n, (i + 1) % 3);
            if t == start {
                return Ok(());
            }
            if t == NONE {
                return Err(CdtError::Lost);
            }
        }
        Err(CdtError::Lost)
    }

    fn fan(&self, v: u32) -> Result<Vec<Round>, CdtError> {
        let mut out = Vec::new();
        self.visit_fan(v, |r| out.push(r))?;
        Ok(out)
    }

    /// The triangle with the side from `x` to `y` counter-clockwise, and the corner opposite.
    /// A crossed side may end at the enclosing triangle's corner, whose fan is open, so
    /// that end is looked up from the other.
    fn side(&self, x: u32, y: u32) -> Result<Option<(u32, usize)>, CdtError> {
        // A side needs only the first match. Walk the whole fan as
        // before, including the check that the turn closes.
        let mut side = None;
        if x < self.n {
            self.visit_fan(x, |r| {
                if side.is_none() && r.v[1] == y {
                    side = Some((r.t, (r.i + 2) % 3));
                }
            })?;
        } else {
            self.visit_fan(y, |r| {
                if side.is_none() && r.v[2] == x {
                    side = Some((r.t, (r.i + 1) % 3));
                }
            })?;
        }
        Ok(side)
    }

    /// Whether `w`, collinear with `a` and `b`, lies on the ray from `a` through `b`.
    fn ahead(&self, a: u32, b: u32, w: u32) -> Result<bool, CdtError> {
        let (a, b, w) = (self.pt(a)?, self.pt(b)?, self.pt(w)?);
        Ok(if a.x == b.x {
            (w.y > a.y) == (b.y > a.y)
        } else {
            (w.x > a.x) == (b.x > a.x)
        })
    }

    fn mark(&mut self, t: u32, k: usize) -> Result<(), CdtError> {
        let u = nth(self.tri(t)?.n, k);
        self.tri_mut(t)?.bump(k);
        if u == NONE {
            return Err(CdtError::Lost);
        }
        let (_, j) = self.facing(t, u)?;
        self.tri_mut(u)?.bump(j);
        Ok(())
    }

    /// Makes the side from `a` to `b` no segment, on both its triangles; returns how many
    /// times it was one (none where it is no side).
    fn unmark(&mut self, a: u32, b: u32) -> Result<u8, CdtError> {
        let Some((t, k)) = self.side(a, b)? else {
            return Ok(0);
        };
        let uses = nth(self.tri(t)?.c, k);
        if uses == 0 {
            return Ok(0);
        }
        let u = nth(self.tri(t)?.n, k);
        if u == NONE {
            return Err(CdtError::Lost);
        }
        let (_, j) = self.facing(t, u)?;
        for (x, i) in [(t, k), (u, j)] {
            let [c0, c1, c2] = &mut self.tri_mut(x)?.c;
            *match i % 3 {
                0 => c0,
                1 => c1,
                _ => c2,
            } = 0;
        }
        Ok(uses)
    }

    fn constrain(
        &mut self,
        a: u32,
        b: u32,
        lenient: Lenient,
        budget: &mut Budget,
    ) -> Result<(), CdtError> {
        let mut todo = vec![(a, b)];
        while let Some((a, b)) = todo.pop() {
            if let Some((t, k)) = self.side(a, b)? {
                self.mark(t, k)?;
                continue;
            }
            // `crossed` only reads, so a piece left out changes nothing.
            let walk = match self.crossed(a, b) {
                Err(CdtError::Crossing) if lenient == Lenient::Yes => continue,
                walk => walk?,
            };
            match walk {
                Walk::Hit(w) => todo.extend([(w, b), (a, w)]),
                Walk::Crossed(sides) => {
                    let made = self.clear(a, b, sides, budget)?;
                    let (t, k) = self.side(a, b)?.ok_or(CdtError::Lost)?;
                    self.mark(t, k)?;
                    let mut again = Vec::new();
                    for (x, y) in made {
                        if let Some(s) = self.side(x, y)? {
                            again.push(s);
                        }
                    }
                    self.legalize(&mut again, true, budget, &mut ())?;
                }
            }
        }
        Ok(())
    }

    /// The sides the segment from `a` to `b` crosses, each as (right end, left end), or the
    /// first point it runs through.
    fn crossed(&self, a: u32, b: u32) -> Result<Walk, CdtError> {
        let mut start = None;
        for r in self.fan(a)? {
            let [_, y, z] = r.v;
            let (sy, sz) = (self.orient(a, b, y)?, self.orient(a, b, z)?);
            if sy == Ordering::Equal && self.ahead(a, b, y)? {
                return Ok(Walk::Hit(y));
            }
            if sz == Ordering::Equal && self.ahead(a, b, z)? {
                return Ok(Walk::Hit(z));
            }
            if sy == Ordering::Less && sz == Ordering::Greater {
                start = Some(r);
                break;
            }
        }
        let Round {
            mut t,
            i: mut k,
            v: [_, mut r, mut l],
        } = start.ok_or(CdtError::Lost)?;
        let mut sides = Vec::new();
        for _ in 0..=self.tris.len() {
            let Tri {
                n: [u, ..],
                c: [m, ..],
                ..
            } = self.tri(t)?.turned(k);
            if m > 0 {
                return Err(CdtError::Crossing);
            }
            sides.push((r, l));
            if u == NONE {
                return Err(CdtError::Lost);
            }
            let (ut, j) = self.facing(t, u)?;
            let [w, ..] = ut.v;
            if w == b {
                return Ok(Walk::Crossed(sides));
            }
            // u is (w, l, r).
            match self.orient(a, b, w)? {
                Ordering::Equal => return Ok(Walk::Hit(w)),
                // Next the side (r, w), opposite l.
                Ordering::Greater => {
                    l = w;
                    k = (j + 1) % 3;
                }
                // Next the side (w, l), opposite r.
                Ordering::Less => {
                    r = w;
                    k = (j + 2) % 3;
                }
            }
            t = u;
        }
        Err(CdtError::Lost)
    }

    /// Flips the crossed sides away (Sloan); returns the sides made that do not cross.
    fn clear(
        &mut self,
        a: u32,
        b: u32,
        sides: Vec<(u32, u32)>,
        budget: &mut Budget,
    ) -> Result<Vec<(u32, u32)>, CdtError> {
        let cap = 16 * sides.len() * sides.len() + 64;
        let mut queue: VecDeque<(u32, u32)> = sides.into();
        let mut made = Vec::new();
        let mut turns = 0;
        while let Some((x, y)) = queue.pop_front() {
            turns += 1;
            if turns > cap {
                return Err(CdtError::Lost);
            }
            let (t, k) = match self.side(x, y)? {
                Some(s) => s,
                None => self.side(y, x)?.ok_or(CdtError::Lost)?,
            };
            let Tri {
                v: [p, x, y],
                n: [u, ..],
                ..
            } = self.tri(t)?.turned(k);
            let [q, ..] = self.facing(t, u)?.0.v;
            // The quadrilateral (p, x, q, y), counter-clockwise; strictly convex when both
            // new triangles are.
            let convex = self.orient(p, x, q)? == Ordering::Greater
                && self.orient(q, y, p)? == Ordering::Greater;
            if !convex {
                queue.push_back((x, y));
                continue;
            }
            self.flip(t, k, budget, &mut ())?;
            let (sp, sq) = (self.orient(a, b, p)?, self.orient(a, b, q)?);
            let crosses = (sp == Ordering::Less && sq == Ordering::Greater)
                || (sp == Ordering::Greater && sq == Ordering::Less);
            if crosses {
                queue.push_back((p, q));
            } else {
                made.push((p, q));
            }
        }
        Ok(made)
    }

    /// Whether each triangle is the region's: on the odd side of the constraints, with input
    /// corners only (as [`Cdt::inside`] takes them).
    fn sides(&self, lenient: Lenient) -> Result<Vec<bool>, CdtError> {
        let mut out = vec![false; self.tris.len()];
        for (slot, (tri, s)) in out
            .iter_mut()
            .zip(self.tris.iter().zip(self.parity(lenient)?))
        {
            *slot = s == 1 && tri.v.iter().all(|&v| v < self.n);
        }
        Ok(out)
    }

    /// The location of triangle `from`'s circumcentre `q` when it may go in ([`Triangulation::refine_kept`]):
    /// seen from `from` ([`Cdt::sees`]), strictly inside a triangle of the region (`inner`) or on
    /// a side of it that is no segment, at no point, and inside the diametral circle of no
    /// segment its insertion's cavity reaches (the triangles whose circumcircle holds it,
    /// walked across sides that are no segment).
    fn takes(
        &self,
        from: u32,
        q: Point2,
        inner: &[bool],
        todo: &mut Vec<(u32, usize)>,
        budget: &mut Budget,
    ) -> Result<Option<Found>, CdtError> {
        let is_inner = |t: u32| inner.get(t as usize).copied().unwrap_or(false);
        // Past the enclosing triangle (a sliver's circumcentre far out) is outside the region,
        // and the walk would leave the triangulation.
        let [s0, s1, s2] = OUTER.map(|v| self.pt(v));
        let (s0, s1, s2) = (s0?, s1?, s2?);
        if [(s0, s1), (s1, s2), (s2, s0)]
            .iter()
            .any(|&(a, b)| orient2d(a, b, q) != Ordering::Greater)
        {
            return Ok(None);
        }
        let Some(seen) = self.sees(from, q)? else {
            return Ok(None);
        };
        // A rejected centre can leave sides on the stack.
        todo.clear();
        // perf: the walk starts where `sees` ended, whose closure holds `q`.
        let found = self.locate_from(seen, q, budget)?;
        match found {
            Found::Inside(t) => {
                if !is_inner(t) {
                    return Ok(None);
                }
                todo.extend([(t, 0), (t, 1), (t, 2)]);
            }
            Found::OnSide(t, k) => {
                let tri = self.tri(t)?.turned(k);
                let [u, ..] = tri.n;
                if !is_inner(t) || tri.c[0] > 0 || u == NONE {
                    return Ok(None);
                }
                for v in tri.v {
                    if self.pt(v)? == q {
                        return Ok(None);
                    }
                }
                let (_, j) = self.facing(t, u)?;
                todo.extend([
                    (t, (k + 1) % 3),
                    (t, (k + 2) % 3),
                    (u, (j + 1) % 3),
                    (u, (j + 2) % 3),
                ]);
            }
        }
        let mut steps = 4 * self.tris.len() + 8;
        while let Some((t, k)) = todo.pop() {
            steps = steps.checked_sub(1).ok_or(CdtError::Lost)?;
            let Tri {
                v: [_, b, c],
                n: [u, ..],
                c: [m, ..],
            } = self.tri(t)?.turned(k);
            if m > 0 || u == NONE {
                if encroaches(self.pt(b)?, self.pt(c)?, q) {
                    return Ok(None);
                }
                continue;
            }
            // u is (d, c, b), counter-clockwise.
            let (ut, j) = self.facing(t, u)?;
            let [d, ..] = ut.v;
            if incircle(self.pt(d)?, self.pt(c)?, self.pt(b)?, q) == Ordering::Greater {
                todo.extend([(u, (j + 1) % 3), (u, (j + 2) % 3)]);
            }
        }
        Ok(Some(found))
    }

    /// The triangle whose closure holds `q`, if `q` is seen from triangle `t`: in it, or
    /// reached from the corner whose angle holds it strictly by a straight path through no
    /// segment and no point; none if it is not seen. A centre across a segment from its
    /// triangle is not the centre of an empty circle: its insertion's cavity stops at the
    /// segment, so the triangle outlives its own centre (Shewchuk 2002, "Delaunay refinement
    /// algorithms for triangular mesh generation": a centre hidden by a segment means the
    /// segment is encroached, which Ruppert's refinement splits and a fill that keeps its
    /// segments whole leaves).
    fn sees(&self, t: u32, q: Point2) -> Result<Option<u32>, CdtError> {
        let tri = self.tri(t)?;
        let mut start = None;
        for k in 0..3 {
            let [a, b, c] = turn(tri.v, k);
            let (pa, pb, pc) = (self.pt(a)?, self.pt(b)?, self.pt(c)?);
            if orient2d(pa, pb, q) == Ordering::Greater && orient2d(pc, pa, q) == Ordering::Greater
            {
                if orient2d(pb, pc, q) != Ordering::Less {
                    return Ok(Some(t));
                }
                start = Some((pa, k));
                break;
            }
        }
        let Some((origin, mut k)) = start else {
            return Ok(None);
        };
        // Across the side opposite corner `k` of `t`, on the path from `origin` to `q`.
        let mut t = t;
        for _ in 0..=self.tris.len() {
            let Tri {
                n: [u, ..],
                c: [m, ..],
                ..
            } = self.tri(t)?.turned(k);
            if m > 0 {
                return Ok(None);
            }
            if u == NONE {
                return Err(CdtError::Lost);
            }
            // u is (w, l, r), counter-clockwise.
            let (ut, j) = self.facing(t, u)?;
            let [w, l, r] = ut.v;
            let (pw, pl, pr) = (self.pt(w)?, self.pt(l)?, self.pt(r)?);
            if orient2d(pr, pw, q) != Ordering::Less && orient2d(pw, pl, q) != Ordering::Less {
                return Ok(Some(u));
            }
            match orient2d(origin, q, pw) {
                Ordering::Equal => return Ok(None),
                // Next the side (r, w), opposite l.
                Ordering::Greater => k = (j + 1) % 3,
                // Next the side (w, l), opposite r.
                Ordering::Less => k = (j + 2) % 3,
            }
            t = u;
        }
        Err(CdtError::Lost)
    }

    /// Each triangle's side of the constraints: 1 the odd side, 0 the even.
    fn parity(&self, lenient: Lenient) -> Result<Vec<u8>, CdtError> {
        const UNSEEN: u8 = 2;
        let mut side = vec![UNSEEN; self.tris.len()];
        let start = *self.at.first().ok_or(CdtError::Lost)?;
        *side.get_mut(start as usize).ok_or(CdtError::Lost)? = 0;
        let mut stack = vec![start];
        while let Some(t) = stack.pop() {
            let tri = self.tri(t)?;
            let s = *side.get(t as usize).ok_or(CdtError::Lost)?;
            for (u, c) in tri.n.into_iter().zip(tri.c) {
                if u == NONE {
                    continue;
                }
                let want = s ^ (c & 1);
                let slot = side.get_mut(u as usize).ok_or(CdtError::Lost)?;
                match *slot {
                    UNSEEN => {
                        *slot = want;
                        stack.push(u);
                    }
                    got if got != want && lenient == Lenient::No => return Err(CdtError::Parity),
                    _ => {}
                }
            }
        }
        Ok(side)
    }

    /// The triangles on the odd side of the constraints, input corners only.
    fn inside(&self, lenient: Lenient) -> Result<Vec<[u32; 3]>, CdtError> {
        let side = self.parity(lenient)?;
        let mut out = Vec::new();
        for (tri, &s) in self.tris.iter().zip(&side) {
            if s == 1 {
                if tri.v.iter().any(|&v| v >= self.n) {
                    if lenient == Lenient::Yes {
                        continue;
                    }
                    return Err(CdtError::Parity);
                }
                out.push(tri.v);
            }
        }
        Ok(out)
    }
}

enum Walk {
    Hit(u32),
    Crossed(Vec<(u32, u32)>),
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::float_cmp)]
    use std::collections::HashMap;

    use super::*;
    use scx_base::hash::Rng;
    use scx_num::fmath;
    use scx_num::predicates::orient2d;

    fn p(x: f64, y: f64) -> Point2 {
        Point2::new(x, y)
    }

    /// The closed rings as points and segments.
    fn rings(rings: &[Vec<Point2>]) -> (Vec<Point2>, Vec<[u32; 2]>) {
        let (mut pts, mut segs) = (Vec::new(), Vec::new());
        for r in rings {
            let base = pts.len() as u32;
            pts.extend_from_slice(r);
            let n = r.len() as u32;
            segs.extend((0..n).map(|k| [base + k, base + (k + 1) % n]));
        }
        (pts, segs)
    }

    fn run(pts: &[Point2], segs: &[[u32; 2]]) -> Result<Vec<[u32; 3]>, CdtError> {
        triangulate(pts, segs, &mut Budget::unlimited())
    }

    fn shoelace(r: &[Point2]) -> f64 {
        (0..r.len())
            .map(|k| {
                let (a, b) = (r[k], r[(k + 1) % r.len()]);
                a.x * b.y - a.y * b.x
            })
            .sum::<f64>()
            / 2.0
    }

    /// Every triangle strictly counter-clockwise, each side used once each way at most,
    /// every segment a side, every side not a segment locally Delaunay, and the count.
    fn check(pts: &[Point2], segs: &[[u32; 2]], tris: &[[u32; 3]], count: usize) {
        assert_eq!(tris.len(), count);
        let mut sides: HashMap<(u32, u32), u32> = HashMap::new();
        for (t, &[a, b, c]) in tris.iter().enumerate() {
            let [pa, pb, pc] = [a, b, c].map(|i| pts[i as usize]);
            assert_eq!(orient2d(pa, pb, pc), Ordering::Greater, "{t}");
            for (x, y) in [(a, b), (b, c), (c, a)] {
                assert!(sides.insert((x, y), t as u32).is_none(), "side twice");
            }
        }
        let constrained = |x: u32, y: u32| segs.iter().any(|s| *s == [x, y] || *s == [y, x]);
        for &[a, b] in segs {
            assert!(
                sides.contains_key(&(a, b)) || sides.contains_key(&(b, a)),
                "segment {a} {b}"
            );
        }
        for (&(x, y), &t) in &sides {
            let Some(&u) = sides.get(&(y, x)) else {
                continue;
            };
            if constrained(x, y) {
                continue;
            }
            let apex = |t: u32, x: u32, y: u32| {
                *tris[t as usize]
                    .iter()
                    .find(|&&v| v != x && v != y)
                    .unwrap()
            };
            let (c, d) = (apex(t, x, y), apex(u, x, y));
            let at = |i: u32| pts[i as usize];
            assert_ne!(
                incircle(at(x), at(y), at(c), at(d)),
                Ordering::Greater,
                "side {x} {y} not Delaunay"
            );
        }
    }

    fn area(pts: &[Point2], tris: &[[u32; 3]]) -> f64 {
        tris.iter()
            .map(|t| shoelace(&t.map(|i| pts[i as usize])))
            .sum()
    }

    /// The triangles as coordinates, each from its least corner, sorted: what a run means
    /// whatever the indices.
    fn shape(pts: &[Point2], tris: &[[u32; 3]]) -> Vec<[(u64, u64); 3]> {
        let key = |i: u32| (pts[i as usize].x.to_bits(), pts[i as usize].y.to_bits());
        let mut out: Vec<_> = tris
            .iter()
            .map(|t| {
                let k = t.map(key);
                let m = (0..3).min_by_key(|&i| k[i]).unwrap();
                [k[m], k[(m + 1) % 3], k[(m + 2) % 3]]
            })
            .collect();
        out.sort_unstable();
        out
    }

    fn star(rng: &mut Rng, n: usize, centre: Point2, r: f64) -> Vec<Point2> {
        (0..n)
            .map(|k| {
                let a = core::f64::consts::TAU * k as f64 / n as f64;
                let s = r * (0.3 + 0.7 * rng.next_f64());
                p(centre.x + s * fmath::cos(a), centre.y + s * fmath::sin(a))
            })
            .collect()
    }

    #[test]
    fn a_square_is_two_triangles() {
        let (pts, segs) = rings(&[vec![p(0.0, 0.0), p(1.0, 0.0), p(1.0, 1.0), p(0.0, 1.0)]]);
        let tris = run(&pts, &segs).unwrap();
        check(&pts, &segs, &tris, 2);
        assert_eq!(area(&pts, &tris), 1.0);
    }

    #[test]
    fn stars_with_holes_hold_every_rule() {
        let mut rng = Rng::new(0x7a2);
        for case in 0..60 {
            let n = 5 + case * 3;
            let outer = star(&mut rng, n, p(0.0, 0.0), 10.0);
            let mut all = vec![outer];
            // Holes: small clockwise squares well inside the star's least radius.
            let holes = case % 4;
            for h in 0..holes {
                let c = p(-1.5 + 1.5 * h as f64, 0.2 * h as f64);
                let s = 0.4;
                all.push(vec![
                    p(c.x - s, c.y - s),
                    p(c.x - s, c.y + s),
                    p(c.x + s, c.y + s),
                    p(c.x + s, c.y - s),
                ]);
            }
            let (pts, segs) = rings(&all);
            let tris = run(&pts, &segs).unwrap();
            check(&pts, &segs, &tris, pts.len() - 2 + 2 * holes);
            let truth: f64 = all.iter().map(|r| shoelace(r)).sum();
            assert!((area(&pts, &tris) - truth).abs() < 1e-9 * truth, "{case}");
        }
    }

    #[test]
    fn a_comb_needs_many_flips_to_constrain() {
        // Long thin teeth: every tooth's sides cross the unconstrained Delaunay edges.
        let mut ring = vec![p(0.0, 0.0), p(41.0, 0.0)];
        for k in (0..20).rev() {
            let x = 2.0 * f64::from(k);
            ring.extend([
                p(x + 2.0, 30.0),
                p(x + 1.0, 30.0),
                p(x + 1.0, 1.0),
                p(x + 0.5, 1.0),
            ]);
        }
        ring.pop();
        ring.push(p(0.0, 30.0));
        let truth = shoelace(&ring);
        assert!(truth > 0.0);
        let (pts, segs) = rings(&[ring]);
        let tris = run(&pts, &segs).unwrap();
        check(&pts, &segs, &tris, pts.len() - 2);
        assert!((area(&pts, &tris) - truth).abs() < 1e-9 * truth);
    }

    #[test]
    fn the_result_is_a_function_of_the_point_and_segment_sets() {
        let mut rng = Rng::new(5);
        let outer = star(&mut rng, 40, p(3.0, -2.0), 6.0);
        let hole = vec![p(2.5, -2.5), p(2.5, -1.5), p(3.5, -1.5), p(3.5, -2.5)];
        let (pts, segs) = rings(&[outer.clone(), hole.clone()]);
        let want = shape(&pts, &run(&pts, &segs).unwrap());
        for turn in 1..8 {
            // Rotate the rings, permute the indices, shuffle and flip the segments.
            let mut o = outer.clone();
            o.rotate_left(turn * 3);
            let mut h = hole.clone();
            h.rotate_left(turn % 4);
            let (pts, segs) = rings(&[h, o]);
            let n = pts.len();
            let perm: Vec<usize> = (0..n).map(|i| (i * 7 + turn) % n).collect();
            let mut moved = vec![p(0.0, 0.0); n];
            for (i, &j) in perm.iter().enumerate() {
                moved[j] = pts[i];
            }
            let mut s: Vec<[u32; 2]> = segs
                .iter()
                .map(|&[a, b]| [perm[a as usize] as u32, perm[b as usize] as u32])
                .map(|[a, b]| if turn % 2 == 0 { [b, a] } else { [a, b] })
                .collect();
            s.reverse();
            assert_eq!(shape(&moved, &run(&moved, &s).unwrap()), want, "{turn}");
        }
    }

    #[test]
    fn collinear_runs_are_kept_whole() {
        // A rectangle with 30 points along each side: no triangle is flat.
        let mut ring = Vec::new();
        let k = 30;
        for i in 0..k {
            ring.push(p(f64::from(i) / f64::from(k) * 3.0, 0.0));
        }
        for i in 0..k {
            ring.push(p(3.0, f64::from(i) / f64::from(k)));
        }
        for i in 0..k {
            ring.push(p(3.0 - f64::from(i) / f64::from(k) * 3.0, 1.0));
        }
        for i in 0..k {
            ring.push(p(0.0, 1.0 - f64::from(i) / f64::from(k)));
        }
        let (pts, segs) = rings(&[ring]);
        let tris = run(&pts, &segs).unwrap();
        check(&pts, &segs, &tris, pts.len() - 2);
        assert!((area(&pts, &tris) - 3.0).abs() < 1e-12);
    }

    #[test]
    fn cocircular_points_and_grids_triangulate_deterministically() {
        // A regular 24-gon (cocircular to rounding, often exactly in pairs) and a square
        // grid (every cell's corners exactly cocircular), as free points in a square.
        let n = 24;
        let gon: Vec<Point2> = (0..n)
            .map(|k| {
                let a = core::f64::consts::TAU * f64::from(k) / f64::from(n);
                p(fmath::cos(a), fmath::sin(a))
            })
            .collect();
        let (pts, segs) = rings(core::slice::from_ref(&gon));
        let tris = run(&pts, &segs).unwrap();
        check(&pts, &segs, &tris, 22);
        let mut turned = gon;
        turned.rotate_left(5);
        let (pts2, segs2) = rings(&[turned]);
        assert_eq!(
            shape(&pts, &tris),
            shape(&pts2, &run(&pts2, &segs2).unwrap())
        );

        let m = 8;
        let side = |i: u32| f64::from(i);
        let mut ring = Vec::new();
        for i in 0..m {
            ring.push(p(side(i), 0.0));
        }
        for i in 0..m {
            ring.push(p(side(m), side(i)));
        }
        for i in 0..m {
            ring.push(p(side(m - i), side(m)));
        }
        for i in 0..m {
            ring.push(p(0.0, side(m - i)));
        }
        let (mut pts, segs) = rings(&[ring]);
        for i in 1..m {
            for j in 1..m {
                pts.push(p(side(i), side(j)));
            }
        }
        let tris = run(&pts, &segs).unwrap();
        // 2n - 2 - B for n points with B on the hull: every cell is two triangles.
        let (all, hull) = (pts.len(), 4 * m as usize);
        check(&pts, &segs, &tris, 2 * all - 2 - hull);
        assert_eq!(tris.len(), 2 * (m * m) as usize);
        let mut rev = pts.clone();
        rev.reverse();
        let last = pts.len() as u32 - 1;
        let segs_rev: Vec<[u32; 2]> = segs.iter().map(|&[a, b]| [last - a, last - b]).collect();
        assert_eq!(
            shape(&pts, &tris),
            shape(&rev, &run(&rev, &segs_rev).unwrap())
        );
    }

    #[test]
    fn near_duplicate_points_one_ulp_apart_are_distinct() {
        let e = 1.0_f64.next_up();
        let ring = vec![
            p(0.0, 0.0),
            p(1.0, 0.0),
            p(e, 0.5),
            p(1.0, 1.0),
            p(0.0, 1.0),
        ];
        let (pts, segs) = rings(core::slice::from_ref(&ring));
        let tris = run(&pts, &segs).unwrap();
        check(&pts, &segs, &tris, 3);
        // A notch one ulp deep, the other way.
        let d = 1.0_f64.next_down();
        let ring = vec![
            p(0.0, 0.0),
            p(1.0, 0.0),
            p(1.0, 0.4),
            p(d, 0.5),
            p(1.0, 0.6),
            p(1.0, 1.0),
            p(0.0, 1.0),
        ];
        let (pts, segs) = rings(&[ring]);
        let tris = run(&pts, &segs).unwrap();
        check(&pts, &segs, &tris, 5);
    }

    #[test]
    fn a_point_on_a_segment_splits_it() {
        // The hole's corner touches the outer ring's bottom side between its ends.
        let pts = vec![
            p(0.0, 0.0),
            p(4.0, 0.0),
            p(4.0, 4.0),
            p(0.0, 4.0),
            p(2.0, 0.0),
            p(1.0, 1.0),
            p(3.0, 1.0),
        ];
        // Outer ring 0-1-2-3; hole 4-5-6 (clockwise) touching at 4.
        let segs = vec![[0, 1], [1, 2], [2, 3], [3, 0], [4, 5], [5, 6], [6, 4]];
        let tris = run(&pts, &segs).unwrap();
        assert!((area(&pts, &tris) - (16.0 - 1.0)).abs() < 1e-12);
        for &[a, b, c] in &tris {
            assert_eq!(
                orient2d(pts[a as usize], pts[b as usize], pts[c as usize]),
                Ordering::Greater
            );
        }
    }

    #[test]
    fn a_slit_used_twice_keeps_both_sides() {
        let pts = vec![
            p(0.0, 0.0),
            p(2.0, 0.0),
            p(2.0, 2.0),
            p(0.0, 2.0),
            p(1.0, 1.0),
        ];
        let segs = vec![[0, 1], [1, 2], [2, 4], [4, 2], [2, 3], [3, 0]];
        let tris = run(&pts, &segs).unwrap();
        assert!((area(&pts, &tris) - 4.0).abs() < 1e-12);
        assert_eq!(tris.len(), 4);
    }

    /// The pin's `crossing_loops_are_refused_unless_lenient`: a bow tie (its two diagonals
    /// cross) is refused, and filled leniently with the crossing side left out, the triangles
    /// counter-clockwise and within the square the points span (PF1475).
    #[test]
    fn crossing_loops_are_refused_unless_lenient() {
        let pts = vec![p(0.0, 0.0), p(1.0, 1.0), p(1.0, 0.0), p(0.0, 1.0)];
        let segs = vec![[0, 1], [1, 2], [2, 3], [3, 0]];
        assert_eq!(run(&pts, &segs), Err(CdtError::Crossing));
        let tris = triangulate_as(&pts, &segs, Lenient::Yes, &mut Budget::unlimited()).unwrap();
        assert!(!tris.is_empty());
        for &[a, b, c] in &tris {
            assert_eq!(
                orient2d(pts[a as usize], pts[b as usize], pts[c as usize]),
                Ordering::Greater
            );
        }
        let filled = area(&pts, &tris);
        assert!(filled > 0.0 && filled <= 1.0 + 1e-12, "{filled}");
        // With nothing crossing, the lenient fill is the strict one.
        let square = vec![p(0.0, 0.0), p(1.0, 0.0), p(1.0, 1.0), p(0.0, 1.0)];
        let sides = vec![[0, 1], [1, 2], [2, 3], [3, 0]];
        assert_eq!(
            triangulate_as(&square, &sides, Lenient::Yes, &mut Budget::unlimited()),
            run(&square, &sides)
        );
    }

    /// Coordinates far below the rest are exact input, not noise: a square whose corners sit
    /// at `1e-300` and `-1e-310` triangulates into its two triangles with no point added (the
    /// pin snaps such values to zero before it triangulates; the exact predicates need no snap).
    #[test]
    fn coordinates_that_underflow_are_exact() {
        let pts = vec![p(1e-300, 0.0), p(1.0, -1e-310), p(1.0, 1.0), p(0.0, 1.0)];
        let segs = vec![[0, 1], [1, 2], [2, 3], [3, 0]];
        let tris = run(&pts, &segs).unwrap();
        check(&pts, &segs, &tris, 2);
        assert!((area(&pts, &tris) - 1.0).abs() < 1e-12);
    }

    #[test]
    fn points_the_enclosing_triangle_cannot_hold_are_refused() {
        let run = |pts: &[Point2], segs: &[[u32; 2]]| {
            triangulate_as(pts, segs, Lenient::Yes, &mut Budget::new(20_000))
        };
        // The corners are past every number: the segments' walk did not end.
        let far = [
            p(1e308, 0.07),
            p(0.2, 0.14),
            p(0.1, 0.14),
            p(0.0, 0.0),
            p(0.1, 0.07),
            p(0.2, 0.0),
            p(0.0, 0.14),
        ];
        let segs = [[0, 2], [2, 6], [6, 0], [0, 2], [0, 2]];
        assert_eq!(run(&far, &segs), Err(CdtError::TooFar));
        assert_eq!(CdtError::TooFar.kind(), ErrorKind::Refused);
        // The span itself is past every number.
        let apart = [p(-1.5e308, 0.0), p(1.5e308, 0.0), p(0.0, 1.0)];
        assert_eq!(run(&apart, &[]), Err(CdtError::TooFar));
        // Where a margin of the points' own span rounds away.
        assert_eq!(run(&[p(1e16, 0.0)], &[]), Ok(Vec::new()));
        let flat = [p(0.0, 1e16), p(1e-3, 1e16), p(3e-3, 1e16)];
        assert_eq!(run(&flat, &[[0, 1], [1, 2], [2, 0]]), Ok(Vec::new()));
        let twice = [p(1e17, 0.0); 2];
        let equal = CdtError::Duplicate {
            first: 0,
            second: 1,
        };
        assert_eq!(run(&twice, &[]), Err(equal));
        assert_eq!(run(&[p(1e15, 0.0)], &[]), Ok(Vec::new()));
        assert_eq!(run(&[], &[]), Ok(Vec::new()));
        // Large, with room for the corners.
        let large = [p(0.0, 0.0), p(1e307, 0.0), p(0.0, 1e307)];
        assert_eq!(run(&large, &[[0, 1], [1, 2], [2, 0]]).unwrap().len(), 1);
    }

    /// Points a few units in the last place apart, far from the origin on either axis or both:
    /// the enclosing triangle holds them strictly, though its corners round.
    #[test]
    fn the_enclosing_triangle_holds_points_far_from_the_origin() {
        for (cx, cy) in [
            (1e16, 0.0),
            (0.0, -1e16),
            (1e16, 1e16),
            (-3e300, 7e299),
            (0.1, 3e9),
        ] {
            let unit = |c: f64| c.abs().next_up() - c.abs();
            let (ux, uy) = (unit(cx), unit(cy));
            for k in 0..256_u32 {
                let at = |i: u32| {
                    let (a, b) = ((k >> (2 * i)) & 3, ((k * 7 + i) >> i) & 3);
                    p(cx + f64::from(a) * ux, cy + f64::from(b) * uy)
                };
                let pts = [at(0), at(1), at(2), at(3)];
                for n in 1..=4 {
                    let pts = pts.get(..n).unwrap();
                    let t = Cdt::new(pts).unwrap();
                    let [a, b, c, inner @ ..] = t.p.as_slice() else {
                        panic!("three corners");
                    };
                    for q in inner {
                        for (u, v) in [(a, b), (b, c), (c, a)] {
                            assert_eq!(orient2d(*u, *v, *q), Ordering::Greater, "{pts:?}");
                        }
                    }
                }
            }
        }
    }

    /// The size of the table of triangles, without allocating one.
    #[test]
    fn the_table_of_triangles_has_a_size_that_can_be_allocated() {
        // A 32-bit target: 2^25 - 1 points fit in an allocation, one more does not.
        let small = i32::MAX as usize;
        assert_eq!(most_points(small), (1 << 25) - 1);
        let bytes = |points: usize| (2 * points + 1) * size_of::<Tri>();
        // An allocation's size, rounded up to its alignment, is at most `isize::MAX`.
        let largest = small - (align_of::<Tri>() - 1);
        assert!(bytes(most_points(small)) <= largest);
        assert!(bytes(most_points(small) + 1) > largest);
        // A 64-bit one: the triangles' numbers end first.
        #[cfg(target_pointer_width = "64")]
        {
            assert_eq!(most_points(isize::MAX as usize), (1 << 31) - 1);
            let points = 1_usize << 31;
            assert_eq!(check_size(points), Err(CdtError::TooLarge { points }));
            assert_eq!(check_size(points - 1), Ok(()));
        }
        assert_eq!((most_triangles(0), most_points(0)), (0, 0));
        // Doubled while that fits, then what there is, and never less than needed.
        assert_eq!(table_room(5, 4, 100), 8);
        assert_eq!(table_room(61, 60, 100), 100);
        assert_eq!(table_room(99, 4, 100), 99);
    }

    /// Room is made for the points the budget can pay for, and only after equal points are
    /// looked for, which are refused before a budget that is used up.
    #[test]
    fn room_is_made_for_points_that_can_be_paid_for() {
        let pts: Vec<Point2> = (0..1000_u32)
            .map(|i| p(f64::from(i % 37), f64::from(i)))
            .collect();
        let held = |grant: u64| {
            let mut t = Cdt::new(&pts).unwrap();
            assert!(t.tris.capacity() < 8);
            t.make_room(pts.len(), &Budget::new(grant));
            t.tris.capacity()
        };
        assert!(held(0) < 8);
        assert!((21..32).contains(&held(10)));
        assert!((2001..2010).contains(&held(1000)));
        assert!((2001..2010).contains(&held(u64::MAX)));
        // Enough for the whole run: the table is not moved again.
        let whole = Triangulation::new(&pts, &[], Lenient::No, &mut Budget::unlimited()).unwrap();
        assert_eq!(whole.t.tris.len(), 2001);
        assert!(whole.t.tris.capacity() < 2010);

        let equal = Err(CdtError::Duplicate {
            first: 0,
            second: 1,
        });
        let twice = [p(1.0, 2.0); 2];
        assert_eq!(triangulate(&twice, &[], &mut Budget::new(0)), equal);
        let mut cache = InsertionCache::default();
        let none = &mut Budget::new(0);
        let cached = Triangulation::new_cached(&twice, &[], Lenient::No, none, &mut cache);
        assert_eq!(cached.map(|t| t.len()), equal.map(|_| 0));
        assert!(matches!(
            triangulate(&pts, &[], &mut Budget::new(0)),
            Err(CdtError::Exhausted(_))
        ));
    }

    #[test]
    fn crossings_and_duplicates_are_refused() {
        let pts = vec![p(0.0, 0.0), p(2.0, 2.0), p(0.0, 2.0), p(2.0, 0.0)];
        assert_eq!(run(&pts, &[[0, 1], [2, 3]]), Err(CdtError::Crossing));
        let pts = vec![p(0.0, 0.0), p(1.0, 0.0), p(1.0, 0.0), p(0.0, 1.0)];
        assert_eq!(
            run(&pts, &[[0, 1], [2, 3], [3, 0]]),
            Err(CdtError::Duplicate {
                first: 1,
                second: 2
            })
        );
        let pts = vec![p(-0.0, 0.0), p(0.0, 0.0), p(1.0, 1.0)];
        assert_eq!(
            run(&pts, &[]),
            Err(CdtError::Duplicate {
                first: 0,
                second: 1
            })
        );
        // Input that is not points and segments between them is refused by name.
        let pts = vec![p(0.0, 0.0), p(f64::NAN, 0.0), p(1.0, 1.0)];
        assert_eq!(run(&pts, &[]), Err(CdtError::NotFinite { point: 1 }));
        let pts = vec![p(0.0, 0.0), p(1.0, 0.0), p(1.0, 1.0)];
        assert_eq!(
            run(&pts, &[[0, 1], [1, 3]]),
            Err(CdtError::NoSuchPoint { segment: 1 })
        );
        assert_eq!(CdtError::Crossing.kind(), ErrorKind::Refused);
        assert_eq!(CdtError::Parity.kind(), ErrorKind::Defect);
    }

    #[test]
    fn saturated_charges_do_not_discount_the_next_insertion_walk() {
        let mut rng = Rng::new(0x219);
        let (pts, segs) = rings(&[star(&mut rng, 80, p(0., 0.), 6.)]);
        let mut work = Budget::unlimited();
        let fresh = Triangulation::new(&pts, &segs, Lenient::No, &mut work).unwrap();
        for left in [0, 3, 60] {
            let mut cache = InsertionCache::default();
            let mut saturated = Budget::unlimited();
            saturated.record(u64::MAX - left);
            Triangulation::new_cached(&pts, &segs, Lenient::No, &mut saturated, &mut cache)
                .unwrap();
            assert_eq!(saturated.used(), u64::MAX);
            let mut exact = Budget::new(work.used());
            let got = Triangulation::new_cached(&pts, &segs, Lenient::No, &mut exact, &mut cache)
                .unwrap();
            assert_eq!(fresh.t.tris, got.t.tris);
            assert_eq!(work.used(), exact.used());
        }
    }

    #[test]
    fn replay_preserves_anchors_and_failing_charges_across_edits() {
        let mut rng = Rng::new(0x1713);
        let outer = star(&mut rng, 40, p(3., -2.), 6.);
        let (mut pts, segs) = rings(&[outer]);
        pts.extend(inner_rounds(&mut rng, 1, 700).remove(0));
        let mut cache = InsertionCache::default();
        let mut partial = 0;
        for i in 0..60 {
            let at = 40 + (i * 79) % 700;
            pts[at].x += 0.0007;
            if i % 7 == 3 {
                pts.swap(at, at + 1);
            }
            if i % 11 == 5 {
                pts.push(p(3.0 + f64::from(u32::try_from(i).unwrap()) / 100., -2.));
            }
            let mut work = Budget::unlimited();
            let fresh = Triangulation::new(&pts, &segs, Lenient::No, &mut work).unwrap();
            let mut exact = Budget::new(work.used());
            let got = Triangulation::new_cached(&pts, &segs, Lenient::No, &mut exact, &mut cache)
                .unwrap();
            assert_eq!(got.t.tris, fresh.t.tris);
            assert_eq!(got.t.at, fresh.t.at);
            assert_eq!(got.t.last, fresh.t.last);
            assert_eq!(work.used(), exact.used());
            assert!(cache.reused() < pts.len());
            partial += usize::from(cache.reused() > 0);
        }
        assert!(partial > 50);
        pts[100].y += 0.01;
        for limit in [0, 1, 31, 116, 555, 1300] {
            let (mut cold, mut warm) = (Budget::new(limit), Budget::new(limit));
            let a = Triangulation::new(&pts, &segs, Lenient::No, &mut cold).unwrap_err();
            let b = Triangulation::new_cached(&pts, &segs, Lenient::No, &mut warm, &mut cache)
                .unwrap_err();
            assert_eq!(a, b);
            assert_eq!(cold.used(), warm.used());
        }
    }

    #[test]
    fn replay_checks_collinear_runs_cocircular_ties_and_changed_segments() {
        let mut cache = InsertionCache::default();
        let mut pts: Vec<_> = (0..400)
            .map(|i| p(f64::from(i % 20), f64::from(i / 20)))
            .collect();
        for i in 0..20 {
            pts[24 + i].y += 0.125;
            let mut segs = vec![[0, 19], [19, 399], [399, 380], [380, 0]];
            if i % 2 == 0 {
                segs.extend([[24, 362], [362, 24]]);
            }
            let fresh =
                Triangulation::new(&pts, &segs, Lenient::No, &mut Budget::unlimited()).unwrap();
            let got = Triangulation::new_cached(
                &pts,
                &segs,
                Lenient::No,
                &mut Budget::unlimited(),
                &mut cache,
            )
            .unwrap();
            assert_eq!(fresh.t.tris, got.t.tris);
            assert_eq!(fresh.t.at, got.t.at);
            assert_eq!(fresh.triangles(), got.triangles());
        }
    }

    #[test]
    fn the_budget_bounds_the_work() {
        let mut rng = Rng::new(9);
        let (pts, segs) = rings(&[star(&mut rng, 50, p(0.0, 0.0), 1.0)]);
        let mut b = Budget::unlimited();
        triangulate(&pts, &segs, &mut b).unwrap();
        let used = b.used();
        assert!(used >= 50);
        assert!(matches!(
            triangulate(&pts, &segs, &mut Budget::new(used - 1)),
            Err(CdtError::Exhausted(_))
        ));
        triangulate(&pts, &segs, &mut Budget::new(used)).unwrap();
    }

    /// Random points strictly inside a star with a hole, in rounds.
    fn inner_rounds(rng: &mut Rng, rounds: usize, each: usize) -> Vec<Vec<Point2>> {
        (0..rounds)
            .map(|_| {
                (0..each)
                    .map(|_| {
                        let a = core::f64::consts::TAU * rng.next_f64();
                        let r = 0.8 + 0.9 * rng.next_f64();
                        p(3.0 + r * fmath::cos(a), -2.0 + r * fmath::sin(a))
                    })
                    .collect()
            })
            .collect()
    }

    /// PF2823: points inserted in rounds into a triangulation made give a fresh run's
    /// triangles of all of them (points in general position, so no cocircular tie), the
    /// segments kept, the hole left out, every rule held after each round.
    #[test]
    fn points_inserted_into_a_triangulation_give_a_fresh_runs_triangles() {
        let mut rng = Rng::new(0x2823);
        let outer = star(&mut rng, 40, p(3.0, -2.0), 6.0);
        // Clockwise, inside the inner points' least radius (0.8); they lie inside the star's (1.8).
        let hole = vec![p(2.5, -2.5), p(2.5, -1.5), p(3.5, -1.5), p(3.5, -2.5)];
        let (mut pts, segs) = rings(&[outer, hole]);
        let rim = pts.len();
        let mut live =
            Triangulation::new(&pts, &segs, Lenient::No, &mut Budget::unlimited()).unwrap();
        assert_eq!(live.len(), pts.len());
        for round in inner_rounds(&mut rng, 6, 25) {
            live.insert(&round, &mut Budget::unlimited()).unwrap();
            pts.extend_from_slice(&round);
            assert_eq!(live.len(), pts.len());
            let tris = live.triangles().unwrap();
            // Euler: two triangles an inner point, one a rim point, less two, two a hole.
            check(&pts, &segs, &tris, 2 * (pts.len() - rim) + rim - 2 + 2);
            assert_eq!(shape(&pts, &tris), shape(&pts, &run(&pts, &segs).unwrap()));
        }
    }

    /// PF4723: the pin's flat fill. A disc's 56 rim points (a fan of slivers in the plain
    /// constrained Delaunay) get inner points at slivers' circumcentres; every segment stays
    /// whole, the region and its area are the same, the triangulation is Delaunay, and no more
    /// points are added than asked.
    #[test]
    fn refining_keeps_every_segment_and_adds_inner_points() {
        let n = 56;
        let rim: Vec<Point2> = (0..n)
            .map(|i| {
                let a = core::f64::consts::TAU * f64::from(i) / f64::from(n);
                p(10.0 * fmath::cos(a), 10.0 * fmath::sin(a))
            })
            .collect();
        let (mut pts, segs) = rings(&[rim]);
        let bare = run(&pts, &segs).unwrap();
        let mut t = Triangulation::new(&pts, &segs, Lenient::No, &mut Budget::unlimited()).unwrap();
        let rule = Refine {
            angle: 15f64.to_radians(),
            least_area: 1e-12,
            most: pts.len(),
        };
        let mut budget = Budget::unlimited();
        let added = t.refine_kept(&rule, &mut budget).unwrap();
        assert!(added > 0 && added <= pts.len(), "{added}");
        pts = t.points().to_vec();
        assert_eq!(pts.len(), 56 + added);
        let tris = t.triangles().unwrap();
        // Euler: two triangles an inner point, one a rim point, less two.
        check(&pts, &segs, &tris, 2 * added + 56 - 2);
        assert!((area(&pts, &tris) - area(&pts, &bare)).abs() < 1e-9);
        // The same points and segments again: the same triangles.
        let mut again = Triangulation::new(
            t.points().get(..56).unwrap(),
            &segs,
            Lenient::No,
            &mut Budget::unlimited(),
        )
        .unwrap();
        assert_eq!(
            again
                .refine_kept(&rule, &mut Budget::new(budget.used()))
                .unwrap(),
            added
        );
        assert_eq!(again.triangles().unwrap(), tris);
        // A lenient triangulation, or none asked, adds nothing.
        let mut none =
            Triangulation::new(&pts[..56], &segs, Lenient::No, &mut Budget::unlimited()).unwrap();
        assert!(matches!(
            none.clone()
                .refine_kept(&rule, &mut Budget::new(budget.used() - 1)),
            Err(CdtError::Exhausted(_))
        ));
        // Walking from the previous insertion must give the same split
        // order as reusing the location in the fill.
        let mut replay = none.clone();
        for q in &pts[56..] {
            replay
                .insert(core::slice::from_ref(q), &mut Budget::unlimited())
                .unwrap();
        }
        assert_eq!(replay.triangles().unwrap(), tris);
        let zero = Refine { most: 0, ..rule };
        assert_eq!(
            none.refine_kept(&zero, &mut Budget::unlimited()).unwrap(),
            0
        );
    }

    /// PF2823: a point inserted on a segment splits it, both halves kept, as in a fresh run.
    #[test]
    fn a_point_inserted_on_a_segment_splits_it() {
        let (pts, segs) = rings(&[vec![p(0.0, 0.0), p(4.0, 0.0), p(4.0, 1.0), p(0.0, 1.0)]]);
        let mut live =
            Triangulation::new(&pts, &segs, Lenient::No, &mut Budget::unlimited()).unwrap();
        live.insert(&[p(2.0, 0.0), p(1.0, 0.5)], &mut Budget::unlimited())
            .unwrap();
        let tris = live.triangles().unwrap();
        let all = [pts.clone(), vec![p(2.0, 0.0), p(1.0, 0.5)]].concat();
        let halves = [[0, 4], [4, 1], [1, 2], [2, 3], [3, 0]];
        check(&all, &halves, &tris, 5);
        assert_eq!(area(&all, &tris), 4.0);
        // No side runs along the whole bottom: it is split at its middle.
        assert!(tris.iter().all(|t| !(t.contains(&0) && t.contains(&1))));
    }

    /// PF2902: a point put just off a segment's middle splits it as a fresh run with the
    /// halves would; a slit used twice stays a slit, its halves used twice.
    #[test]
    fn a_split_segment_is_its_two_halves_as_a_fresh_run_makes_them() {
        let (pts, segs) = rings(&[vec![p(0.0, 0.0), p(4.0, 0.0), p(4.0, 1.0), p(0.0, 1.0)]]);
        let mut b = Budget::unlimited();
        let mut live = Triangulation::new(&pts, &segs, Lenient::No, &mut b).unwrap();
        live.insert(&[p(1.0, 0.5), p(3.0, 0.4)], &mut b).unwrap();
        // Just inside the bottom side: an insert alone would keep the side whole.
        let mid = p(2.0, 1e-12);
        live.split([0, 1], mid, &mut b).unwrap();
        let all = [pts.clone(), vec![p(1.0, 0.5), p(3.0, 0.4), mid]].concat();
        let halves = [[0, 6], [6, 1], [1, 2], [2, 3], [3, 0]];
        let tris = live.triangles().unwrap();
        check(&all, &halves, &tris, 7);
        assert_eq!(
            shape(&all, &tris),
            shape(&all, &run(&all, &halves).unwrap())
        );
        // No segment there: the point is only inserted.
        live.split([4, 5], p(2.0, 0.45), &mut b).unwrap();
        assert_eq!(live.len(), 8);
        assert_eq!(
            live.split([0, 9], p(2.0, 0.7), &mut b),
            Err(CdtError::NoSuchPoint { segment: 0 })
        );

        // A slit into the square, listed twice, split at its middle.
        let pts = vec![
            p(0.0, 0.0),
            p(4.0, 0.0),
            p(4.0, 4.0),
            p(0.0, 4.0),
            p(2.0, 0.0),
            p(2.0, 2.0),
        ];
        let segs = vec![[0, 4], [4, 1], [1, 2], [2, 3], [3, 0], [4, 5], [5, 4]];
        let mut live = Triangulation::new(&pts, &segs, Lenient::No, &mut b).unwrap();
        let mid = p(2.0 + 1e-13, 1.0);
        live.split([4, 5], mid, &mut b).unwrap();
        let all = [pts.clone(), vec![mid]].concat();
        let halves = vec![
            [0, 4],
            [4, 1],
            [1, 2],
            [2, 3],
            [3, 0],
            [4, 6],
            [6, 5],
            [5, 6],
            [6, 4],
        ];
        let tris = live.triangles().unwrap();
        assert_eq!(
            shape(&all, &tris),
            shape(&all, &run(&all, &halves).unwrap())
        );
    }

    /// PF2823: an inserted point at a point held, or at one inserted before it, and a point
    /// outside the enclosing triangle are refused by name.
    #[test]
    fn an_inserted_duplicate_or_far_point_is_refused() {
        let (pts, segs) = rings(&[vec![p(0.0, 0.0), p(1.0, 0.0), p(1.0, 1.0), p(0.0, 1.0)]]);
        let fresh = || Triangulation::new(&pts, &segs, Lenient::No, &mut Budget::unlimited());
        let mut b = Budget::unlimited();
        assert_eq!(
            fresh().unwrap().insert(&[p(1.0, 1.0)], &mut b),
            Err(CdtError::Duplicate {
                first: 2,
                second: 4
            })
        );
        assert_eq!(
            fresh()
                .unwrap()
                .insert(&[p(0.5, 0.25), p(0.25, 0.5), p(0.5, 0.25)], &mut b),
            Err(CdtError::Duplicate {
                first: 4,
                second: 6
            })
        );
        // `-0.0` is `0.0`, as in a fresh run.
        assert!(matches!(
            fresh().unwrap().insert(&[p(-0.0, 0.0)], &mut b),
            Err(CdtError::Duplicate { first: 0, .. })
        ));
        assert_eq!(
            fresh()
                .unwrap()
                .insert(&[p(0.5, 0.5), p(100.0, 0.5)], &mut b),
            Err(CdtError::Outside { point: 5 })
        );
        assert_eq!(
            fresh().unwrap().insert(&[p(f64::NAN, 0.5)], &mut b),
            Err(CdtError::NotFinite { point: 4 })
        );
        assert_eq!(CdtError::Outside { point: 5 }.kind(), ErrorKind::Refused);
    }

    /// Each directed side identifies its triangle and opposite corner,
    /// including a side looked up from its other end at the enclosure.
    #[test]
    fn every_directed_side_finds_its_triangle_after_a_batch_of_inserts() {
        let mut rng = Rng::new(0x5ade);
        let (points, segments) = rings(&[star(&mut rng, 40, p(3.0, -2.0), 6.0)]);
        let mut budget = Budget::unlimited();
        let mut live = Triangulation::new(&points, &segments, Lenient::No, &mut budget).unwrap();
        for batch in inner_rounds(&mut rng, 3, 25) {
            live.insert(&batch, &mut budget).unwrap();
            let t = &live.t;
            for (id, tri) in (0_u32..).zip(&t.tris) {
                for k in 0..3 {
                    let [_, x, y] = turn(tri.v, k);
                    if x < t.n || y < t.n {
                        assert_eq!(t.side(x, y).unwrap(), Some((id, k)));
                    }
                }
            }
        }
    }

    /// Appending centres leaves the three enclosing vertices where
    /// they were, with the original input still a prefix of the output.
    #[test]
    fn the_enclosing_corners_keep_their_ids_through_refinement() {
        let (points, segments) = rings(&[vec![p(0., 0.), p(12., 0.), p(12., 8.), p(0., 8.)]]);
        let mut budget = Budget::unlimited();
        let mut live = Triangulation::new(&points, &segments, Lenient::No, &mut budget).unwrap();
        let corners = |t: &Cdt| {
            let mut ids: Vec<_> = t
                .tris
                .iter()
                .flat_map(|tri| tri.v)
                .filter(|&v| v >= t.n)
                .collect();
            ids.sort_unstable();
            ids.dedup();
            ids.into_iter()
                .map(|v| (v, t.pt(v).unwrap()))
                .collect::<Vec<_>>()
        };
        let outer = corners(&live.t);
        assert_eq!(outer.len(), 3);
        let mut expected = points.clone();
        for batch in [&[p(6., 4.)][..], &[p(3., 1.), p(9., 6.)], &[]] {
            live.insert(batch, &mut budget).unwrap();
            expected.extend_from_slice(batch);
            assert_eq!(live.points(), expected);
            assert_eq!(corners(&live.t), outer);
            check(
                &expected,
                &segments,
                &live.triangles().unwrap(),
                2 * expected.len() - 6,
            );
        }
    }

    /// PF2823: an insert costs one unit a point and one a flip, not the points held.
    #[test]
    fn an_insert_costs_its_own_points_and_flips() {
        let mut rng = Rng::new(0x28);
        let (pts, segs) = rings(&[star(&mut rng, 400, p(0.0, 0.0), 10.0)]);
        let mut live =
            Triangulation::new(&pts, &segs, Lenient::No, &mut Budget::unlimited()).unwrap();
        let mut b = Budget::unlimited();
        live.insert(&[p(0.1, 0.2), p(-0.3, 0.1)], &mut b).unwrap();
        assert!(b.used() >= 2 && b.used() < 60, "{}", b.used());
    }

    /// `Cdt::sees` against the straight path itself: a circumcentre outside its triangle is
    /// seen exactly when the open path from the corner whose angle holds it crosses no segment
    /// and passes no point, on random plates with holes, some a hair from the edge.
    #[test]
    fn a_centre_is_seen_exactly_when_its_path_crosses_no_segment_and_no_point() {
        let mut rng = Rng::new(0x89);
        let (mut checked, mut hidden) = (0usize, 0usize);
        for _ in 0..40 {
            let mut outer = Vec::new();
            let (w, h) = (40.0, 30.0);
            for (a, b) in [
                (p(0.0, 0.0), p(w, 0.0)),
                (p(w, 0.0), p(w, h)),
                (p(w, h), p(0.0, h)),
                (p(0.0, h), p(0.0, 0.0)),
            ] {
                let n = 1 + (rng.next_f64() * 6.0) as usize;
                for i in 0..n {
                    let s = i as f64 / n as f64;
                    outer.push(p(a.x + s * (b.x - a.x), a.y + s * (b.y - a.y)));
                }
            }
            let mut rs = vec![outer];
            // Holes in a 4 by 3 grid of 10-wide cells, each a clockwise box, some a hair
            // from its cell's top (and so from the plate's top in the top row).
            for i in 0..4 {
                for j in 0..3 {
                    if rng.next_f64() < 0.4 {
                        continue;
                    }
                    let (x0, y0) = (10.0 * f64::from(i), 10.0 * f64::from(j));
                    let gap = if rng.next_f64() < 0.5 {
                        0.01 + 0.05 * rng.next_f64()
                    } else {
                        2.0
                    };
                    let (a, b) = (
                        x0 + 1.0 + 3.0 * rng.next_f64(),
                        x0 + 6.0 + 3.0 * rng.next_f64(),
                    );
                    let (c, d) = (y0 + 1.0 + 3.0 * rng.next_f64(), y0 + 10.0 - gap);
                    rs.push(vec![p(a, c), p(a, d), p(b, d), p(b, c)]);
                }
            }
            let (pts, segs) = rings(&rs);
            let tr =
                Triangulation::new(&pts, &segs, Lenient::No, &mut Budget::unlimited()).unwrap();
            let cdt = &tr.t;
            let crosses = |a: Point2, q: Point2| {
                let held = pts.iter().any(|&v| {
                    v != a
                        && v != q
                        && orient2d(a, q, v) == Ordering::Equal
                        && (v.x - a.x) * (q.x - v.x) + (v.y - a.y) * (q.y - v.y) > 0.0
                });
                held || segs.iter().any(|&[i, j]| {
                    let (s0, s1) = (pts[i as usize], pts[j as usize]);
                    let (o0, o1) = (orient2d(a, q, s0), orient2d(a, q, s1));
                    let (o2, o3) = (orient2d(s0, s1, a), orient2d(s0, s1, q));
                    o0 != Ordering::Equal
                        && o1 != Ordering::Equal
                        && o0 != o1
                        && o2 != Ordering::Equal
                        && o3 != Ordering::Equal
                        && o2 != o3
                })
            };
            let [s0, s1, s2] = OUTER.map(|v| cdt.pt(v).unwrap());
            for t in 0..cdt.tris.len() as u32 {
                let tri = cdt.tri(t).unwrap();
                if tri.v.iter().any(|&v| v >= cdt.n) {
                    continue;
                }
                let [pa, pb, pc] = tri.v.map(|v| cdt.pt(v).unwrap());
                let Some(q) = circumcentre(pa, pb, pc) else {
                    continue;
                };
                if [(s0, s1), (s1, s2), (s2, s0)]
                    .iter()
                    .any(|&(a, b)| orient2d(a, b, q) != Ordering::Greater)
                {
                    continue;
                }
                let sides = [(pa, pb), (pb, pc), (pc, pa)].map(|(a, b)| orient2d(a, b, q));
                let truth = if sides.iter().all(|&o| o != Ordering::Less) {
                    true
                } else {
                    let corner = [(pa, 0), (pb, 1), (pc, 2)].into_iter().find(|&(_, k)| {
                        sides[k] == Ordering::Greater && sides[(k + 2) % 3] == Ordering::Greater
                    });
                    match corner {
                        Some((a, _)) => !crosses(a, q),
                        None => false,
                    }
                };
                let seen = cdt.sees(t, q).unwrap();
                assert_eq!(seen.is_some(), truth, "triangle {t} centre {q:?}");
                if let Some(u) = seen {
                    let [ua, ub, uc] = cdt.tri(u).unwrap().v.map(|v| cdt.pt(v).unwrap());
                    assert!(
                        [(ua, ub), (ub, uc), (uc, ua)]
                            .iter()
                            .all(|&(a, b)| orient2d(a, b, q) != Ordering::Less),
                        "triangle {u} does not hold {q:?}"
                    );
                }
                checked += 1;
                hidden += usize::from(!truth);
            }
        }
        assert!(checked > 1000 && hidden > 20, "{checked} {hidden}");
    }

    /// A strip between a hole and the outer boundary is two triangles on one circle whose
    /// centre lies across the hole: neither adds it (both once did, a rounding apart, as the
    /// pin's fill still does: `bug:flat-fill-hidden-centre-near-duplicate`).
    #[test]
    fn a_centre_across_a_segment_from_its_triangle_is_not_added() {
        let (top, hole_top) = (65.8, 65.746_712_756);
        let line = |a: Point2, b: Point2, n: usize| -> Vec<Point2> {
            (0..n)
                .map(|i| {
                    let s = i as f64 / n as f64;
                    p(a.x + s * (b.x - a.x), a.y + s * (b.y - a.y))
                })
                .collect()
        };
        let corners = [p(0.5, 0.5), p(32.2, 0.5), p(32.2, top), p(0.5, top)];
        let mut outer = line(corners[0], corners[1], 8);
        outer.extend(line(corners[1], corners[2], 16));
        outer.extend([
            corners[2],
            p(18.457_142_857_142_863, top),
            p(14.242_857_142_857_147, top),
        ]);
        outer.extend(line(corners[3], corners[0], 16));
        let hole = vec![
            p(13.75, hole_top),
            p(18.950_000_000_000_003, hole_top),
            p(19.85, 64.8467),
            p(19.85, 59.547),
            p(18.95, 58.647),
            p(13.75, 58.647),
            p(12.85, 59.547),
            p(12.85, 64.8467),
        ];
        let (pts, segs) = rings(&[outer, hole]);
        let mut t = Triangulation::new(&pts, &segs, Lenient::No, &mut Budget::unlimited()).unwrap();
        let side = 2e-5;
        let rule = Refine {
            angle: 15f64.to_radians(),
            least_area: side * side,
            most: pts.len(),
        };
        t.refine_kept(&rule, &mut Budget::unlimited()).unwrap();
        let held = t.points();
        for (i, a) in held.iter().enumerate() {
            for b in held.get(i + 1..).unwrap() {
                assert!(a.distance(*b) >= side, "{a:?} and {b:?}");
            }
        }
        t.triangles().unwrap();
    }

    /// The corners of every triangle held, those at the enclosing corners too, in order.
    fn corners(t: &Triangulation) -> Vec<[u32; 3]> {
        let sorted = |mut v: [u32; 3]| {
            v.sort_unstable();
            v
        };
        let mut tris: Vec<_> = t.t.tris.iter().map(|tri| sorted(tri.v)).collect();
        tris.sort_unstable();
        tris
    }

    // The sides round the middle are edges only because they are constraints, and the walk to a
    // point there went round them for ever: the insertion was `Lost`.
    #[test]
    fn a_point_the_walk_goes_round_is_inserted() {
        let mut pts = vec![
            p(4.0, 7.0),
            p(-9.0, -3.0),
            p(11.0, -9.0),
            p(1.0, 3.0),
            p(-4.0, -2.0),
            p(10.0, -8.0),
        ];
        let segs = [
            [0, 1],
            [3, 4],
            [0, 3],
            [0, 4],
            [1, 2],
            [4, 5],
            [1, 4],
            [1, 5],
            [2, 0],
            [5, 3],
            [2, 5],
            [2, 3],
        ];
        let mut budget = Budget::unlimited();
        let mut t = Triangulation::new(&pts, &segs, Lenient::No, &mut budget).unwrap();
        let middle = p(0.0, 0.0);
        t.insert(&[middle], &mut budget).unwrap();
        pts.push(middle);
        let whole = Triangulation::new(&pts, &segs, Lenient::No, &mut budget).unwrap();
        assert_eq!(corners(&t), corners(&whole));
    }

    // A walk that goes round looks at every triangle, so each such point has to be paid for.
    // The six points about a middle again, and 400 in a far corner: from any triangle but its
    // own the walk to the middle goes round, and costs a unit for each 16 triangles held.
    #[test]
    fn a_walk_that_goes_round_is_charged_by_the_triangles() {
        let mut pts = vec![
            p(4.0, 7.0),
            p(-9.0, -3.0),
            p(11.0, -9.0),
            p(1.0, 3.0),
            p(-4.0, -2.0),
            p(10.0, -8.0),
        ];
        let segs = [
            [0, 1],
            [3, 4],
            [0, 3],
            [0, 4],
            [1, 2],
            [4, 5],
            [1, 4],
            [1, 5],
            [2, 0],
            [5, 3],
            [2, 5],
            [2, 3],
        ];
        pts.extend((0..400).map(|i| p(40.0 + f64::from(i % 20), 40.0 + f64::from(i / 20))));
        let mut free = Budget::unlimited();
        let made = Triangulation::new(&pts, &segs, Lenient::No, &mut free).unwrap();
        let looks = (2 * made.t.tris.len()).div_ceil(LOOKS) as u64;
        let mut round = 0;
        for start in 0..u32::try_from(made.t.tris.len()).unwrap() {
            let from = |budget: &mut Budget| {
                let mut t = made.clone();
                t.t.last = start;
                t.insert(&[p(0.0, 0.0)], budget)
            };
            let mut work = Budget::unlimited();
            from(&mut work).unwrap();
            if work.used() >= looks {
                round += 1;
                assert!(matches!(
                    from(&mut Budget::new(looks)),
                    Err(CdtError::Exhausted(_))
                ));
            }
        }
        assert_eq!(round, made.t.tris.len() - 1);
    }

    // The walk to the middle of the segment from 7 to 1 went round too: the split was `Lost`.
    #[test]
    fn a_segment_the_walk_goes_round_is_split() {
        let mut pts = vec![
            p(4.0, 6.0),
            p(-3.0, -1.0),
            p(-12.0, 9.0),
            p(-3.0, -6.0),
            p(10.0, 10.0),
            p(0.0, -12.0),
            p(-1.0, -1.0),
            p(-11.0, 8.0),
        ];
        let mut segs = vec![
            [0, 3],
            [0, 1],
            [1, 3],
            [2, 7],
            [0, 6],
            [5, 7],
            [7, 0],
            [3, 4],
            [2, 5],
            [5, 3],
            [7, 1],
        ];
        let mut budget = Budget::unlimited();
        let mut t = Triangulation::new(&pts, &segs, Lenient::No, &mut budget).unwrap();
        let middle = p(-7.0, 3.5);
        t.split([7, 1], middle, &mut budget).unwrap();
        pts.push(middle);
        segs.pop();
        segs.extend([[7, 8], [8, 1]]);
        let whole = Triangulation::new(&pts, &segs, Lenient::No, &mut budget).unwrap();
        assert_eq!(corners(&t), corners(&whole));
    }

    // Three thin slots turned about a middle, with only the borders as segments: the shape of a
    // plate with cuts in it. Points put in one at a time come to the middle from all sides.
    #[test]
    fn points_are_inserted_between_slots_about_a_middle() {
        let border = vec![
            p(-100.0, -100.0),
            p(100.0, -100.0),
            p(100.0, 100.0),
            p(-100.0, 100.0),
        ];
        let mut plates = 0;
        for turn in 0..90 {
            let tilt = f64::from(turn) * 2f64.to_radians();
            let mut loops = vec![border.clone()];
            for k in 0..3 {
                let at = f64::from(k) * 120f64.to_radians();
                let (ox, oy) = (10.0 * fmath::cos(at), 10.0 * fmath::sin(at));
                let (dx, dy) = (fmath::cos(at + tilt), fmath::sin(at + tilt));
                let corner = |s: f64, w: f64| p(ox + dx * s - dy * w, oy + dy * s + dx * w);
                loops.push(vec![
                    corner(0.0, -0.5),
                    corner(60.0, -0.5),
                    corner(60.0, 0.5),
                    corner(0.0, 0.5),
                ]);
            }
            let (pts, segs) = rings(&loops);
            let mut budget = Budget::unlimited();
            // Where slots meet there is no plate.
            let mut t = match Triangulation::new(&pts, &segs, Lenient::No, &mut budget) {
                Err(CdtError::Crossing) => continue,
                made => made.unwrap(),
            };
            plates += 1;
            for k in 0..40 {
                let (at, r) = (
                    f64::from(k) * 137.5f64.to_radians(),
                    f64::from(k) * 2.0 + 0.7,
                );
                let q = p(r * fmath::cos(at), r * fmath::sin(at));
                assert_eq!(t.insert(&[q], &mut budget), Ok(()), "{turn} {k}");
            }
            t.triangles().unwrap();
        }
        assert_eq!(plates, 74);
    }
}
