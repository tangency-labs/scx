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
//!   a visibility walk from the last triangle made, then Lawson's flips.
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

use core::cmp::Ordering;
use core::fmt;
use std::collections::VecDeque;

use scx_num::budget::{Budget, Exhausted};
use scx_num::error::ErrorKind;
use scx_num::predicates::{incircle, orient2d};
use scx_num::vector2d::Point2;

const NONE: u32 = u32::MAX;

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
    /// More points than a triangulation indexes (`u32::MAX - 4` at most).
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
            | Self::Outside { .. } => ErrorKind::Refused,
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
                write!(f, "{points} points: more than a triangulation indexes")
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

#[derive(Debug, Clone, Copy)]
struct Tri {
    /// Corners, counter-clockwise.
    v: [u32; 3],
    /// The neighbour across the side opposite each corner.
    n: [u32; 3],
    /// How many times the side opposite each corner is a constraint.
    c: [u8; 3],
}

/// `a` turned so that its entry `k` (taken mod 3) comes first.
fn turn<T: Copy>(a: [T; 3], k: usize) -> [T; 3] {
    let [x, y, z] = a;
    match k % 3 {
        0 => [x, y, z],
        1 => [y, z, x],
        _ => [z, x, y],
    }
}

/// Entry `k` (mod 3) of `a`.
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
///   points at one place; [`CdtError::Crossing`] for two segments that cross.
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
        if points.len() >= (NONE - 3) as usize {
            return Err(CdtError::TooLarge {
                points: points.len(),
            });
        }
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
        let pts = t.p.get(..t.n as usize).ok_or(CdtError::Lost)?;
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
        for &i in &order {
            budget.charge(1)?;
            t.insert(i, budget)?;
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
    /// One unit of `budget` per point and per flip.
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
        if total >= (NONE - 3) as usize {
            return Err(CdtError::TooLarge { points: total });
        }
        let k = u32::try_from(points.len()).map_err(|_| CdtError::TooLarge { points: total })?;
        let [s0, s1, s2] = [n, n + 1, n + 2].map(|v| self.t.pt(v));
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
        let order = hilbert_order(
            self.t
                .p
                .get(n as usize..(n + k) as usize)
                .ok_or(CdtError::Lost)?,
        );
        for i in order {
            budget.charge(1)?;
            self.t.insert(n + i, budget)?;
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
    /// One unit of `budget` per point and per flip.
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
}

/// The indices of `p` along a Hilbert curve over their box, ties in `(x, y)` order (equal
/// points side by side).
fn hilbert_order(p: &[Point2]) -> Vec<u32> {
    let mut keyed: Vec<(u32, Point2, u32)> = hilbert_keys(p)
        .into_iter()
        .zip(p.iter().copied())
        .zip(0..)
        .map(|((k, p), i)| (k, p, i))
        .collect();
    keyed.sort_by(|(ka, a, _), (kb, b, _)| {
        ka.cmp(kb)
            .then(a.x.total_cmp(&b.x))
            .then(a.y.total_cmp(&b.y))
    });
    keyed.into_iter().map(|(_, _, i)| i).collect()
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
    p.iter()
        .map(|q| {
            let (mut x, mut y) = (cell(q.x, lo.x, hi.x), cell(q.y, lo.y, hi.y));
            let mut d = 0_u32;
            let mut s = SIDE / 2;
            while s > 0 {
                let (rx, ry) = (u32::from(x & s > 0), u32::from(y & s > 0));
                d += s * s * ((3 * rx) ^ ry);
                // Rotate the quadrant.
                if ry == 0 {
                    if rx == 1 {
                        x = SIDE - 1 - x;
                        y = SIDE - 1 - y;
                    }
                    core::mem::swap(&mut x, &mut y);
                }
                s /= 2;
            }
            d
        })
        .collect()
}

#[derive(Clone)]
struct Cdt {
    p: Vec<Point2>,
    /// The number of input points; the enclosing triangle's corners follow them.
    n: u32,
    tris: Vec<Tri>,
    /// A triangle at each point, once inserted.
    at: Vec<u32>,
    /// The last triangle made, where a walk starts.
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
        // `x, y >= -m`, `x + y <= 2m` about it with room to spare.
        let m = if span > 0.0 { 4.0 * span } else { 1.0 };
        // `-0.0` as `0.0`, so equal points sort together.
        let mut p: Vec<Point2> = points
            .iter()
            .map(|q| Point2::new(q.x + 0.0, q.y + 0.0))
            .collect();
        p.push(Point2::new(cx - m, cy - m));
        p.push(Point2::new(cx + 3.0 * m, cy - m));
        p.push(Point2::new(cx - m, cy + 3.0 * m));
        let mut at = vec![NONE; points.len()];
        at.extend([0, 0, 0]);
        Ok(Self {
            p,
            n,
            tris: vec![Tri {
                v: [n, n + 1, n + 2],
                n: [NONE; 3],
                c: [0; 3],
            }],
            at,
            last: 0,
        })
    }

    /// Takes `points` in after the input points, before the enclosing triangle's corners,
    /// which move up by as many: the new points are input points not yet inserted.
    fn grow(&mut self, points: &[Point2]) -> Result<(), CdtError> {
        let k = u32::try_from(points.len()).map_err(|_| CdtError::Lost)?;
        let n = self.n;
        if k == 0 {
            return Ok(());
        }
        for tri in &mut self.tris {
            for v in &mut tri.v {
                if *v >= n {
                    *v += k;
                }
            }
        }
        let at = n as usize;
        // `-0.0` as `0.0`, as in `new`.
        self.p.splice(
            at..at,
            points.iter().map(|q| Point2::new(q.x + 0.0, q.y + 0.0)),
        );
        self.at
            .splice(at..at, core::iter::repeat_n(NONE, points.len()));
        self.n = n + k;
        Ok(())
    }

    fn pt(&self, v: u32) -> Result<Point2, CdtError> {
        self.p.get(v as usize).copied().ok_or(CdtError::Lost)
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
    fn repoint(&mut self, of: u32, old: u32, new: u32) -> Result<(), CdtError> {
        if of == NONE {
            return Ok(());
        }
        if let Some(x) = self.tri_mut(of)?.n.iter_mut().find(|x| **x == old) {
            *x = new;
        }
        Ok(())
    }

    fn set(&mut self, t: u32, tri: Tri) -> Result<(), CdtError> {
        *self.tri_mut(t)? = tri;
        for v in tri.v {
            *self.at.get_mut(v as usize).ok_or(CdtError::Lost)? = t;
        }
        self.last = t;
        Ok(())
    }

    fn push(&mut self, tri: Tri) -> Result<u32, CdtError> {
        let t = self.next_id(0)?;
        self.tris.push(tri);
        self.set(t, tri)?;
        Ok(t)
    }

    /// The index the triangle made `ahead` after the next will have.
    fn next_id(&self, ahead: usize) -> Result<u32, CdtError> {
        u32::try_from(self.tris.len() + ahead)
            .ok()
            .filter(|&t| t != NONE)
            .ok_or(CdtError::Lost)
    }

    /// The triangle holding `q`: a visibility walk, which ends on a Delaunay triangulation.
    fn locate(&self, q: u32) -> Result<Found, CdtError> {
        let mut t = self.last;
        for _ in 0..=4 * self.tris.len() + 8 {
            let tri = self.tri(t)?;
            let mut on = None;
            let mut next = None;
            for k in 0..3 {
                let [_, a, b] = turn(tri.v, k);
                match self.orient(a, b, q)? {
                    Ordering::Less => {
                        next = Some(nth(tri.n, k));
                        break;
                    }
                    Ordering::Equal => on = Some(k),
                    Ordering::Greater => {}
                }
            }
            match next {
                Some(NONE) => return Err(CdtError::Lost),
                Some(u) => t = u,
                None => {
                    return Ok(match on {
                        Some(k) => Found::OnSide(t, k),
                        None => Found::Inside(t),
                    });
                }
            }
        }
        Err(CdtError::Lost)
    }

    fn insert(&mut self, q: u32, budget: &mut Budget) -> Result<(), CdtError> {
        let mut todo = Vec::new();
        match self.locate(q)? {
            Found::Inside(t) => {
                let Tri {
                    v: [a, b, c],
                    n: [na, nb, nc],
                    c: [ca, cb, cc],
                } = self.tri(t)?;
                let (t1, t2) = (self.next_id(0)?, self.next_id(1)?);
                self.set(
                    t,
                    Tri {
                        v: [q, b, c],
                        n: [na, t1, t2],
                        c: [ca, 0, 0],
                    },
                )?;
                self.push(Tri {
                    v: [q, c, a],
                    n: [nb, t2, t],
                    c: [cb, 0, 0],
                })?;
                self.push(Tri {
                    v: [q, a, b],
                    n: [nc, t, t1],
                    c: [cc, 0, 0],
                })?;
                self.repoint(nb, t, t1)?;
                self.repoint(nc, t, t2)?;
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
                // u is (d, c, b).
                let Tri {
                    v: [d, ..],
                    n: [_, mc, mb],
                    c: [_, uc, ub],
                } = self.facing(t, u)?.0;
                let (t1, u1) = (self.next_id(0)?, self.next_id(1)?);
                self.set(
                    t,
                    Tri {
                        v: [a, b, q],
                        n: [u1, t1, nc],
                        c: [m, 0, cc],
                    },
                )?;
                self.push(Tri {
                    v: [a, q, c],
                    n: [u, nb, t],
                    c: [m, cb, 0],
                })?;
                self.set(
                    u,
                    Tri {
                        v: [d, c, q],
                        n: [t1, u1, mb],
                        c: [m, 0, ub],
                    },
                )?;
                self.push(Tri {
                    v: [d, q, b],
                    n: [t, mc, u],
                    c: [m, uc, 0],
                })?;
                self.repoint(nb, t, t1)?;
                self.repoint(mc, u, u1)?;
                todo.extend([(t, 2), (t1, 1), (u, 2), (u1, 1)]);
            }
        }
        self.legalize(todo, false, budget)
    }

    /// Flips the side opposite corner `k` of `t`: `t = (a, b, c)` and its neighbour
    /// `(d, c, b)` become `(a, b, d)` (kept as `t`) and `(a, d, c)` (kept as the neighbour).
    fn flip(&mut self, t: u32, k: usize, budget: &mut Budget) -> Result<u32, CdtError> {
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
        self.set(
            t,
            Tri {
                v: [a, b, d],
                n: [mc, u, nc],
                c: [uc, 0, cc],
            },
        )?;
        self.set(
            u,
            Tri {
                v: [a, d, c],
                n: [mb, nb, t],
                c: [ub, cb, 0],
            },
        )?;
        self.repoint(mc, u, t)?;
        self.repoint(nb, t, u)?;
        Ok(u)
    }

    /// Lawson's flips from `todo` until every side reached is locally Delaunay or a
    /// constraint. After a flip the two far sides are checked again, and with `all` the two
    /// near ones too: an insertion's todo has the new point at its corner, so its near sides
    /// are new and Delaunay already.
    fn legalize(
        &mut self,
        mut todo: Vec<(u32, usize)>,
        all: bool,
        budget: &mut Budget,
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
            let [d, ..] = self.facing(t, u)?.0.v;
            if incircle(self.pt(a)?, self.pt(b)?, self.pt(c)?, self.pt(d)?) == Ordering::Greater {
                let u = self.flip(t, k, budget)?;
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
    fn fan(&self, v: u32) -> Result<Vec<Round>, CdtError> {
        let start = *self.at.get(v as usize).ok_or(CdtError::Lost)?;
        let mut out = Vec::new();
        let mut t = start;
        for _ in 0..=self.tris.len() {
            let tri = self.tri(t)?;
            let i = tri.v.iter().position(|&x| x == v).ok_or(CdtError::Lost)?;
            out.push(Round {
                t,
                i,
                v: turn(tri.v, i),
            });
            // Across the side (v, tri.v[i + 2]): the next triangle counter-clockwise.
            t = nth(tri.n, i + 1);
            if t == start {
                return Ok(out);
            }
            if t == NONE {
                return Err(CdtError::Lost);
            }
        }
        Err(CdtError::Lost)
    }

    /// The triangle with the side from `x` to `y` counter-clockwise, and the corner opposite.
    /// A crossed side may end at the enclosing triangle's corner, whose fan is open, so
    /// that end is looked up from the other.
    fn side(&self, x: u32, y: u32) -> Result<Option<(u32, usize)>, CdtError> {
        Ok(if x < self.n {
            self.fan(x)?
                .into_iter()
                .find(|r| r.v[1] == y)
                .map(|r| (r.t, (r.i + 2) % 3))
        } else {
            self.fan(y)?
                .into_iter()
                .find(|r| r.v[2] == x)
                .map(|r| (r.t, (r.i + 1) % 3))
        })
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
                    self.legalize(again, true, budget)?;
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
            self.flip(t, k, budget)?;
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

    /// The triangles on the odd side of the constraints, input corners only.
    fn inside(&self, lenient: Lenient) -> Result<Vec<[u32; 3]>, CdtError> {
        const UNSEEN: u8 = 2;
        let mut side = vec![UNSEEN; self.tris.len()];
        let start = *self.at.get(self.n as usize).ok_or(CdtError::Lost)?;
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
    use scx_num::fmath;
    use scx_num::hash::Rng;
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
}
