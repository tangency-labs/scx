// Written for solidcorex. Apache-2.0.
//! Where two mid-planes meet, and moving a mid-sheet's boundary edge onto that line
//! (research 74 §34, BW11), the angle between them, and the joint lines a set of sheets make
//! (T, X and L joints between flat walls, #24556): the geometry of a joint between two
//! mid-surfaces. A mid-sheet is the part of a wall's halfway plane that its two faces share;
//! where it meets another wall's sheet, its boundary edge there stands where the wall's faces
//! end, not on the line the two halfway planes meet in. Moving the edge onto that line, and
//! meeting the edges beside it again, extends the sheet at an inside corner (an L bracket) and
//! trims it where it runs past the other wall (a T junction). The same move ends a sheet on the
//! plane of a face that closes its wall at a slant (a bevelled top, a cut end): an edge's target
//! is a line, whatever the angle the walls meet at (#32890). Which edges lie along a wall's edge
//! seen on the halfway plane is [`polygon_sides_along`]; which already lie on a line is
//! [`polygon_sides_on_line`]; what a move did, or why it was not made, is [`Moved`]. An edge that drifts from the line past
//! coincidence is moved only for a caller that says by how much ([`move_edge_onto_line_within`]).
//!
//! A sheet is a polygon of straight edges in one plane, as a list of 3-D corners in order.
//!
//! | pin (`surface::mid_joint`) | here |
//! |---|---|
//! | planes parallel within the kernel's half degree | parallel when the planes stay within coincidence over the [`Near`]'s reach |
//! | edge and neighbours "parallel" within the same angle | each over its own edge's length, with the caller's coincidence; the edge moved also within a drift the caller allows, its corners then going no farther than the travel the caller allows ([`MoveLimits`]), where the pin has no such limit |
//! | `sides_along`: a side parallel to the line within the half degree, both its ends within the slack | both ends within the slack, and the side's drift from the line over its own length too; named [`polygon_sides_along`] ([`sides_along`](crate::sides_along) reads a wall's curve) |
//! | `EdgeMove::NotParallel` for the edge or one beside it | [`Moved::EdgeNotParallel`], [`Moved::NeighbourParallel`] |
//! | `planes_angle`'s `parallel`: the angle effectively zero, not a kink inside the half degree that places no line | parallel over the reach, exactly when [`planes_meeting`] says so: a slight kink meets in a line here |
//! | the line's point nearest the origin, from offsets `a.point . ua` | from the first plane's own point: the same line, with no loss at a far origin |
//! | `Option` for every way of not meeting, `MAX_CORNERS` 100,000 | [`Meeting`] and [`Moved`] name each; no cap |
//! | skew lines `Err(InvalidInput)` past the zone | [`OffPlane`](BodyqRefusal::OffPlane) past coincidence |
//! | `planes_angle`: square within the kernel's half degree, the angle by `angle_between` | square when the normals' cosine, over the reach, is within coincidence; the angle as `atan2` of the normals' sine and cosine |
//! | `joint_lines`: lines and walls one within the half degree, places one within the zone tolerance | within coincidence over the reach, and within coincidence |
//! | `joint_lines`: distances along the line (cuts, their differences, the ends) in doubles from the first meeting's point, along its unit direction, a crossing at a rounded fraction of its edge | the same point and the line's vector as given; each place held exactly ([`Expansion`]), a crossing as a fraction, compared by cross multiplication, the ends divided once: far from the point a short joint is not lost, and moving the point along the line moves no end |
//! | `joint_lines`: `MAX_SHEETS` 10,000, `MAX_CORNERS` 100,000, `joint_lines_counts` checked before a copy; a meeting naming more sheets than are given refused | no cap and no copy; a meeting naming a sheet past those given refused ([`NoSheet`](BodyqRefusal::NoSheet)); one naming a sheet twice is read as naming it once |
//! | `joint_lines`: the kernel's cancel token polled | the caller's [`Stop`], polled at the same places |
//! | `Meeting` (the joint lines' input) | [`SheetsMeeting`]: [`Meeting`] is [`planes_meeting`]'s answer here |

use std::cmp::Ordering;

use scx_num::budget::Stop;
use scx_num::expansion::Expansion;
use scx_num::fmath;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};

use crate::error::{BodyqError, BodyqRefusal};
use crate::face_pair::OutwardPlane;
use crate::reach::{Near, finite, finite_point, unit3};

/// A line: a point on it and its unit direction.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Line3 {
    /// A point on the line.
    pub point: Point3,
    /// The line's unit direction.
    pub direction: Vec3,
}

/// Where two planes meet.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum Meeting {
    /// The line they meet in.
    Line(Line3),
    /// They are parallel over the reach, whether they face the same way or opposite ways.
    Parallel,
    /// They are so near parallel that no point of their line can be placed within coincidence
    /// of both at this precision (or the point overflows).
    Unplaceable,
}

/// The line two planes meet in.
///
/// # Errors
///
/// Refused for a point or normal that is not finite, or a normal of no length.
pub fn planes_meeting(
    a: &OutwardPlane,
    b: &OutwardPlane,
    near: &Near,
) -> Result<Meeting, BodyqError> {
    finite_point(a.point)?;
    finite_point(b.point)?;
    let (ua, ub) = (unit3(a.outward)?, unit3(b.outward)?);
    let along = ua.cross(ub);
    let sine_squared = along.length_squared();
    if near.one_line(ua, ub) || sine_squared == 0.0 {
        return Ok(Meeting::Parallel);
    }
    // Measured from `a`'s own point: `(p - a.point) . ua = 0` and `(p - a.point) . ub = db`
    // make `p = a.point + (n x ua) db / |n|^2` with `n = ua x ub`. Built from `n` alone, not
    // from `1 - (ua . ub)^2`, which loses its digits as the planes near parallel.
    let db = b.point.distance_along(a.point, ub);
    let point = a.point + along.cross(ua) * (db / sine_squared);
    // A point that overflows (a NaN residual fails the test), or that rounding has moved off
    // either plane by more than coincidence, places no line.
    if !(point.is_finite()
        && near.within(point.distance_along(a.point, ua))
        && near.within(point.distance_along(b.point, ub)))
    {
        return Ok(Meeting::Unplaceable);
    }
    Ok(Meeting::Line(Line3 {
        point,
        direction: unit3(along)?,
    }))
}

/// What moving an edge of a polygon onto a line gave.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum Moved {
    /// The polygon with the edge's two corners slid along their neighbouring edges to the
    /// line: the sheet grows where the line lies outside the polygon and shrinks where it
    /// lies inside.
    Polygon(Vec<Point3>),
    /// The edge is not parallel to the line over its own length.
    EdgeNotParallel,
    /// A neighbouring edge (its index: from that corner to the next) is parallel to the line,
    /// so it meets it nowhere.
    NeighbourParallel {
        /// The neighbouring edge.
        edge: usize,
    },
    /// Moving the edge would turn an edge round, folding the polygon over itself: one beside it
    /// (its corner slid past that edge's far corner), or the edge itself (the edges beside it
    /// cross before the line). Not moved. An edge that shrinks to nothing is no fold.
    Folds {
        /// The edge that would turn round.
        edge: usize,
    },
    /// The edge, or one beside it, has no length (an earlier move closed it up), so where the
    /// corner between them would slide is not known. Not moved.
    Collapsed {
        /// The edge with no length.
        edge: usize,
    },
    /// Moved, the edge or one beside it would cross an edge that is not beside it (the line runs
    /// through a notch in the outline). Not moved.
    Crosses {
        /// The edge that would be crossed.
        edge: usize,
    },
    /// The move would leave a simple outline, but takes a corner farther (by more than
    /// coincidence) than the caller's [`MoveLimits::travel`]. Not moved. Never the answer without such a limit.
    TooFar,
}

/// What a caller allows a move onto a line, past an edge along the line within coincidence.
/// Both are distances for this one move: a caller that reads "parallel" as an angle gives the
/// edge's length times the angle's sine as its `drift`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct MoveLimits {
    /// How far the edge may drift from the line's direction over its own length (transversely)
    /// and still be moved. One within the coincidence is always along the line.
    pub drift: Length,
    /// How far either corner may slide along the edge beside it, however small the drift: a
    /// neighbour at a shallow angle to the line carries a corner far for a short way across. It
    /// counts against every move, one whose edge is exactly parallel to the line too, so it
    /// must cover the extension or trim the caller means to make.
    pub travel: Length,
}

/// A move onto a line under a caller's limits ([`move_edge_onto_line_within`]).
#[derive(Debug, Clone, PartialEq)]
pub struct MoveWithin {
    /// The polygon moved, or why it was not.
    pub moved: Moved,
    /// How far the edge's first and second corner each slide to the line (moved, or not made
    /// for where they would come to lie); none when a corner's place on the line was not found.
    pub travel: Option<[Length; 2]>,
    /// The corner (its index) that keeps the move from being made: the edge's corner that slides
    /// along the edge named, or, where that is the moved edge itself or the travel is too far,
    /// the one that slides farther (the first when they slide alike). None for a move made and
    /// for an edge that does not run along the line, or that has no length, where no one corner
    /// is at fault.
    pub limiting: Option<usize>,
}

/// What [`polygon_sides_along`] looks for a polygon's sides along.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum SideLine {
    /// A segment between two points: a side lies along it when it lies on its line and within
    /// its ends.
    Segment([Point3; 2]),
    /// A whole line: a side lies along it when it lies on it, anywhere.
    Line(Line3),
}

/// The index after `i` among `n`, going round.
const fn next(i: usize, n: usize) -> usize {
    if i + 1 >= n { 0 } else { i + 1 }
}

/// The index before `i` among `n`, going round.
const fn before(i: usize, n: usize) -> usize {
    if i == 0 { n.saturating_sub(1) } else { i - 1 }
}

/// The sides of `polygon` (each by its first corner's index, in order) that lie along `along`:
/// both ends within `slack` of the line, the side's drift from the line's direction over its own
/// length within `slack`, and for a [`SideLine::Segment`] both ends within the segment's, `slack`
/// past them allowed. A side or a segment no longer than `slack` has no direction to compare and
/// lies along nothing (a wall's edge square to the halfway plane is seen there as a point).
///
/// # Errors
///
/// Refused for fewer than three corners ([`Corners`](BodyqRefusal::Corners)), a corner, point,
/// direction or slack that is not finite, a segment whose ends are too far apart to measure
/// ([`NotFinite`](BodyqRefusal::NotFinite)), a negative slack
/// ([`NotPositive`](BodyqRefusal::NotPositive)), or a line of no direction
/// ([`NoDirection`](BodyqRefusal::NoDirection)).
pub fn polygon_sides_along(
    polygon: &[Point3],
    along: &SideLine,
    slack: Length,
) -> Result<Vec<usize>, BodyqError> {
    if polygon.len() < 3 {
        return Err(BodyqError::Refused(BodyqRefusal::Corners));
    }
    for c in polygon {
        finite_point(*c)?;
    }
    let slack = finite(slack.mm())?;
    if slack < 0.0 {
        return Err(BodyqError::Refused(BodyqRefusal::NotPositive));
    }
    // The line, and the stretch of it a side must lie within (none for a whole line).
    let (origin, unit, extent) = match along {
        SideLine::Segment([s0, s1]) => {
            finite_point(*s0)?;
            finite_point(*s1)?;
            let d = *s1 - *s0;
            let length = finite(d.length())?;
            // One no longer than the slack is an edge seen (nearly) end on: a side near it could
            // as well be a side across the wall from it.
            if length <= slack {
                return Ok(Vec::new());
            }
            (*s0, unit3(d)?, Some(length))
        }
        SideLine::Line(line) => (finite_point(line.point)?, unit3(line.direction)?, None),
    };
    // Read from the line's own point: a foot placed back among the coordinates is rounded there,
    // and far from the origin that hides a gap wider than the slack.
    let on = |p: Point3| {
        let r = p - origin;
        let t = r.dot(unit);
        (r - unit * t).length() <= slack
            && extent.is_none_or(|length| t >= -slack && t <= length + slack)
    };
    let ends = polygon.iter().zip(polygon.iter().cycle().skip(1));
    Ok(ends
        .enumerate()
        .filter(|(_, (a, b))| {
            let side = **b - **a;
            side.length() > slack && side.cross(unit).length() <= slack && on(**a) && on(**b)
        })
        .map(|(k, _)| k)
        .collect())
}

/// The sides of `polygon` (each by its first corner's index, in order) that already lie on
/// `line`: [`polygon_sides_along`] the whole line within `coincidence`. Such a side needs no
/// move, and keeps its corners as they are (a move would only round them again).
///
/// # Errors
///
/// As [`polygon_sides_along`].
pub fn polygon_sides_on_line(
    polygon: &[Point3],
    line: &Line3,
    coincidence: Length,
) -> Result<Vec<usize>, BodyqError> {
    polygon_sides_along(polygon, &SideLine::Line(*line), coincidence)
}

/// The first of the edges `changed` that crosses an edge of `polygon` (planar, `normal` its plane's
/// unit normal) other than those beside it, and the edge it crosses. Only a proper crossing counts:
/// each edge's ends lie more than `coin` either side of the other's line, so an edge touching
/// another, or one of no length, crosses nothing. Refused where two corners are farther apart than a
/// number can hold.
// perf: every edge against the three a move changed, once per move (the pin's own scan). Each
// corner is read once per changed edge, and an edge is measured only where its ends part.
fn crossed(
    polygon: &[Point3],
    changed: [usize; 3],
    normal: Vec3,
    coin: f64,
) -> Result<Option<(usize, usize)>, BodyqError> {
    let n = polygon.len();
    let corner = |i: usize| {
        let p = polygon.get(i).copied();
        p.ok_or(BodyqError::Refused(BodyqRefusal::Corners))
    };
    let part = |x: Ordering, y: Ordering| x != Ordering::Equal && y == x.reverse();
    for c in changed {
        let (a, b) = (corner(c)?, corner(next(c, n))?);
        let Some(mine) = PlaneLine::through(a, b, normal, coin)? else {
            continue;
        };
        let mut from = corner(0)?;
        let mut from_side = mine.side(from)?;
        for j in 0..n {
            let to = corner(next(j, n))?;
            let to_side = mine.side(to)?;
            if part(from_side, to_side)
                && j != c
                && j != before(c, n)
                && j != next(c, n)
                && let Some(other) = PlaneLine::through(from, to, normal, coin)?
                && part(other.side(a)?, other.side(b)?)
            {
                return Ok(Some((c, j)));
            }
            (from, from_side) = (to, to_side);
        }
    }
    Ok(None)
}

/// A line in a polygon's plane, to ask which side of it a corner lies on: more than a coincidence
/// to its left or right about the plane's normal, or on it.
///
/// A corner is measured from the line's own point, never from a common origin: there the corners of
/// a small notch in a sheet 1e17 long round to one place. The distance is an `f64` with a bound on
/// its rounding, and is asked again exactly where the bound does not settle it, so a side is right
/// for the corners as stored, however large the sheet.
struct PlaneLine {
    at: Point3,
    run: Run,
    normal: Vec3,
    coin: f64,
    /// The normal times the run, the run taken to between 1/8 and 1/4: a corner's distance times
    /// `size` is its offset's product with it.
    across: Vec3,
    /// The sizes of the terms of `across`, for the rounding.
    terms: Vec3,
    /// The coincidence, times `size`.
    limit: f64,
}

/// How a line runs.
#[derive(Clone, Copy)]
enum Run {
    To(Point3),
    Along(Vec3),
}

impl PlaneLine {
    /// The line through `a` and `b`: none where they are within `coin`.
    fn through(a: Point3, b: Point3, normal: Vec3, coin: f64) -> Result<Option<Self>, BodyqError> {
        let run = b - a;
        if long(run)? <= coin {
            return Ok(None);
        }
        Ok(Some(Self::new(a, Run::To(b), run, normal, coin)))
    }

    /// The line through `at` along `way`, a vector of any length above 0.
    fn along(at: Point3, way: Vec3, normal: Vec3, coin: f64) -> Self {
        Self::new(at, Run::Along(way), way, normal, coin)
    }

    fn new(at: Point3, run: Run, way: Vec3, normal: Vec3, coin: f64) -> Self {
        let largest = way.max_dimension();
        // A power of two: exact, and no product with a difference that is a number overflows.
        let binade = f64::from_bits(largest.to_bits() & f64::INFINITY.to_bits());
        let binade = binade.max(f64::MIN_POSITIVE);
        let way = way * (0.125 / binade);
        let n = normal;
        let terms = Vec3::new(
            (n.y * way.z).abs() + (n.z * way.y).abs(),
            (n.z * way.x).abs() + (n.x * way.z).abs(),
            (n.x * way.y).abs() + (n.y * way.x).abs(),
        );
        // What two products too small to hold lose, once multiplied by the rounding below.
        let least = Vec3::new(1.0, 1.0, 1.0) * f64::MIN_POSITIVE;
        Self {
            at,
            run,
            normal,
            coin,
            across: normal.cross(way),
            terms: terms + least,
            limit: coin * way.length() * normal.length(),
        }
    }

    /// The side `p` lies on: `Greater` to the left, `Equal` within the coincidence.
    fn side(&self, p: Point3) -> Result<Ordering, BodyqError> {
        // Seven roundings of half an epsilon at most lead to a term of `off`, three to the limit;
        // eight whole ones cover the rounding of the bound itself too.
        const ROUNDING: f64 = 8.0 * f64::EPSILON;
        let r = p - self.at;
        if !r.is_finite() {
            return Err(BodyqError::Refused(BodyqRefusal::NotFinite));
        }
        let off = r.dot(self.across);
        // The last part is for three products too small to hold.
        let slack = r.map(f64::abs).dot(self.terms) * ROUNDING + f64::MIN_POSITIVE;
        if off.abs() - slack > self.limit * (1.0 + ROUNDING) {
            return Ok(off.total_cmp(&0.0));
        }
        if off.abs() + slack < self.limit * (1.0 - ROUNDING) {
            return Ok(Ordering::Equal);
        }
        Ok(self.exact_side(p))
    }

    /// [`Self::side`] in exact arithmetic: `(n . (d x r))^2` against `coin^2 |d|^2 |n|^2`.
    // perf: reached only within rounding of the coincidence.
    #[cold]
    fn exact_side(&self, p: Point3) -> Ordering {
        let from = |q: Point3| {
            let (q, o) = (q.to_array(), self.at.to_array());
            [0, 1, 2].map(|i: usize| match (q.get(i), o.get(i)) {
                (Some(q), Some(o)) => Expansion::difference(*q, *o),
                _ => Expansion::default(),
            })
        };
        let d = match self.run {
            Run::To(b) => from(b),
            Run::Along(way) => way.to_array().map(Expansion::of),
        };
        let r = from(p);
        let n = self.normal.to_array().map(Expansion::of);
        let ([dx, dy, dz], [rx, ry, rz], [nx, ny, nz]) = (&d, &r, &n);
        let turn =
            |a: &Expansion, b: &Expansion, c: &Expansion, e: &Expansion| a.mul(b).sub(&c.mul(e));
        let off = turn(dy, rz, dz, ry)
            .mul(nx)
            .add(&turn(dz, rx, dx, rz).mul(ny))
            .add(&turn(dx, ry, dy, rx).mul(nz));
        let square = |v: &[Expansion; 3]| {
            v.iter()
                .fold(Expansion::default(), |sum, x| sum.add(&x.mul(x)))
        };
        let coin = Expansion::of(self.coin);
        let limit = coin.mul(&coin).mul(&square(&d)).mul(&square(&n));
        if off.mul(&off).sub(&limit).sign() > 0 {
            off.sign().cmp(&0)
        } else {
            Ordering::Equal
        }
    }
}

/// Where the line through `p` and `a` meets `target`, in their plane. Refused where that place
/// is past what a coordinate can hold: a comparison with it would say nothing.
fn cross(
    (p, a): (Point3, Point3),
    target: (Point3, Vec3),
    coin: f64,
    edge: usize,
) -> Result<Result<Point3, Moved>, BodyqError> {
    let d = unit3(a - p)?;
    let len = long(a - p)?;
    let (q, e) = target;
    // The sine between them and the plane's normal, taken to scale: a square of the sine is lost
    // where a very long edge still drifts far from the line.
    let Some((sine, normal)) = d.cross(e).length_and_unit() else {
        return Ok(Err(Moved::NeighbourParallel { edge }));
    };
    if sine * len <= coin {
        return Ok(Err(Moved::NeighbourParallel { edge }));
    }
    // From the corner that slides, not from the far one: a short slide on a long edge keeps its digits.
    let r = q - a;
    let normal = normal.as_vec();
    let (t, s) = (r.cross(e).dot(normal) / sine, r.cross(d).dot(normal) / sine);
    let (on_first, on_second) = (a + d * t, q + e * s);
    finite_point(on_first)?;
    finite_point(on_second)?;
    // Lines meant to cross in a plane do; skew ones are not this polygon's plane.
    if long(on_first - on_second)? > coin {
        return Err(BodyqError::Refused(BodyqRefusal::OffPlane));
    }
    Ok(Ok(on_first))
}

/// How long `v` is, refused past what a number can hold. Its squares are taken to scale, so a
/// length that can be held is not lost to them, however long or short.
fn long(v: Vec3) -> Result<f64, BodyqError> {
    if v.to_array() == [0.0; 3] {
        return Ok(0.0);
    }
    match v.length_and_unit() {
        Some((length, _)) => finite(length),
        None => Err(BodyqError::Refused(BodyqRefusal::NotFinite)),
    }
}

/// Moves edge `edge` of `polygon` (from corner `edge` to the corner after it) onto `line`, and
/// meets the edges beside it again there. `coincidence` is the distance within which two
/// places are one: it decides which edges are parallel (over their own length) and how far
/// the line may stand off the polygon's plane, and past it an edge turns round, has a length or
/// crosses another. A move that would leave no simple outline is not made ([`Moved`] says why).
/// An edge already on the line is moved too, its corners met again there
/// ([`polygon_sides_on_line`] says whether it needs to be).
///
/// # Errors
///
/// Refused for fewer than three corners or an edge past them
/// ([`Corners`](BodyqRefusal::Corners)), a corner, line or coincidence that is not finite, a
/// corner that would come to lie, or slide, farther than a number can hold
/// ([`NotFinite`](BodyqRefusal::NotFinite)), a negative coincidence
/// ([`NotPositive`](BodyqRefusal::NotPositive)), a line of no direction, or a line not in the
/// polygon's plane ([`OffPlane`](BodyqRefusal::OffPlane): it does not meet a neighbouring edge
/// within coincidence), or a corner whose place, as rounded, is off the line or the edge beside it
/// by more than the coincidence ([`Unplaced`](BodyqRefusal::Unplaced): the coordinates are too large
/// for it).
pub fn move_edge_onto_line(
    polygon: &[Point3],
    edge: usize,
    line: &Line3,
    coincidence: Length,
) -> Result<Moved, BodyqError> {
    move_edge(polygon, edge, line, coincidence, None).map(|m| m.moved)
}

/// [`move_edge_onto_line`] for an edge the caller lets drift from the line, and no farther than
/// the caller lets its corners go: how far each corner slides, and which one keeps a move from
/// being made. The coincidence still decides everything else, the plane the line lies in and
/// whether an edge beside it reaches the line among them. A move that fails for more than one
/// reason is said to fold or to cross before it is said to go too far.
///
/// # Errors
///
/// As [`move_edge_onto_line`], and for a limit that is not finite
/// ([`NotFinite`](BodyqRefusal::NotFinite)) or is negative
/// ([`NotPositive`](BodyqRefusal::NotPositive)).
pub fn move_edge_onto_line_within(
    polygon: &[Point3],
    edge: usize,
    line: &Line3,
    coincidence: Length,
    limits: &MoveLimits,
) -> Result<MoveWithin, BodyqError> {
    for limit in [limits.drift, limits.travel] {
        if finite(limit.mm())? < 0.0 {
            return Err(BodyqError::Refused(BodyqRefusal::NotPositive));
        }
    }
    move_edge(polygon, edge, line, coincidence, Some(limits))
}

/// The one move of [`move_edge_onto_line`] (no `limits`: the edge along the line within
/// coincidence, its corners going as far as the line is) and [`move_edge_onto_line_within`].
fn move_edge(
    polygon: &[Point3],
    edge: usize,
    line: &Line3,
    coincidence: Length,
    limits: Option<&MoveLimits>,
) -> Result<MoveWithin, BodyqError> {
    // Not made before both corners' places on the line are known.
    let not_made = |moved: Moved, limiting: Option<usize>| {
        Ok(MoveWithin {
            moved,
            travel: None,
            limiting,
        })
    };
    let n = polygon.len();
    if n < 3 || edge >= n {
        return Err(BodyqError::Refused(BodyqRefusal::Corners));
    }
    let coin = finite(coincidence.mm())?;
    if coin < 0.0 {
        return Err(BodyqError::Refused(BodyqRefusal::NotPositive));
    }
    for c in polygon {
        finite_point(*c)?;
    }
    finite_point(line.point)?;
    let along = unit3(line.direction)?;
    let corner = |i: usize| -> Result<Point3, BodyqError> {
        polygon
            .get(i)
            .copied()
            .ok_or(BodyqError::Refused(BodyqRefusal::Corners))
    };
    let (k, k1) = (edge, next(edge, n));
    let (a, b) = (corner(k)?, corner(k1)?);
    let length = long(b - a)?;
    if length <= coin {
        return not_made(Moved::Collapsed { edge: k }, None);
    }
    let drift = limits.map_or(coin, |l| l.drift.mm().max(coin));
    if finite(long(unit3(b - a)?.cross(along))? * length)? > drift {
        return not_made(Moved::EdgeNotParallel, None);
    }
    let (kp, kq) = (before(k, n), next(k1, n));
    let (p, q) = (corner(kp)?, corner(kq)?);
    for (from, to, edge, slides) in [(p, a, kp, k), (b, q, k1, k1)] {
        if long(to - from)? <= coin {
            return not_made(Moved::Collapsed { edge }, Some(slides));
        }
    }
    let target = (line.point, along);
    let new_a = match cross((p, a), target, coin, kp)? {
        Ok(x) => x,
        Err(m) => return not_made(m, Some(k)),
    };
    let new_b = match cross((q, b), target, coin, k1)? {
        Ok(x) => x,
        Err(m) => return not_made(m, Some(k1)),
    };
    // Each on its own: the larger of the two would pass over one that is not a number.
    let (slid_a, slid_b) = (long(new_a - a)?, long(new_b - b)?);
    let farther = if slid_b > slid_a { k1 } else { k };
    // The answer once both places are known; `on` is the changed edge at fault.
    let answer = |moved: Moved, on: Option<usize>| {
        Ok(MoveWithin {
            moved,
            travel: Some([slid_a, slid_b].map(Length::from_mm)),
            limiting: on.map(|on| match on {
                on if on == kp => k,
                on if on == k1 => k1,
                _ => farther,
            }),
        })
    };
    // A corner slid back past the far corner of its edge turns that edge round, and one slid
    // past the other moved corner turns the moved edge round; one slid onto it (an edge that
    // shrinks to nothing) does not.
    let before_a = unit3(a - p)?;
    for (kept, way, edge) in [
        (new_a - p, before_a, kp),
        (q - new_b, unit3(q - b)?, k1),
        (new_b - new_a, unit3(b - a)?, k),
    ] {
        if finite(kept.dot(way))? < -coin {
            return answer(Moved::Folds { edge }, Some(edge));
        }
    }
    let moved: Vec<Point3> = polygon
        .iter()
        .enumerate()
        .map(|(i, c)| {
            if i == k {
                new_a
            } else if i == k1 {
                new_b
            } else {
                *c
            }
        })
        .collect();
    // The polygon's plane holds the line and the edge before the moved one, which cross.
    let normal = unit3(before_a.cross(along))?;
    // On a sheet so large that its coordinates step by more than the coincidence, a corner may round
    // off its lines: which edges the moved ones cross would then say nothing of the move asked for.
    let target = PlaneLine::along(line.point, line.direction, normal, coin);
    for (new, old, far) in [(new_a, a, p), (new_b, b, q)] {
        let beside = PlaneLine::through(far, old, normal, coin)?;
        for its in [Some(&target), beside.as_ref()].into_iter().flatten() {
            if its.side(new)? != Ordering::Equal {
                return Err(BodyqError::Refused(BodyqRefusal::Unplaced));
            }
        }
    }
    if let Some((on, edge)) = crossed(&moved, [kp, k, k1], normal, coin)? {
        return answer(Moved::Crosses { edge }, Some(on));
    }
    // Two distances within coincidence are one: a travel given as the distance moved is enough.
    if limits.is_some_and(|l| slid_a.max(slid_b) > l.travel.mm() + coin) {
        return answer(Moved::TooFar, Some(k));
    }
    answer(Moved::Polygon(moved), None)
}

/// The angle between two planes ([`planes_angle`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PlanesAngle {
    /// The angle between the planes, radians, from 0 to a right angle.
    pub angle: f64,
    /// Whether they are square to each other: the cosine of the angle between their normals,
    /// held over the reach, within coincidence (the transverse miss in mm over the reach, as
    /// [`Near`] reads directions). Over a reach no longer than the coincidence every pair of
    /// planes is square, parallel ones too: give the reach of the sheets compared (their size)
    /// before reading this as a unique orientation.
    pub square: bool,
    /// Whether they are parallel over the reach ([`Meeting::Parallel`]): the sine of the angle
    /// between their normals, held over the reach, within coincidence. A slight kink that shows
    /// over the reach is not.
    pub parallel: bool,
}

/// The angle between planes `a` and `b`, from 0 (parallel) to a right angle, and whether they
/// are square to each other over the [`Near`]'s reach (#24556): `|cos| x reach` within the
/// coincidence, so square only means something over a reach longer than the coincidence
/// ([`PlanesAngle::square`]). A normal of any finite length other than zero gives its direction.
///
/// # Errors
///
/// Refused for a normal that is not finite or of no length.
pub fn planes_angle(
    a: &OutwardPlane,
    b: &OutwardPlane,
    near: &Near,
) -> Result<PlanesAngle, BodyqError> {
    let (ua, ub) = (unit3(a.outward)?, unit3(b.outward)?);
    let (sine, cosine) = (ua.cross(ub).length(), ua.dot(ub).abs());
    Ok(PlanesAngle {
        angle: fmath::atan2(sine, cosine),
        square: near.within(cosine * near.reach().mm()),
        parallel: near.one_line(ua, ub),
    })
}

/// A flat sheet as [`joint_lines`] reads it: its corners in order (a polygon in one plane, as
/// [`move_edge_onto_line`] leaves it) and the halfway plane it lies in.
#[derive(Debug, Clone, Copy)]
pub struct SheetOnPlane<'a> {
    /// The polygon's corners, in order.
    pub corners: &'a [Point3],
    /// The halfway plane the sheet lies in.
    pub plane: OutwardPlane,
}

/// Where two walls' sheets were joined, or tried: the line their halfway planes meet in
/// ([`planes_meeting`]) and the sheets of both walls there.
#[derive(Debug, Clone, PartialEq)]
pub struct SheetsMeeting {
    /// The line the two halfway planes meet in.
    pub line: Line3,
    /// The sheets of both walls, as indices into the sheets given.
    pub sheets: Vec<usize>,
}

/// How the walls on a joint line meet, read from the sides of the line their sheets lie on (a
/// wall is the sheets in one plane). The four cover every joint: two walls each ending or
/// running on, or more than two.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum WallsMeet {
    /// Two walls, each ending on the line: a corner (an L).
    Corner,
    /// Two walls, one ending on the line and one running on past it on both sides: a T (a rib
    /// standing on a floor).
    Tee,
    /// Two walls, each running on past the line on both sides: an X (two ribs crossing).
    Cross,
    /// Three walls or more on the line.
    Star,
}

/// Sheets that meet on one joint line ([`joint_lines`]).
#[derive(Debug, Clone, PartialEq)]
pub struct JointLine {
    /// The sheets on the line, as indices into the sheets given, in increasing order.
    pub sheets: Vec<usize>,
    /// The line's two ends: where the stretch on which the same walls meet the same way, at
    /// least two of them and one sheet's edge on it all along, starts and ends; the first at
    /// the start of the line's direction.
    pub ends: [Point3; 2],
    /// How the walls meet on it.
    pub meet: WallsMeet,
}

/// An edge of a sheet lying on a joint line: where along the line its two ends lie (exactly,
/// [`Along`]), and the direction into the sheet from it (in the sheet's plane, square to the
/// edge).
#[derive(Debug, Clone)]
struct OnLine {
    from: Along,
    to: Along,
    inward: Vec3,
}

/// A sheet read against one joint line: its unit normal, its edges on the line, and the
/// stretches of the line inside it (where the line crosses its interior), each as places along
/// the line, held exactly.
struct Reading {
    normal: Vec3,
    edges: Vec<OnLine>,
    inside: Vec<(Along, Along)>,
}

/// A place along a joint line, held exactly: `num / den` (`den > 0`) is `(p - o) . D` for the
/// point `p` there, with `o` the line's point and `D` its vector as given (not made unit). An
/// edge's end has `den` one; where an edge crosses the line, `num / den` is the crossing's
/// weighted mean of its ends, kept as a fraction ([`ExactLine::crossing`]). Two places are
/// compared, and a gap between them measured, by cross multiplication, and the point is formed
/// from the fraction with one division at the end ([`ExactLine::point`]): a quotient rounded
/// any earlier moves a crossing far along the line by more than a short joint (a crossing at
/// zero, read from corners `3 * 2^40` apart, lands `2^-13` off).
#[derive(Debug, Clone)]
struct Along {
    num: Expansion,
    den: Expansion,
}

impl Along {
    /// The place `num`, exactly.
    fn whole(num: Expansion) -> Self {
        Along {
            num,
            den: Expansion::of(1.0),
        }
    }

    /// How `self` compares with `other`, exactly (both denominators positive).
    fn cmp(&self, other: &Along) -> Ordering {
        exact_cmp(&self.num.mul(&other.den), &other.num.mul(&self.den))
    }
}

/// How `a` compares with `b`, exactly.
fn exact_cmp(a: &Expansion, b: &Expansion) -> Ordering {
    a.sub(b).sign().cmp(&0)
}

use scx_num::expansion::{
    ExactVec3 as Exact3, cross3 as exact_cross, difference3 as exact_offset, dot3 as exact_dot,
    vec3 as exact3,
};

/// A joint line as its places are read, exactly: its point `o`, its vector `D` as given (not
/// made unit: a unit vector rounded has `D . D` a little off one, and a point rebuilt as
/// `o + D t` from a far `o` then misses by that error times `t`, `1.9e-4` at `2^40`), `D . D`
/// and the coincidence squared. Every distance is a place's difference over `|D|`, so it is
/// compared with the coincidence as squares, both scaled by `D . D`.
// perf: exact sums of products (a few short `Vec`s) per corner and crossing where the pin
// rounds once; only the corners and crossings of the sheets named on a line are read. Each
// sheet admitted to a line, and each meeting checked against each line before it (its sheets'
// corners' places), is read exactly too.
struct ExactLine {
    o: Point3,
    d: Exact3,
    dd: Expansion,
    zone2: Expansion,
}

impl ExactLine {
    fn new(o: Point3, d: Vec3, zone: f64) -> Self {
        let d = exact3(d);
        let z = Expansion::of(zone);
        ExactLine {
            o,
            dd: exact_dot(&d, &d),
            d,
            zone2: z.mul(&z),
        }
    }

    /// Whether the line lies in `plane` (its normal `N` as given, any length) within
    /// coincidence over `reach`: its point within coincidence of the plane,
    /// `((o - P) . N)^2 <= zone^2 (N . N)`, and its direction within the angle coincidence
    /// over reach, `(N . D)^2 reach^2 <= zone^2 (N . N) (D . D)`. Exact, from the vectors as
    /// given: a unit normal rounded misses a plane through a far point by its error times the
    /// distance (a line at `2^40` along a diagonal floor read `2.1e-5` off it).
    fn in_plane(&self, plane: OutwardPlane, reach: f64) -> bool {
        let n = exact3(plane.outward);
        let nn = exact_dot(&n, &n);
        let off = exact_dot(&exact_offset(self.o, plane.point), &n);
        let tilt = exact_dot(&n, &self.d);
        let r = Expansion::of(reach);
        off.mul(&off).sub(&self.zone2.mul(&nn)).sign() <= 0
            && tilt
                .mul(&tilt)
                .mul(&r)
                .mul(&r)
                .sub(&self.zone2.mul(&nn).mul(&self.dd))
                .sign()
                <= 0
    }

    /// Whether the line through `o` along `d` (any length) is this line, over `reach`: its
    /// direction within the angle coincidence over reach, `|d x D|^2 reach^2 <= zone^2 (d . d)
    /// (D . D)`, and within coincidence of this line at both ends of the stretch from `o` to
    /// the far ends of `corners` along it. With `s = d . d` and `T` a place `(c - o) . d` (the
    /// least and greatest of the corners' and zero), the point there is `o + d T / s`, off this
    /// line by `U / s` with `U = (o - p) s + d T`, so the test is
    /// `|U x D|^2 <= zone^2 s^2 (D . D)`: exact, no point rebuilt and rounded (a far line
    /// rebuilt from its unit read the identical line `1e-4` away from itself).
    fn holds_line(
        &self,
        o: Point3,
        d: Vec3,
        corners: impl Iterator<Item = Point3>,
        reach: f64,
    ) -> bool {
        let d = exact3(d);
        let s = exact_dot(&d, &d);
        let r = Expansion::of(reach);
        let turn = exact_cross(&d, &self.d);
        if exact_dot(&turn, &turn)
            .mul(&r)
            .mul(&r)
            .sub(&self.zone2.mul(&s).mul(&self.dd))
            .sign()
            > 0
        {
            return false;
        }
        // The least and greatest place, zero among them.
        let (mut lo, mut hi) = (Expansion::default(), Expansion::default());
        for c in corners {
            let t = exact_dot(&exact_offset(c, o), &d);
            if exact_cmp(&t, &lo).is_lt() {
                lo = t;
            } else if exact_cmp(&t, &hi).is_gt() {
                hi = t;
            }
        }
        let from = exact_offset(o, self.o).map(|x| x.mul(&s));
        let bound = self.zone2.mul(&s).mul(&s).mul(&self.dd);
        [lo, hi].iter().all(|t| {
            let [fx, fy, fz] = &from;
            let [dx, dy, dz] = &d;
            let u = [fx.add(&dx.mul(t)), fy.add(&dy.mul(t)), fz.add(&dz.mul(t))];
            let c = exact_cross(&u, &self.d);
            exact_dot(&c, &c).sub(&bound).sign() <= 0
        })
    }

    /// The place of `p`: `(p - o) . D`.
    fn along(&self, p: Point3) -> Expansion {
        exact_dot(&exact_offset(p, self.o), &self.d)
    }

    /// Whether `p` lies within coincidence of the line: `|(p - o) x D|^2 <= zone^2 D . D`.
    fn on_line(&self, p: Point3) -> bool {
        let c = exact_cross(&exact_offset(p, self.o), &self.d);
        exact_dot(&c, &c).sub(&self.zone2.mul(&self.dd)).sign() <= 0
    }

    /// The side of the line `p` lies on, in the plane with the normal `normal` (any length):
    /// `(p - o) . (normal x D)`, or zero within coincidence of the line
    /// (`h^2 <= zone^2 |normal x D|^2`).
    fn side(&self, p: Point3, across: &Exact3, across2: &Expansion) -> Expansion {
        let h = exact_dot(&exact_offset(p, self.o), across);
        if h.mul(&h).sub(&self.zone2.mul(across2)).sign() <= 0 {
            Expansion::default()
        } else {
            h
        }
    }

    /// Where the edge from `a` to `b` crosses the line, from their places `ta`, `tb` and
    /// sides `ha`, `hb` (not zero both, of differing sign or one zero):
    /// `(ha tb - hb ta) / (ha - hb)`, kept as a fraction with a positive denominator.
    fn crossing(ta: &Expansion, tb: &Expansion, ha: &Expansion, hb: &Expansion) -> Along {
        let num = ha.mul(tb).sub(&hb.mul(ta));
        let den = ha.sub(hb);
        if den.sign() < 0 {
            Along {
                num: num.neg(),
                den: den.neg(),
            }
        } else {
            Along { num, den }
        }
    }

    /// Whether `later` lies no more than coincidence past `kept` (`later` not before it):
    /// the gap `g / (den_l den_k)`, over `|D|`, at most the coincidence, compared as
    /// `g^2 <= zone^2 (D . D) (den_l den_k)^2`.
    fn within(&self, later: &Along, kept: &Along) -> bool {
        let gap = later.num.mul(&kept.den).sub(&kept.num.mul(&later.den));
        let dens = later.den.mul(&kept.den);
        gap.mul(&gap)
            .sub(&self.zone2.mul(&self.dd).mul(&dens).mul(&dens))
            .sign()
            <= 0
    }

    /// The point at the place `t`: each coordinate `(o (D . D) den + D num) / ((D . D) den)`,
    /// formed exactly and divided once.
    fn point(&self, t: &Along) -> Point3 {
        let below = self.dd.mul(&t.den);
        let at = |oi: f64, di: &Expansion| {
            Expansion::of(oi)
                .mul(&below)
                .add(&di.mul(&t.num))
                .quotient(&below)
        };
        let [dx, dy, dz] = &self.d;
        Point3::new(at(self.o.x, dx), at(self.o.y, dy), at(self.o.z, dz))
    }
}

/// The tolerances a joint line is read with: `zone`, the coincidence, for places (the pin's zone
/// tolerance), and `reach`, over which the exact tests compare directions as `zone / reach`
/// squared (the sine of the pin's angular tolerance).
#[derive(Debug, Clone, Copy)]
struct Tol {
    zone: f64,
    reach: f64,
}

/// Sheet `index` read against `line`, its places read exactly; `None` when the line does not
/// lie in the sheet's plane, or the sheet has no area (its corners all on one line).
fn read_sheet(
    s: &SheetOnPlane,
    index: usize,
    line: &ExactLine,
    tol: Tol,
) -> Result<Option<Reading>, BodyqError> {
    let normal = unit3(s.plane.outward)?;
    if !line.in_plane(s.plane, tol.reach) {
        return Ok(None);
    }
    let count = s.corners.len();
    let corner = |i: usize| {
        i.checked_rem(count)
            .and_then(|j| s.corners.get(j))
            .copied()
            .ok_or(BodyqError::Refused(BodyqRefusal::Corners))
    };
    // The polygon's own turn along the plane's normal N as given: D = sum N.((Pi-P0) x (Pi+1-P0)),
    // twice the area times |N|, its interior to the left of each edge seen from the side D's
    // sign says. Formed exactly from exact differences: in doubles two large products can round
    // to one value, so the same outline read from another first corner loses its turn (t2
    // 1218zzDG: a 2^40-long sliver of altitude 2^-13 read O,R,A summed to 0). A turn with
    // D^2 <= z^4 (N.N), an area within the zone squared, has no sense.
    // perf: exact sums of degree-3 products per corner, per sheet read (cost not measured).
    let first = corner(0)?;
    let n = exact3(s.plane.outward);
    let mut turn = Expansion::default();
    for i in 1..count {
        let side = exact_cross(
            &exact_offset(corner(i)?, first),
            &exact_offset(corner(i + 1)?, first),
        );
        turn = turn.add(&exact_dot(&n, &side));
    }
    if turn
        .mul(&turn)
        .sub(&line.zone2.mul(&line.zone2).mul(&exact_dot(&n, &n)))
        .sign()
        <= 0
    {
        return Ok(None);
    }
    let sense = if turn.sign() > 0 { 1.0 } else { -1.0 };
    // Square to the line in the sheet's plane, from the vectors as given, exactly.
    let across = exact_cross(&exact3(s.plane.outward), &line.d);
    let across2 = exact_dot(&across, &across);
    let mut edges = Vec::new();
    let mut crossings = Vec::new();
    for i in 0..count {
        let (a, b) = (corner(i)?, corner(i + 1)?);
        if line.on_line(a) && line.on_line(b) {
            // Longer than the zone, exactly: |b - a| rounded can equal the zone when its
            // square is strictly above (t2 1218zzDG: 1 + 2^-56 against a zone of 1).
            let side = exact_offset(b, a);
            if exact_dot(&side, &side).sub(&line.zone2).sign() > 0 {
                edges.push(OnLine {
                    from: Along::whole(line.along(a)),
                    to: Along::whole(line.along(b)),
                    inward: normal.cross(b - a) * sense,
                });
            }
            continue;
        }
        // Where the edge crosses the line, read on the side each end lies: an end within the
        // zone of the line is on it, and counts with the side below it, so a corner the line
        // touches is crossed twice or not, and the ends of an edge on the line (skipped above)
        // lie on one side. Every corner then has one side, and a closed outline changes side an
        // even number of times.
        let (ha, hb) = (
            line.side(a, &across, &across2),
            line.side(b, &across, &across2),
        );
        if (ha.sign() > 0) != (hb.sign() > 0) {
            // The sides differ, so `ha - hb` is not zero, and the crossing lies between the
            // ends' places, exactly.
            crossings.push(ExactLine::crossing(
                &line.along(a),
                &line.along(b),
                &ha,
                &hb,
            ));
        }
    }
    if crossings.len() % 2 != 0 {
        return Err(BodyqError::Refused(BodyqRefusal::OddCrossings {
            sheet: index,
        }));
    }
    crossings.sort_by(Along::cmp);
    let inside = crossings
        .as_chunks::<2>()
        .0
        .iter()
        .map(|[x, y]| (x.clone(), y.clone()))
        .collect();
    Ok(Some(Reading {
        normal,
        edges,
        inside,
    }))
}

/// A wall on a stretch of a joint line: the normal `outward` of its first sheet's plane as
/// given and its unit `normal`, a point of it, and whether its sheets there lie on the line's
/// plus and minus sides (square to the line, in the wall's plane, the sides read from
/// `normal`).
#[derive(Debug, Clone, Copy)]
struct WallOn {
    outward: Vec3,
    normal: Vec3,
    point: Point3,
    plus: bool,
    minus: bool,
}

impl WallOn {
    /// Whether the plane through `point` with the normal `outward` (any length) is this wall's:
    /// its point within coincidence of the wall's plane, `((Q - P) . N)^2 <= zone^2 (N . N)`,
    /// and its normal within the angle coincidence over reach,
    /// `|N x M|^2 reach^2 <= zone^2 (N . N) (M . M)`. Exact, from the normals as given: a unit
    /// normal rounded misses a plane through a far point by its error times the distance (two
    /// exactly coplanar halves of a diagonal wall, one placed at `2^40`, read as two walls).
    // perf: exact sums of products (degree up to 6) per sheet and wall compared, where the pin
    // rounds once; only the walls on one stretch of a line are compared.
    fn holds(&self, outward: Vec3, point: Point3, tol: Tol) -> bool {
        let n = exact3(self.outward);
        let m = exact3(outward);
        let nn = exact_dot(&n, &n);
        let z = Expansion::of(tol.zone);
        let zone2 = z.mul(&z);
        let off = exact_dot(&exact_offset(point, self.point), &n);
        if off.mul(&off).sub(&zone2.mul(&nn)).sign() > 0 {
            return false;
        }
        let turn = exact_cross(&n, &m);
        let r = Expansion::of(tol.reach);
        exact_dot(&turn, &turn)
            .mul(&r)
            .mul(&r)
            .sub(&zone2.mul(&nn).mul(&exact_dot(&m, &m)))
            .sign()
            <= 0
    }

    /// Whether the wall runs on past the line on both sides.
    const fn through(&self) -> bool {
        self.plus && self.minus
    }
}

/// A stretch `[lo, hi]` of a joint line (distances along it) with the same walls on it all
/// along: the sheets on it and how the walls meet.
struct Piece {
    lo: Along,
    hi: Along,
    walls: Vec<WallOn>,
    sheets: Vec<usize>,
    meet: WallsMeet,
}

/// Whether `a` and `b` are the same walls, each ending on the line or running on past it
/// alike: the walls of `a` matched one to one with those of `b` (a matching that pairs them
/// all, found by augmenting paths). Matching each wall of `a` to any wall of `b` is not enough:
/// within the angle one wall (0.4 degrees about the line) can hold two that do not hold each
/// other (0 and 0.8 degrees), and the other wall of `b` then matches nothing.
fn same_walls(a: &[WallOn], b: &[WallOn], tol: Tol) -> bool {
    if a.len() != b.len() {
        return false;
    }
    let fits = |i: usize, j: usize| match (a.get(i), b.get(j)) {
        (Some(w), Some(v)) => v.holds(w.outward, w.point, tol) && v.through() == w.through(),
        _ => false,
    };
    // The wall of `a` each wall of `b` is matched to, and the other way round.
    let mut of_b: Vec<Option<usize>> = vec![None; b.len()];
    let mut of_a: Vec<Option<usize>> = vec![None; a.len()];
    for start in 0..a.len() {
        // Search breadth first from `start` along walls of `b` it fits and the walls of `a`
        // they are matched to, for a wall of `b` not matched yet; `came` is the wall of `a`
        // each wall of `b` was reached from.
        let mut came: Vec<Option<usize>> = vec![None; b.len()];
        let mut queue = std::collections::VecDeque::from([start]);
        let mut free = None;
        'search: while let Some(i) = queue.pop_front() {
            for (j, from) in came.iter_mut().enumerate() {
                if from.is_some() || !fits(i, j) {
                    continue;
                }
                *from = Some(i);
                if let Some(k) = of_b.get(j).copied().flatten() {
                    queue.push_back(k);
                } else {
                    free = Some(j);
                    break 'search;
                }
            }
        }
        // No wall of `b` is left for `start`: no matching pairs them all.
        let Some(mut j) = free else { return false };
        // The path back to `start`, each wall of `b` on it matched to the wall of `a` it was
        // reached from, which gives up the one it had.
        loop {
            let Some(i) = came.get(j).copied().flatten() else {
                return false;
            };
            let before = of_a.get(i).copied().flatten();
            if let (Some(x), Some(y)) = (of_b.get_mut(j), of_a.get_mut(i)) {
                *x = Some(i);
                *y = Some(j);
            }
            match before {
                Some(k) if i != start => j = k,
                _ => break,
            }
        }
    }
    true
}

/// The stretch `[lo, hi]` of the line along the unit `along`, read from the sheets `read`, no
/// edge on the line or stretch inside a sheet starting or ending within it: the sheets with an
/// edge all along it, or whose interior the line crosses all along it, grouped into walls.
/// `None` when no sheet has an edge there (no joint was made on it) or fewer than two walls
/// are on it.
fn piece(
    sheets: &[SheetOnPlane],
    read: &[(usize, Reading)],
    along: Vec3,
    (lo, hi): (&Along, &Along),
    tol: Tol,
) -> Option<Piece> {
    // The ends of every edge and stretch inside a sheet were snapped onto the kept cuts, so one
    // lies all along `[lo, hi]` exactly when it spans it. Not a test at the midpoint: that is
    // a third value between two cuts, and a short stretch would cover nothing were it rounded.
    let le = |x: &Along, y: &Along| x.cmp(y).is_le();
    let covers = |a: &Along, b: &Along| {
        let (s, e) = if le(a, b) { (a, b) } else { (b, a) };
        le(s, lo) && le(hi, e)
    };
    let mut walls: Vec<WallOn> = Vec::new();
    let mut on: Vec<usize> = Vec::new();
    let mut edged = false;
    for (i, r) in read {
        let edges: Vec<&OnLine> = r.edges.iter().filter(|e| covers(&e.from, &e.to)).collect();
        let through = edges.is_empty() && r.inside.iter().any(|(a, b)| covers(a, b));
        if edges.is_empty() && !through {
            continue;
        }
        edged |= !edges.is_empty();
        let Some(s) = sheets.get(*i) else { continue };
        let plane = s.plane;
        let at = if let Some(w) = walls
            .iter()
            .position(|w| w.holds(plane.outward, plane.point, tol))
        {
            w
        } else {
            walls.push(WallOn {
                outward: plane.outward,
                normal: r.normal,
                point: plane.point,
                plus: false,
                minus: false,
            });
            walls.len() - 1
        };
        let Some(wall) = walls.get_mut(at) else {
            continue;
        };
        let across = wall.normal.cross(along);
        if through {
            wall.plus = true;
            wall.minus = true;
        }
        for e in edges {
            if e.inward.dot(across) > 0.0 {
                wall.plus = true;
            } else {
                wall.minus = true;
            }
        }
        on.push(*i);
    }
    if !edged {
        return None;
    }
    let meet = match walls.as_slice() {
        [a, b] => match (a.through(), b.through()) {
            (false, false) => WallsMeet::Corner,
            (true, true) => WallsMeet::Cross,
            _ => WallsMeet::Tee,
        },
        [] | [_] => return None,
        _ => WallsMeet::Star,
    };
    Some(Piece {
        lo: lo.clone(),
        hi: hi.clone(),
        walls,
        sheets: on,
        meet,
    })
}

/// The joint lines `meetings` make among `sheets` (#24556): meetings on one line (one line over
/// the [`Near`]'s reach, and within coincidence all along the stretch their sheets reach) are
/// read together. The line is cut wherever a sheet's edge on it, or a stretch of it inside a
/// sheet, starts or ends (cuts within coincidence after one kept are that one, and each edge
/// and stretch inside a sheet is read from the cuts its ends were merged into), and each
/// stretch between two cuts is read on its own. A sheet is on a stretch when one of its edges
/// lies all along it (the sheet ends there, on the side its interior lies), or when the line
/// crosses its interior all along it (the sheet runs on past it on both sides: a floor a rib's
/// edge was moved onto). Sheets in one plane are one wall; how the walls meet is read from the
/// sides of the line they lie on ([`WallsMeet`]). A stretch where no sheet has an edge (no
/// joint was made there), or with fewer than two walls on it (a sheet moved onto a line the
/// other wall's sheet does not reach, or past the end of the other wall), is no joint and is
/// left out. Neighbouring stretches with the same walls, meeting the same way, are one joint
/// line (a floor split where a rib crosses it, along the other rib).
///
/// `stop` is polled before anything is read, once for each sheet and meeting checked, each
/// line and each stretch of it (the pin's cancel polls).
///
/// # Errors
///
/// Refused for a meeting naming a sheet past those given
/// ([`NoSheet`](BodyqRefusal::NoSheet)), a sheet with fewer than three corners
/// ([`Corners`](BodyqRefusal::Corners)), a corner, plane or line that is not finite, a normal
/// or direction of no length (every sheet's normal, whether a meeting names it or not), or a
/// sheet whose outline crosses a line an odd number of times
/// ([`OddCrossings`](BodyqRefusal::OddCrossings)). Cancelled by `stop`.
pub fn joint_lines(
    sheets: &[SheetOnPlane],
    meetings: &[SheetsMeeting],
    near: &Near,
    stop: &Stop,
) -> Result<Vec<JointLine>, BodyqError> {
    stop.check()?;
    for s in sheets {
        stop.check()?;
        if s.corners.len() < 3 {
            return Err(BodyqError::Refused(BodyqRefusal::Corners));
        }
        for c in s.corners {
            finite_point(*c)?;
        }
        finite_point(s.plane.point)?;
        unit3(s.plane.outward)?;
    }
    for (index, m) in meetings.iter().enumerate() {
        stop.check()?;
        finite_point(m.line.point)?;
        if !m.line.direction.is_finite() {
            return Err(BodyqError::Refused(BodyqRefusal::NotFinite));
        }
        if m.sheets.iter().any(|i| *i >= sheets.len()) {
            return Err(BodyqError::Refused(BodyqRefusal::NoSheet {
                meeting: index,
            }));
        }
    }
    let zone = near.coincidence().mm();
    let tol = Tol {
        zone,
        reach: near.reach().mm(),
    };
    // The meetings on one line, read together: the line (a point and its unit direction) and
    // the sheets of every meeting on it. A meeting joins a line found before when the two are
    // one line over the reach and the meeting's line stays within coincidence of it all along
    // the stretch the meeting's sheets reach (the distance from a line of a point moving along
    // another is largest at the ends of the stretch): two lines through one point at a small
    // angle drift apart along it, and each is read on its own.
    //
    // Nothing here is read in doubles: whether a meeting is on a line is read exactly from the
    // two points and vectors as given ([`ExactLine::holds_line`]), so the identical line always
    // holds it and splitting one meeting into two changes no joint. The line keeps its first
    // meeting's point and vector, and every place along it is held exactly ([`Along`],
    // [`ExactLine`]), so no point, near some sheets and far from others, loses a short joint,
    // whichever meeting comes first, and moving the point along the line moves no end.
    let mut lines: Vec<(ExactLine, Vec3, Vec<usize>)> = Vec::new();
    for m in meetings {
        stop.check()?;
        let along = unit3(m.line.direction)?;
        // A sheet named twice is read once, here and below.
        let mut named = m.sheets.clone();
        named.sort_unstable();
        named.dedup();
        // The stretch checked for drift runs from the meeting's own point to the far ends of
        // its sheets (the pin's).
        let corners = named
            .iter()
            .filter_map(|i| sheets.get(*i))
            .flat_map(|s| s.corners.iter().copied());
        let same = lines.iter_mut().find(|(l, _, _)| {
            l.holds_line(m.line.point, m.line.direction, corners.clone(), tol.reach)
        });
        match same {
            Some((_, _, on)) => on.extend_from_slice(&named),
            None => lines.push((
                ExactLine::new(m.line.point, m.line.direction, zone),
                along,
                named,
            )),
        }
    }
    let mut out = Vec::new();
    for (line, along, mut candidates) in lines {
        stop.check()?;
        candidates.sort_unstable();
        candidates.dedup();
        let mut read: Vec<(usize, Reading)> = Vec::new();
        for i in candidates {
            let Some(s) = sheets.get(i) else { continue };
            if let Some(r) = read_sheet(s, i, &line, tol)? {
                read.push((i, r));
            }
        }
        // Every place along the line where a sheet's edge on it, or a stretch of the line
        // inside a sheet, starts or ends (within coincidence, one place): between two of them
        // the same sheets lie on the line all along.
        let mut cuts: Vec<Along> = read
            .iter()
            .flat_map(|(_, r)| {
                r.edges
                    .iter()
                    .flat_map(|e| [e.from.clone(), e.to.clone()])
                    .chain(r.inside.iter().flat_map(|(a, b)| [a.clone(), b.clone()]))
            })
            .collect();
        cuts.sort_by(Along::cmp);
        cuts.dedup_by(|later, kept| line.within(later, kept));
        // Every edge and stretch inside a sheet then starts and ends at the place it was merged
        // into: the last cut kept at or before it, no more than coincidence back. Read with
        // their own ends, a stretch could lie strictly inside no stretch between the cuts kept
        // and be lost, longer than coincidence though it is (cuts at 0, 1, 2, 2.5 and 10 with a
        // coincidence of 1 keep 0, 2 and 10, and an edge from 1 to 2.5 covers the middle of
        // neither [0, 2] nor [2, 10]). Moved, it covers [0, 2]. An edge or stretch longer than
        // coincidence never shrinks to nothing: its two ends are more than coincidence apart,
        // so they cannot both be within it of one kept cut at or before them. Every end is a
        // cut, so one kept at or before it always exists.
        let snap = |t: &mut Along| {
            if let Some(kept) = cuts
                .partition_point(|c| c.cmp(t).is_le())
                .checked_sub(1)
                .and_then(|i| cuts.get(i))
            {
                t.clone_from(kept);
            }
        };
        for (_, r) in &mut read {
            for e in &mut r.edges {
                snap(&mut e.from);
                snap(&mut e.to);
            }
            for (a, b) in &mut r.inside {
                snap(a);
                snap(b);
            }
        }
        // Each stretch read on its own; neighbours with the same walls, meeting the same way,
        // are one joint line.
        let mut pieces: Vec<Piece> = Vec::new();
        for w in cuts.windows(2) {
            stop.check()?;
            let [lo, hi] = w else { continue };
            let Some(p) = piece(sheets, &read, along, (lo, hi), tol) else {
                continue;
            };
            match pieces.last_mut() {
                // Only a stretch starting at the cut the last one ended on continues it: a
                // stretch left out between them (no joint, or one wall) is a real gap, however
                // short.
                Some(last)
                    if p.lo.cmp(&last.hi).is_eq()
                        && last.meet == p.meet
                        && same_walls(&last.walls, &p.walls, tol) =>
                {
                    last.hi = p.hi;
                    last.sheets.extend(p.sheets);
                }
                _ => pieces.push(p),
            }
        }
        for mut p in pieces {
            p.sheets.sort_unstable();
            p.sheets.dedup();
            out.push(JointLine {
                sheets: p.sheets,
                ends: [line.point(&p.lo), line.point(&p.hi)],
                meet: p.meet,
            });
        }
    }
    Ok(out)
}
