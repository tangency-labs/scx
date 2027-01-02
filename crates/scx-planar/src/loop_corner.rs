// Written for solidcorex. Apache-2.0.
//! Where the moved segments of a planar loop meet again at a corner (PF5074, research 107 slice
//! S8; SolidCraft's `cad_geom::loop_corner`, whole). An arc and a line, or two arcs of different
//! circles, each moved square to itself, no longer meet at their old ends: the corner goes to
//! where their moved carriers cross, nearest the old corner, and each arc is cut there. A corner
//! the walls open out at is closed by an arc or by the two end tangents.
//!
//! | SolidCraft (`cad_geom::loop_corner`) | here |
//! |---|---|
//! | `moved_corner(prev, prev_moved, next, next_moved, corner, d)`, `None` for a free curve, two lines or no crossing | [`moved_corner`] of two [`MovedSide`]s ([`MovedCornerError`]); a free curve is no side |
//! | `circles_cross(c0, r0, c1, r1, slack, near)` | [`circles_cross`] of two [`Circle`]s |
//! | `arc_between(arc, a, b)`, `None` for a segment that is no arc | [`arc_between`] of an [`ArcOf`] |
//! | `opening_corner(.., round: bool)` | [`opening_corner`] of two [`CornerEnd`]s, closed by an [`Opening`] |
//! | `OpenCorner::pieces: [Option<Seg2>; 2]` | [`OpenCorner::pieces`], a slice of [`CornerPieces`] |
//!
//! "To its right" is the outside of a counter-clockwise loop, as in [`crate::offset_loop`].

use core::f64::consts::{PI, TAU};

use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::vector2d::{Point2, UnitVec2, Vec2};
use scx_profile::Seg2;

use crate::sketch_geom::Circle;

/// The least distance between two circles' centres that gives them a line of centres (the pin's).
const CONCENTRIC: f64 = 1e-12;
/// The least sweep an arc cut anew keeps (the pin's).
const LEAST_SWEEP: f64 = 1e-9;
/// The sine of the turn under which two end tangents run on as one line (the pin's), or straight
/// back on each other.
const RUNS_ON: f64 = 1e-12;
/// How many units in the last place of the sizes they are made of two carriers may stand apart
/// and still touch (the pin's).
const TOUCH_ULPS: f64 = 16.0;

/// One of the two segments that met at a corner.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum MovedSide {
    /// An arc: the circle it was moved onto.
    Arc(Circle),
    /// A line, as it was before the move.
    Line {
        /// Its start.
        a: Point2,
        /// Its end.
        b: Point2,
    },
}

/// Why two moved sides have no corner.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum MovedCornerError {
    /// Both sides are lines: their corner is where the two lines cross.
    TwoLines,
    /// A line has no length, so no direction to be moved across.
    NoLength,
    /// The moved carriers do not cross.
    Apart,
}

impl MovedCornerError {
    /// Always [`ErrorKind::Refused`].
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        ErrorKind::Refused
    }

    /// A stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::TwoLines => "moved_corner_two_lines",
            Self::NoLength => "moved_corner_no_length",
            Self::Apart => "moved_corner_apart",
        }
    }
}

impl core::fmt::Display for MovedCornerError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        f.write_str(match self {
            Self::TwoLines => "two moved lines meet where the lines cross, not on a circle",
            Self::NoLength => "a line of no length has no direction to be moved across",
            Self::Apart => "the moved sides of the corner do not cross",
        })
    }
}

impl core::error::Error for MovedCornerError {}

/// A side once moved: a circle, or a line through `at` along `along`.
enum Carrier {
    Circle(Circle),
    Line { at: Point2, along: Vec2 },
}

const fn right(t: Vec2) -> Vec2 {
    Vec2::new(t.y, -t.x)
}

fn nearer(p: Point2, q: Point2, to: Point2) -> Point2 {
    if p.distance(to) <= q.distance(to) {
        p
    } else {
        q
    }
}

impl MovedSide {
    /// The side's carrier, a line moved `d` to its right. The line is held at its end nearest
    /// `corner`: the crossing is worked out from that point, and an end far away would lose it to
    /// cancellation (a line from (-1e9, -1e9) to a circle of radius 0.0011 was 1.7e-7 off).
    fn carrier(self, corner: Point2, d: f64) -> Result<Carrier, MovedCornerError> {
        match self {
            Self::Arc(circle) => Ok(Carrier::Circle(circle)),
            Self::Line { a, b } => {
                let len = a.distance(b);
                if len.is_nan() || len <= 0.0 {
                    return Err(MovedCornerError::NoLength);
                }
                let along = (b - a) * (1.0 / len);
                Ok(Carrier::Line {
                    at: nearer(a, b, corner) + right(along) * d,
                    along,
                })
            }
        }
    }
}

/// Where the moved sides of a corner cross, nearest `corner`, the old one: an arc's circle is
/// already moved, a line is moved here, `d` to its right.
///
/// # Errors
///
/// [`MovedCornerError`].
pub fn moved_corner(
    prev: MovedSide,
    next: MovedSide,
    corner: Point2,
    d: f64,
) -> Result<Point2, MovedCornerError> {
    // How far the carriers may sit off where they should, from rounding alone: every point here
    // is made of the corner, the centres, the radii and the move by a few operations, each off by
    // at most an ulp of the largest of them. A line moved 99.99 onto a circle of radius 0.01
    // about a corner 100 away lands 1e-14 off, while its distance to the circle is 1e-15.
    let size = |v: Point2| v.x.abs() + v.y.abs();
    let reach = |c: Circle| {
        TOUCH_ULPS * f64::EPSILON * (size(corner) + size(c.centre) + c.radius.abs() + d.abs())
    };
    let met = match (prev.carrier(corner, d)?, next.carrier(corner, d)?) {
        (Carrier::Line { .. }, Carrier::Line { .. }) => return Err(MovedCornerError::TwoLines),
        (Carrier::Circle(c), Carrier::Line { at, along })
        | (Carrier::Line { at, along }, Carrier::Circle(c)) => {
            line_crosses(at, along, c, reach(c), corner)
        }
        (Carrier::Circle(p), Carrier::Circle(q)) => {
            circles_cross(p, q, reach(p) + reach(q), corner)
        }
    };
    met.ok_or(MovedCornerError::Apart)
}

/// Where the line through `at` along `along` (a unit vector) crosses `c`, nearest `near`; a line
/// up to `slack` past the circle touches it.
fn line_crosses(at: Point2, along: Vec2, c: Circle, slack: f64, near: Point2) -> Option<Point2> {
    // In the circle's own frame: `h` runs from the centre square to the line, and the crossings
    // lie `sqrt(r^2 - |h|^2)` either side of its foot. The usual `b^2 - (|w|^2 - r^2)` loses the
    // crossing to cancellation when the line's point lies far from a small circle.
    let w = at - c.centre;
    let h = w - along * w.dot(along);
    let off = h.dot(h);
    let touches = off.sqrt() <= c.radius + slack;
    if !touches {
        return None;
    }
    let half = (c.radius * c.radius - off).max(0.0).sqrt();
    let foot = c.centre + h;
    let met = nearer(foot - along * half, foot + along * half, near);
    met.is_finite().then_some(met)
}

/// Where two circles cross, nearest `near`. Circles whose centres are up to `slack` farther apart
/// than an outer touch, or nearer than an inner one, touch, at the point between them. `None` for
/// circles that do not cross, concentric ones, and a crossing that is not finite.
///
/// Worked out from the smaller circle's centre: the crossings lie `(l^2 + rs^2 - rl^2) / 2l` along
/// the line of centres, `l` the centres' distance and `rs` and `rl` the radii. Two of the three
/// squares may be far larger than what is left of them, so their difference is taken as a product:
///
/// - `l >= rs`: `(l - rl)(l + rl) + rs^2`. Taking the squares one by one put the crossing of
///   circles of radii 1e6 and 0.002 a thousandth off the small one.
/// - `l < rs`: `l^2 + (rs - rl)(rs + rl)`. The first form loses `l^2` in `rl^2` here: circles of one
///   radius 8192 with centres 2^-14 apart crossed at a centre's height, not halfway between.
///
/// Circles that cross have `|l - rl| <= rs` and `rl - rs <= l`, so either way the place along the
/// line is right to a few roundings of `rs` or of `l`, the larger: no worse than the centres' own.
#[must_use]
pub fn circles_cross(a: Circle, b: Circle, slack: f64, near: Point2) -> Option<Point2> {
    let (small, large) = if a.radius.abs() <= b.radius.abs() {
        (a, b)
    } else {
        (b, a)
    };
    let l = small.centre.distance(large.centre);
    if l.is_nan() || l <= CONCENTRIC {
        return None;
    }
    let (rs, rl) = (small.radius, large.radius);
    // The allowance is on the centres' distance.
    if l > rl.abs() + rs.abs() + slack || l < rl.abs() - rs.abs() - slack {
        return None;
    }
    let u = (large.centre - small.centre) * (1.0 / l);
    let squares = if l < rs.abs() {
        l * l + (rs - rl) * (rs + rl)
    } else {
        (l - rl) * (l + rl) + rs * rs
    };
    let x = squares / (2.0 * l);
    let half = (rs * rs - x * x).max(0.0).sqrt();
    let (mid, across) = (small.centre + u * x, u.perp() * half);
    let met = nearer(mid + across, mid - across, near);
    met.is_finite().then_some(met)
}

/// An arc by its circle, start angle and signed sweep: the fields of [`Seg2::Arc`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ArcOf {
    /// Its circle.
    pub circle: Circle,
    /// Its start angle.
    pub start: f64,
    /// Its signed sweep.
    pub sweep: f64,
}

impl From<ArcOf> for Seg2 {
    fn from(arc: ArcOf) -> Self {
        Self::Arc {
            centre: arc.circle.centre,
            radius: arc.circle.radius,
            start: arc.start,
            sweep: arc.sweep,
        }
    }
}

/// `arc` cut to run from `a` to `b` on its circle, turning the same way. A point off the arc moves
/// its own end out: `a` the start, back by less than half a turn, and `b` the end, on by less than
/// half a turn. `None` where the cut keeps no arc: past half a turn, for points that passed each
/// other, or where the two ends would meet round the circle.
#[must_use]
pub fn arc_between(arc: ArcOf, a: Point2, b: Point2) -> Option<ArcOf> {
    let start = (a - arc.circle.centre).angle();
    let end = (b - arc.circle.centre).angle();
    let (whole, way) = (arc.sweep.abs(), arc.sweep.signum());
    // How far on from the arc's start an angle lies, in [0, TAU). The start's whole turns go
    // first, for a large one not to round the angles away.
    let from = arc.start.rem_euclid(TAU);
    let ahead = |angle: f64| ((angle - from) * way).rem_euclid(TAU);
    // What an angle is off by: a few roundings, the start's own for its turns, and those of the
    // coordinates seen from the centre.
    let far = (arc.circle.centre - Point2::ORIGIN).length() / arc.circle.radius;
    let rounding = 1e-14 + f64::EPSILON * (arc.start.abs() + 4.0 * far);
    let (on, before) = (whole + rounding, TAU - rounding);
    let (a, b) = (ahead(start), ahead(end));
    // Where each may lie: on the arc, or off it by its own end. A place at the arc's start may
    // round to just before it, and where the arc closes but for the rounding it is by the end too.
    let firsts = [
        (a <= on).then_some(a),
        (a >= before || (a > on && TAU - a < PI)).then_some(a - TAU),
    ];
    let lasts = [
        (b <= on || (b < before && b - whole < PI)).then_some(b),
        (b >= before).then_some(b - TAU),
        (b + TAU <= on).then_some(b + TAU),
    ];
    // The two are taken together: only some pairs are as far apart as the points themselves, and
    // points that passed each other are the rest of the circle apart.
    let sweep = ((end - start) * way).rem_euclid(TAU);
    let kept = firsts.iter().flatten().any(|from| {
        let mut to = lasts.iter().flatten();
        to.any(|to| (to - from - sweep).abs() <= LEAST_SWEEP)
    });
    (sweep > LEAST_SWEEP && sweep < TAU - LEAST_SWEEP && kept).then_some(ArcOf {
        start,
        sweep: way * sweep,
        ..arc
    })
}

/// A segment's end at a corner: where it is and the way the loop runs there.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CornerEnd {
    /// The end.
    pub at: Point2,
    /// The unit tangent there, the way the loop runs.
    pub along: UnitVec2,
}

/// What closes a corner the moved segments open out at.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Opening {
    /// An arc about the corner, as a cone about it gives at one height.
    Round,
    /// Each segment runs on along its end tangent until the two meet, as flat faces do.
    Tangent,
}

/// The pieces that close a corner.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum CornerPieces {
    /// One arc, or one line where the end tangents are parallel.
    One([Seg2; 1]),
    /// The two runs along the end tangents to where they cross.
    Two([Seg2; 2]),
}

/// A corner the moved segments opened out at, closed.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct OpenCorner {
    /// The incoming segment's end, moved.
    pub end: Point2,
    /// The outgoing segment's start, moved.
    pub start: Point2,
    /// What joins them.
    pub closed_by: CornerPieces,
}

impl OpenCorner {
    /// The pieces from [`OpenCorner::end`] to [`OpenCorner::start`], in order.
    #[must_use]
    pub const fn pieces(&self) -> &[Seg2] {
        match &self.closed_by {
            CornerPieces::One(one) => one,
            CornerPieces::Two(two) => two,
        }
    }
}

/// Closes the corner between a segment that ends at `into` and one that starts at `out`, both
/// moved `d` to their right, where the walls open out: `into.along x out.along` has the sign of
/// `d`. A round corner is an arc of radius `|d|` about `out.at`, and turns the way `d` says: where the
/// walls run straight back on each other, half a turn past their end, positive for `d >= 0`.
#[must_use]
pub fn opening_corner(into: CornerEnd, out: CornerEnd, d: f64, closed: Opening) -> OpenCorner {
    let end = into.at + right(*into.along) * d;
    let start = out.at + right(*out.along) * d;
    let turn = into.along.cross(*out.along);
    let closed_by = match closed {
        Opening::Round => CornerPieces::One([Seg2::Arc {
            centre: out.at,
            radius: d.abs(),
            start: (end - out.at).angle(),
            sweep: round_sweep(turn, into.along.dot(*out.along), d),
        }]),
        Opening::Tangent if turn.abs() < RUNS_ON => {
            CornerPieces::One([Seg2::Line { a: end, b: start }])
        }
        Opening::Tangent => {
            // end + t into = start - u out: t = ((start - end) x out) / (into x out).
            let met = end + *into.along * ((start - end).cross(*out.along) / turn);
            CornerPieces::Two([
                Seg2::Line { a: end, b: met },
                Seg2::Line { a: met, b: start },
            ])
        }
    };
    OpenCorner {
        end,
        start,
        closed_by,
    }
}

/// The sweep of the arc that closes a corner of end tangents with the cross product `turn` and the
/// dot product `dot`, moved by `d`. Between tangents straight back on each other -pi and pi are the
/// two ways round, and the sign of `turn` is a rounding's or a zero's: there the way is `d`'s, the
/// one past the walls' end. A `turn` with the sign of `d` is never changed by that, however wide
/// [`RUNS_ON`] is.
fn round_sweep(turn: f64, dot: f64, d: f64) -> f64 {
    let sweep = fmath::atan2(turn, dot);
    if dot >= 0.0 || turn.abs() >= RUNS_ON {
        sweep
    } else if d < 0.0 && sweep > 0.0 {
        sweep - TAU
    } else if d >= 0.0 && sweep < 0.0 {
        sweep + TAU
    } else {
        sweep
    }
}
