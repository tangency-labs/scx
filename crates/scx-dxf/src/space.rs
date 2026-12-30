// Written for solidcorex. Apache-2.0.
// Ported from SolidCraft's `cad_geom::placement3` at the pin 784a872481 (PF5077, research 107 S11).
//! Placing the points of a DXF read as lines in space: the object coordinate system an entity is
//! drawn in ([`object_frame`]), its arcs as three points in the world ([`arc_pieces`],
//! [`circle_pieces`], [`bulge_middle`]), and the drawing's turn, scale and move ([`WirePlacement`]).
//!
//! An arc of a 3-D sketch is held by three points. Whether three points are one, and the box it
//! fills, is [`arc_from_3_points`](scx_planar::wire3d::arc_from_3_points) and
//! [`Arc3::extent`](scx_planar::wire3d::Arc3::extent).

use scx_num::eft::two_sum;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::wire3d::MEET;

/// Two angles of an `ARC` written closer than this (degrees) are one angle, to a writer's rounding.
const ANGLE_ROUNDING: f64 = 1e-9;

/// The shortest arc (degrees) whose ends a gap under [`CLOSED_GAP`] leaves open by mistake. On a
/// tiny radius the ends of three quarters of a circle are as close, and are meant.
const NEARLY_WHOLE: f64 = 359.0;

/// The gap (mm, in the sketch) between the ends of a nearly whole arc under which it is a circle
/// that its writer did not close. Chosen, not derived: a sketch takes ends as one point only
/// under [`MEET`].
const CLOSED_GAP: f64 = 1e-3;

/// How far (mm) one triple of points may put an arc's centre, or tilt its plane at the radius,
/// before the arc is held by two halves.
const HELD: f64 = 1e-6;

/// The rounding of an arc's point in the world, in steps of the largest number that made it
/// (`f64::EPSILON`): the point on the circle, then the frame's three products and three sums, its
/// origin the last.
const POINT_ROUNDING: f64 = 2.0;

/// The object coordinate system of an entity with this extrusion direction (groups 210, 220, 230),
/// by the DXF reference's arbitrary axis algorithm: z along the direction, x along world Y × z
/// where z lies within 1/64 of the world's Z axis in both x and y, along world Z × z elsewhere.
/// The direction `(0, 0, 1)` gives [`Frame::WORLD`]. A point of the entity (x and y as the file
/// gives them, z the elevation) is in the world at [`Frame::to_world`].
///
/// `None` for the zero vector or one with a component that is not finite: no direction.
#[must_use]
pub fn object_frame(extrusion: Vec3) -> Option<Frame> {
    let (_, z) = extrusion.length_and_unit()?;
    let up = if z.x.abs() < 1.0 / 64.0 && z.y.abs() < 1.0 / 64.0 {
        Vec3::Y
    } else {
        Vec3::Z
    };
    Frame::new(Point3::ORIGIN, *z, up.cross(*z))
}

/// Why [`arc_pieces`] draws nothing.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum NoArc {
    /// A value is not finite, the radius or the scale is not above 0, or a point is out of an
    /// `f64`'s range.
    BadValue,
    /// The arc has no length: its two angles are written as one, to a writer's rounding (closer
    /// than 1e-9 degrees). Angles written a turn apart are not one. The caller names the entity as
    /// skipped, as the 2-D reader does.
    SameAngle,
    /// The arc's angles are apart, but as rounded where it lies its ends are one point, or its
    /// middle is one of them: three points do not hold it. The caller names it as skipped.
    Degenerate,
}

/// An `ARC` in the world, each piece held by three points: start, middle, end. Two pieces are one
/// entity, for the caller to keep as one.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum ArcPieces {
    /// One arc.
    One([Point3; 3]),
    /// An arc over a half turn that three points do not hold: their rounding, at this distance
    /// from the origin, would move its centre by more than 1e-6 mm. Its ends stay as written.
    Halves {
        /// The two halves, which meet at the middle.
        halves: [[Point3; 3]; 2],
        /// Whether the ends, apart in the file, are one point to a sketch at this distance from
        /// the origin, for the caller to report.
        ends_lost: bool,
    },
    /// A whole circle, as [`circle_pieces`] gives it.
    Whole {
        /// The two half arcs.
        halves: [[Point3; 3]; 2],
        /// The gap that was closed, for the caller to report. `None` for an arc written as a
        /// whole turn.
        closed: Option<ClosedGap>,
    },
}

/// The gap of an `ARC` made a whole circle.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ClosedGap {
    /// The distance between the arc's ends (mm), by its radius and angles.
    pub gap: f64,
    /// The limit it is under (mm).
    pub limit: f64,
    /// The ends as written, in the world: another entity may have met one.
    pub ends: [Point3; 2],
}

/// How an `ARC` runs by its two angles, in degrees.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Turn {
    /// Where it starts, within a turn of 0.
    pub from: f64,
    /// How far it runs counter-clockwise from there, above 0. An arc short of its turn by less than
    /// an `f64`'s step at 360 has 360 here too: [`Turn::is_whole`] tells.
    pub sweep: f64,
    /// How far on it is from its end to its start: 0 for a whole turn only. It is told from the
    /// angles and not from `sweep`, which has not the digits for a small one.
    pub left_out: f64,
}

impl Turn {
    /// The turn of an arc from two angles in degrees. `None` when the angles as written differ by
    /// less than `1e-9` degrees, or one is not a finite number: no arc.
    ///
    /// The angles are directions: each is brought within a turn by itself, exactly, so any number
    /// of turns more or less changes nothing, but where the two directions agree. Angles written
    /// apart in one direction are a turn or more apart, and the arc is a whole turn (0 to 360, 0
    /// to 720, 360 to 0). Directions that differ, by however little, make a short arc or one
    /// nearly whole, as they are written: 0 to 360.00000000000006 is 5.7e-14 long, and
    /// 360.00000000000006 to 0 leaves 5.7e-14 out. How long that is in the sketch is for the
    /// radius to say, so no angle is too small to tell here.
    #[must_use]
    pub fn of([from, to]: [f64; 2]) -> Option<Self> {
        // each by itself: the difference of two finite angles may be past the largest number
        if !(from.is_finite() && to.is_finite()) || (to - from).abs() < ANGLE_ROUNDING {
            return None;
        }
        let (start, end) = (from % 360.0, to % 360.0);
        // How far the end is past the nearest whole number of turns from the start, rounded once:
        // `apart + rest` is the difference exactly, and so is taking the turns (0, 1 or 2) off
        // `apart`, which is within half a turn of them. It is 0 only for one direction.
        let (apart, rest) = two_sum(end, -start);
        let past = (apart - 360.0 * (apart / 360.0).round()) + rest;
        let (sweep, left_out) = if past > 0.0 {
            (past, 360.0 - past)
        } else {
            (360.0 + past, -past)
        };
        Some(Self {
            from: start,
            sweep,
            left_out,
        })
    }

    /// Whether it is a whole turn as written.
    #[must_use]
    pub fn is_whole(&self) -> bool {
        self.left_out == 0.0
    }
}

/// The gap between the ends of an arc on `radius` that leaves `left_out` degrees (under 180) out of
/// its turn, in millimetres at `scale` to one unit, and the limit under which the arc is a circle
/// its writer did not close ([`closing_limit`]). Both readers ask this.
pub(crate) fn gap_and_limit(radius: f64, left_out: f64, scale: f64) -> (f64, f64) {
    // The diameter need not fit. Apply a shrinking scale first, but when both factors
    // exceed one let a short chord reduce the radius before multiplying by the scale.
    let chord = 2.0 * fmath::sind(left_out * 0.5);
    let gap = if radius > 1.0 && scale > 1.0 {
        radius * chord * scale
    } else {
        radius * scale * chord
    };
    (gap, closing_limit(left_out))
}

/// The gap (mm) under which an arc that leaves `left_out` degrees out of its turn is a whole one
/// its writer did not close: [`CLOSED_GAP`] on a nearly whole arc, [`MEET`] on any other.
pub(crate) fn closing_limit(left_out: f64) -> f64 {
    if left_out < 360.0 - NEARLY_WHOLE {
        CLOSED_GAP
    } else {
        MEET
    }
}

/// A circle of an entity: its centre in the object coordinate system `frame`.
struct Round<'a> {
    centre: Point3,
    radius: f64,
    frame: &'a Frame,
}

impl<'a> Round<'a> {
    fn new(centre: Point3, radius: f64, frame: &'a Frame) -> Option<Self> {
        (centre.is_finite() && radius.is_finite() && radius > 0.0).then_some(Self {
            centre,
            radius,
            frame,
        })
    }

    /// The point `on` degrees on from `from`, in the world. `None` out of an `f64`'s range.
    fn at(&self, from: f64, on: f64) -> Option<Point3> {
        // What the sum rounds off (under 1e-13) turns the point by its first order, so that the
        // middle of an arc a few steps of its angle long lies between its ends.
        let (degrees, rest) = two_sum(from, on);
        let (sin, cos) = fmath::sincosd(degrees);
        let rest = rest.to_radians();
        let (sin, cos) = (sin + cos * rest, cos - sin * rest);
        let (c, r) = (self.centre, self.radius);
        let local = Point3::new(c.x + r * cos, c.y + r * sin, c.z);
        Some(self.frame.to_world(local)).filter(|p| p.is_finite())
    }

    /// The arc of `sweep` degrees from `start`, the point at `from`, to `end`, in two halves.
    fn halves(&self, from: f64, sweep: f64, [start, end]: [Point3; 2]) -> Option<[[Point3; 3]; 2]> {
        let half = self.at(from, sweep * 0.5)?;
        Some([
            [start, self.at(from, sweep * 0.25)?, half],
            [half, self.at(from, sweep * 0.75)?, end],
        ])
    }

    fn whole(&self) -> Option<[[Point3; 3]; 2]> {
        let start = self.at(0.0, 0.0)?;
        self.halves(0.0, 360.0, [start, start])
    }

    /// Whether the start, middle and end of an arc over a half turn hold its centre and plane
    /// to `HELD` mm. The ends' rounding turns the chord between them, and the
    /// circle about its middle point with it: by twice the rounding over the chord, at the
    /// diameter's distance.
    fn held_by_three(&self, left_out: f64, scale: f64) -> bool {
        let largest = |p: Point3| p.x.abs().max(p.y.abs()).max(p.z.abs());
        // The frame's origin is added to a point last, so its size counts as the centre's does.
        let size = largest(self.centre) * scale
            + self.radius * scale
            + largest(self.frame.origin()) * scale;
        let rounding = POINT_ROUNDING * f64::EPSILON * size;
        // The chord is the diameter times this sine. Cancel the diameter before comparing
        // in millimetres: otherwise both products can overflow and compare equal.
        rounding <= HELD * fmath::sind(left_out * 0.5)
    }
}

/// A `CIRCLE` as two half arcs that meet exactly at both ends, each held by three points (start,
/// middle, end) in the world. `centre` is in the entity's object coordinate system `frame` (its z
/// the elevation). The two are one entity, for the caller to keep as one.
///
/// `None` when a value is not finite, `radius` is not above 0, or a point is out of an `f64`'s
/// range.
#[must_use]
pub fn circle_pieces(centre: Point3, radius: f64, frame: &Frame) -> Option<[[Point3; 3]; 2]> {
    Round::new(centre, radius, frame)?.whole()
}

/// An `ARC` as arcs held by three points in the world. `centre` is in the entity's object
/// coordinate system `frame` (its z the elevation); the arc runs counter-clockwise there from
/// `degrees[0]` to `degrees[1]`, each read modulo 360. A `CIRCLE` is [`circle_pieces`]. `scale` is
/// the millimetres of the sketch in one unit of the drawing, its placement's scale included.
///
/// The arc is a whole circle, exactly as a `CIRCLE` is, when
/// - its angles are written a turn or more apart in one direction (0 to 360, 360 to 0);
/// - it is over 359 degrees and its ends are less than 0.001 mm apart, a circle not closed (0 to
///   359.99999999999994 among them);
/// - it is over a half turn and its ends are one point to a sketch ([`MEET`]).
///
/// The gap is told from the radius and the angles, before a point is rounded, so the answer is one
/// wherever the arc lies. Any other arc is one arc, or two halves where three points would not
/// hold its centre.
///
/// # Errors
/// [`NoArc::BadValue`] for a value or a point it cannot place, [`NoArc::SameAngle`] for two
/// angles written as one, [`NoArc::Degenerate`] for an arc too short for its place to hold three
/// points of it.
pub fn arc_pieces(
    centre: Point3,
    radius: f64,
    degrees: [f64; 2],
    frame: &Frame,
    scale: f64,
) -> Result<ArcPieces, NoArc> {
    let round = Round::new(centre, radius, frame).ok_or(NoArc::BadValue)?;
    if !(degrees.iter().all(|d| d.is_finite()) && scale.is_finite() && scale > 0.0) {
        return Err(NoArc::BadValue);
    }
    let turn = Turn::of(degrees).ok_or(NoArc::SameAngle)?;
    let (from, sweep) = (turn.from, turn.sweep);
    let whole = |closed| {
        let halves = round.whole().ok_or(NoArc::BadValue)?;
        Ok(ArcPieces::Whole { halves, closed })
    };
    if turn.is_whole() {
        return whole(None);
    }
    let at = |from: f64, on: f64| round.at(from, on).ok_or(NoArc::BadValue);
    let ends @ [start, end] = [at(from, 0.0)?, at(degrees[1] % 360.0, 0.0)?];
    if sweep > 180.0 {
        let (gap, limit) = gap_and_limit(radius, turn.left_out, scale);
        if gap < limit {
            return whole(Some(ClosedGap { gap, limit, ends }));
        }
        // Asked of the points as rounded: three with their ends in one place hold no circle.
        // Scale their difference before squaring it: a tiny drawing can be enlarged.
        let ends_lost = ((start - end) * scale).length() < MEET;
        if ends_lost || !round.held_by_three(turn.left_out, scale) {
            let halves = round.halves(from, sweep, ends).ok_or(NoArc::BadValue)?;
            return Ok(ArcPieces::Halves { halves, ends_lost });
        }
    }
    let middle = at(from, sweep * 0.5)?;
    if sweep <= 180.0 && (start == end || middle == start || middle == end) {
        return Err(NoArc::Degenerate);
    }
    Ok(ArcPieces::One([start, middle, end]))
}

/// The point halfway along the arc of a polyline's segment from `from` to `to` with a bulge, in
/// the world. The ends are in the object coordinate system `frame`, at one height (`from`'s is
/// read). The bulge is the tangent of a quarter of the arc's angle: above 0 the arc turns
/// counter-clockwise, and lies to the right of the way from `from` to `to`.
///
/// `None` when the ends are one point of the plane, or a value or the result is not finite.
#[must_use]
pub fn bulge_middle(from: Point3, to: Point3, bulge: f64, frame: &Frame) -> Option<Point3> {
    let (dx, dy) = (to.x - from.x, to.y - from.y);
    if dx == 0.0 && dy == 0.0 {
        return None;
    }
    // The arc stands `bulge` half chords off the chord, square to it: the chord's length cancels.
    let half = bulge * 0.5;
    let middle = from.midpoint(to);
    let local = Point3::new(middle.x + half * dy, middle.y - half * dx, from.z);
    Some(frame.to_world(local)).filter(|p| to.z.is_finite() && p.is_finite())
}

/// A drawing's place in a sketch: `pivot` to the origin, a turn about Z, a scale (heights too),
/// then a move in x and y.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct WirePlacement {
    pivot: Point2,
    sin: f64,
    cos: f64,
    scale: f64,
    shift: Vec2,
}

impl WirePlacement {
    /// The placement that turns by `degrees` counter-clockwise (exactly, at a multiple of 90) and
    /// scales by `scale` about `pivot`, then moves `pivot` to `shift`. `None` unless every value
    /// is finite and `scale` is above 0.
    #[must_use]
    pub fn new(pivot: Point2, degrees: f64, scale: f64, shift: Vec2) -> Option<Self> {
        let finite =
            pivot.is_finite() && degrees.is_finite() && scale.is_finite() && shift.is_finite();
        if !(finite && scale > 0.0) {
            return None;
        }
        let (sin, cos) = fmath::sincosd(degrees);
        Some(Self {
            pivot,
            sin,
            cos,
            scale,
            shift,
        })
    }

    /// The point `p` placed. It is measured from the pivot before it is turned, so a drawing far
    /// from its origin (a survey) loses nothing to the distance.
    #[must_use]
    pub fn point(&self, p: Point3) -> Point3 {
        let (x, y) = (p.x - self.pivot.x, p.y - self.pivot.y);
        Point3::new(
            (x * self.cos - y * self.sin) * self.scale + self.shift.x,
            (x * self.sin + y * self.cos) * self.scale + self.shift.y,
            p.z * self.scale,
        )
    }
}
