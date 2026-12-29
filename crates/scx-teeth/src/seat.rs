// Derived from solidcore `solidcore/crates/solidcore/src/teeth/seat.rs` at commit
// 03e16c9ee766de5b9b1ced845e5149d62ff493b8.
// Upstream record (none at the pin; its first module-doc paragraph, verbatim): Where a spline
// sits on a round face of a part, and the measures a caller that cuts it takes of the face and
// of what it cuts.
// Not upstream: SolidCraft's shaft spline, a kernel primitive because it computes geometry
// any client could use (docs/layers.md §1). No recursion. Inputs are hostile: a direction that
// has no length, a face of no size, numbers that are not finite give a refusal or a plain
// answer, never a panic.
// Changes: a [`RoundFace`] is made by [`RoundFace::new`], which checks its numbers once (a unit
// axis, a radius above 0, a start below the end, every number finite), so no later call has a
// size or a direction to refuse and none takes a hostile axis; [`angle_zero`] and
// [`start_candidates`] cannot fail. `SeatFrame::inward` is the [`Inward`] enum `scx-bodyq`
// already had (one `SeatFrame` for both crates), `plane` is the exact [`Frame`] (z the axis as
// the world axes orient it, x angle 0). The `LEAST_LENGTH` of 1e-9 that took a short axis for
// none is gone: a direction exists or it does not ([`Vec3::normalized`]). The `back: bool`
// arguments are [`Sense`]; `lies_turned_back` and `turn_tells_sense` are one answer,
// [`turned_sense`], `None` where the turn does not tell. `lies_inward` refuses numbers that are
// not finite where the pin took the box to lie inward. `into_frame` is `scx-bodyq`'s
// `into_seat`; `points_apart` and `Transform` wrappers are the caller's own arithmetic. The
// distance of a point from the axis and a box's reach along a direction are plain sums here
// rather than calls to the kernel's measures.
//! Where a spline sits on a round face of a part, and the measures a caller that cuts it takes
//! of the face and of what it cuts: the frame at the face's free end (angle 0 from the world
//! axes), the face's distances from a point, a point moved out from the axis, how a line or a
//! chord lies to the axis, the angle of a box's middle, and which way a tool lies once it is
//! turned.
//!
//! A round face is plain numbers ([`RoundFace`]): a point on its axis, the axis, the radius,
//! and where the face starts and ends along the axis. The seat ([`SeatFrame`]) is the plane
//! square to the axis at the face's free end, whose normal is the axis as the world axes orient
//! it.

use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::vector3d::{Point3, UnitVec3, Vec3};

// One `SeatFrame` and `Inward` for this crate and for `scx-bodyq`, which reads bodies in them.
pub use scx_num::seat::{Inward, SeatFrame};

use crate::error::{Quantity, TeethError, TeethRefusal, above, refused, within};

/// The least sine of the turn from one tool to its copy that tells the turn's two senses apart
/// by where the copy lies: a turn closer than this to none or to half a turn puts the copy
/// nearly where either sense would.
pub const TELLING_TURN: f64 = 1e-3;

/// A round face of a part as numbers.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct RoundFace {
    axis_point: Point3,
    axis: UnitVec3,
    radius: f64,
    start: f64,
    end: f64,
}

impl RoundFace {
    /// The round face about the line through `axis_point` along `axis` (any length), of
    /// `radius`, between `start` and `end` along the axis measured from `axis_point`.
    ///
    /// # Errors
    /// [`TeethRefusal::NoAxis`] for an axis with no direction; [`TeethRefusal::OutOfRange`] for
    /// a coordinate that is not finite, a `radius` not above 0, or an `end` not above `start`.
    pub fn new(
        axis_point: Point3,
        axis: Vec3,
        radius: f64,
        start: f64,
        end: f64,
    ) -> Result<Self, TeethError> {
        point(axis_point)?;
        let axis = axis.normalized().ok_or(refused(TeethRefusal::NoAxis))?;
        let radius = above(Quantity::Radius, radius, 0.0, f64::MAX)?;
        let start = within(Quantity::Coordinate, start, -f64::MAX, f64::MAX)?;
        let end = within(Quantity::Coordinate, end, -f64::MAX, f64::MAX)?;
        above(Quantity::FaceLength, end - start, 0.0, f64::MAX)?;
        Ok(Self {
            axis_point,
            axis,
            radius,
            start,
            end,
        })
    }

    /// A point on the axis.
    #[must_use]
    pub const fn axis_point(&self) -> Point3 {
        self.axis_point
    }

    /// The axis, as given (not turned to a world side: see [`angle_zero`]).
    #[must_use]
    pub const fn axis(&self) -> UnitVec3 {
        self.axis
    }

    /// The radius.
    #[must_use]
    pub const fn radius(&self) -> f64 {
        self.radius
    }

    /// Where the face starts along the axis, from the axis point.
    #[must_use]
    pub const fn start(&self) -> f64 {
        self.start
    }

    /// Where the face ends along the axis, from the axis point.
    #[must_use]
    pub const fn end(&self) -> f64 {
        self.end
    }

    /// The length of the face along its axis.
    #[must_use]
    pub fn length(&self) -> f64 {
        self.end - self.start
    }

    /// The point of the axis at `along` from the axis point.
    fn on_axis(&self, along: f64) -> Point3 {
        self.axis_point + self.axis * along
    }
}

/// A point whose coordinates are all finite.
fn point(p: Point3) -> Result<Point3, TeethError> {
    for c in [p.x, p.y, p.z] {
        within(Quantity::Coordinate, c, -f64::MAX, f64::MAX)?;
    }
    Ok(p)
}

/// The vector from `from` to `to`.
fn from_to(from: Point3, to: Point3) -> Vec3 {
    to - from
}

/// Angle 0 about an axis and the axis as the world axes orient it: the world axis the axis is
/// closest to decides (Z, then X, then Y on a tie), the axis is turned to point to that world
/// axis's positive side, and the world axis's reference direction (+X for Z, +Y for X, +Z for
/// Y) is projected onto the plane square to it. Returns that direction and the turned axis.
///
/// The projection always has a direction: the axis is at least `1/sqrt 3` along the world axis
/// it was matched to, so the reference direction lies at most `sqrt(2/3)` along it.
///
/// # Errors
/// [`TeethRefusal::NoAxis`] only if that proof were broken by rounding, which no unit axis
/// does.
pub fn angle_zero(axis: UnitVec3) -> Result<(UnitVec3, UnitVec3), TeethError> {
    let (ax, ay, az) = (axis.x.abs(), axis.y.abs(), axis.z.abs());
    let (world, reference) = if az >= ax && az >= ay {
        (Vec3::Z, Vec3::X)
    } else if ax >= ay {
        (Vec3::X, Vec3::Y)
    } else {
        (Vec3::Y, Vec3::Z)
    };
    let turned = if axis.dot(world) < 0.0 { -axis } else { axis };
    let x = (reference - *turned * reference.dot(*turned))
        .normalized()
        .ok_or(refused(TeethRefusal::NoAxis))?;
    Ok((x, turned))
}

/// How far `p` is from the cylinder of the round face: the distance of `p` from the axis line,
/// less the radius, as an absolute value. Not the distance past the face's ends.
#[must_use]
pub fn off_cylinder(face: &RoundFace, p: Point3) -> f64 {
    let d = from_to(face.axis_point, p);
    ((d - *face.axis * d.dot(*face.axis)).length() - face.radius).abs()
}

/// Whether `p` lies nearer along the axis to the face's `start` end than to its `end` (a tie is
/// the start's).
#[must_use]
pub fn nearer_start(face: &RoundFace, p: Point3) -> bool {
    let along = from_to(face.axis_point, p).dot(*face.axis);
    (along - face.start).abs() <= (face.end - along).abs()
}

/// The seat of a spline on `face`: the free end is the end nearest along the axis to `start` (a
/// point on the face the teeth start from), or with none the end nearest `pick`. The face runs
/// on from the free end into the part; the plane at the free end is square to the axis with
/// angle 0 from the world axes ([`angle_zero`]) and its origin on the axis; the pick is brought
/// onto the face's cylinder along its radius (a pick on the axis stays where it is).
///
/// # Errors
/// [`TeethRefusal::OutOfRange`] ([`Quantity::Coordinate`]) for a point that is not finite, or
/// whose brought-onto-the-cylinder place is beyond the doubles.
pub fn seat_frame(
    face: &RoundFace,
    pick: Point3,
    start: Option<Point3>,
) -> Result<SeatFrame, TeethError> {
    point(pick)?;
    if let Some(s) = start {
        point(s)?;
    }
    let at_start = nearer_start(face, start.unwrap_or(pick));
    let end = face.on_axis(if at_start { face.start } else { face.end });
    let (x, normal) = angle_zero(face.axis)?;
    point(end)?;
    let plane = Frame::new(end, *normal, *x).ok_or(refused(TeethRefusal::NoAxis))?;
    // The face runs from the free end along the axis as given when it starts there, against it
    // when it ends there; the plane's normal is that axis or its opposite.
    let into = if at_start { *face.axis } else { -*face.axis };
    let inward = if into.dot(*normal) > 0.0 {
        Inward::Along
    } else {
        Inward::Against
    };
    let off = from_to(face.axis_point, pick);
    let across = off - *face.axis * off.dot(*face.axis);
    let reach = across.length();
    let at = if reach > 0.0 {
        pick + across * (face.radius / reach - 1.0)
    } else {
        pick
    };
    point(at)?;
    Ok(SeatFrame {
        plane,
        inward,
        room: face.length(),
        at,
    })
}

/// What a spline is cut on, which decides which side of the rim its start is looked for.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Cutting {
    /// A shaft: the start lies inside the rim.
    Shaft,
    /// A bore: the start lies outside the rim.
    Bore,
}

/// The points a spline's start is looked for at on `face`: in the plane of the end of the face
/// nearest `pick`, along angle 0, the points half, a quarter and a tenth of the radius off the
/// rim (inside the rim of a shaft, outside the rim of a bore), then the point on the axis.
///
/// # Errors
/// As [`angle_zero`], and for a `pick` that is not finite.
pub fn start_candidates(
    face: &RoundFace,
    pick: Point3,
    cutting: Cutting,
) -> Result<[Point3; 4], TeethError> {
    point(pick)?;
    let end = face.on_axis(if nearer_start(face, pick) {
        face.start
    } else {
        face.end
    });
    let (x, _) = angle_zero(face.axis)?;
    let beside = |share: f64| {
        let out = match cutting {
            Cutting::Shaft => 1.0 - share,
            Cutting::Bore => 1.0 + share,
        };
        end + x * (face.radius * out)
    };
    Ok([beside(0.5), beside(0.25), beside(0.1), end])
}

/// `at` moved `by` straight out from the axis, the line through the plane's origin along its
/// normal; `at` itself where it lies on the axis.
#[must_use]
pub fn moved_out(plane: &Frame, at: Point3, by: f64) -> Point3 {
    let off = from_to(plane.origin(), at);
    let k = *plane.z();
    let across = off - k * off.dot(k);
    let reach = across.length();
    if reach > 0.0 {
        at + across * (by / reach)
    } else {
        at
    }
}

/// How one line lies to an axis.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct AxisGap {
    /// The length of the cross product of the line's direction and the axis: 0 when they are
    /// parallel.
    pub lean: f64,
    /// The distance of the point from the axis line.
    pub off: f64,
}

/// How the line through `point` along `dir` lies to the axis through `axis_point` along `axis`.
#[must_use]
pub fn axis_gap(axis_point: Point3, axis: UnitVec3, point: Point3, dir: Vec3) -> AxisGap {
    AxisGap {
        lean: dir.cross(*axis).length(),
        off: from_to(axis_point, point).cross(*axis).length(),
    }
}

/// A chord against an axis.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct ChordGap {
    /// The length of the chord.
    pub length: f64,
    /// The length of the cross product of the chord with the axis.
    pub lean: f64,
}

/// The chord from `a` to `b` against the direction `axis`.
#[must_use]
pub fn chord_gap(axis: UnitVec3, a: Point3, b: Point3) -> ChordGap {
    let d = from_to(a, b);
    ChordGap {
        length: d.length(),
        lean: d.cross(*axis).length(),
    }
}

/// The angle about the plane's normal, from its x towards its y, of the middle of the box
/// `min`..`max`.
#[must_use]
pub fn centre_angle(plane: &Frame, min: Point3, max: Point3) -> f64 {
    let centre = from_to(plane.origin(), min.midpoint(max));
    fmath::atan2(centre.dot(*plane.y()), centre.dot(*plane.x()))
}

/// The angle a tool made about the middle line at the angle `from` is turned by about the axis
/// to lie about the middle line at `to` (radians): `to - from`, or its opposite where the
/// turns go the other way ([`Sense::Reversed`], as [`turned_sense`] tells).
#[must_use]
pub fn copy_turn(from: f64, to: f64, sense: Sense) -> f64 {
    (to - from) * sense.sign()
}

/// Which sense a copy turned from the middle line at `from` to the one at `to` went, from where
/// the middle of its box `min`..`max` lies ([`centre_angle`] about the plane's normal): the box
/// is nearer, the short way round, to `to` ([`Sense::Forward`]) or to its mirror, `from`
/// turned the other way ([`Sense::Reversed`]). `None` where the turn is so near none or half
/// a turn ([`TELLING_TURN`]) that either sense puts the copy nearly in the same place, or the
/// angles are not numbers.
#[must_use]
pub fn turned_sense(plane: &Frame, min: Point3, max: Point3, from: f64, to: f64) -> Option<Sense> {
    let (sin, _) = fmath::sin_cos(to - from);
    if sin.is_nan() || sin.abs() <= TELLING_TURN {
        return None;
    }
    let lies = centre_angle(plane, min, max);
    let mirror = from - (to - from);
    // Nearer the short way round is a larger cosine of the angle between.
    let (_, to_cos) = fmath::sin_cos(lies - to);
    let (_, mirror_cos) = fmath::sin_cos(lies - mirror);
    Some(if mirror_cos > to_cos {
        Sense::Reversed
    } else {
        Sense::Forward
    })
}

/// The quarter turn that takes a section on the plane into the shaft (radians): a quarter turn
/// towards the plane's normal times the inward side's sign, the other way where a tool turned
/// that way lies outside ([`Sense::Reversed`], as [`lies_inward`] tells).
#[must_use]
pub fn quarter_turn_in(inward: Inward, sense: Sense) -> f64 {
    core::f64::consts::FRAC_PI_2 * inward.sign() * sense.sign()
}

/// Whether the box `min`..`max` of a turned tool lies past the plane into the shaft, along its
/// normal times the inward side: it reaches at least as far that way as it reaches back out,
/// from the plane's origin.
///
/// # Errors
/// [`TeethRefusal::OutOfRange`] ([`Quantity::Coordinate`]) for a corner that is not finite.
pub fn lies_inward(
    plane: &Frame,
    inward: Inward,
    min: Point3,
    max: Point3,
) -> Result<bool, TeethError> {
    point(min)?;
    point(max)?;
    let into = *plane.z() * inward.sign();
    let (lo, hi) = (from_to(plane.origin(), min), from_to(plane.origin(), max));
    let along = |a: f64, b: f64, d: f64| (a * d).min(b * d);
    let beyond = |a: f64, b: f64, d: f64| (a * d).max(b * d);
    let low = along(lo.x, hi.x, into.x) + along(lo.y, hi.y, into.y) + along(lo.z, hi.z, into.z);
    let high = beyond(lo.x, hi.x, into.x) + beyond(lo.y, hi.y, into.y) + beyond(lo.z, hi.z, into.z);
    Ok(high >= -low)
}
