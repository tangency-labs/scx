// Written for solidcorex. Apache-2.0.
//! Where a helix wound on a cylinder or a cone lies: from the round surface, the face's extent
//! along its axis and what is asked of the helix (where it starts and ends, its turns or its
//! pitch, and which way it winds), the frame, height, radii and turns [`helix`](super::helix)
//! takes ([`place_helix`]). The pin's `cad_geom::helix` (#33821), whole.
//!
//! Angles are measured about the surface's axis from a reference direction square to it: the
//! world axis X, Y or Z least aligned with the surface's axis (the first of them on a tie), with
//! its part along the axis taken away ([`angle_reference`]).
//!
//! A helix ends where its end condition says: at an angle, or at a point (its angle and its
//! height along the axis). So the turns the helix makes can only be the whole turns plus the part
//! of a turn from the start angle to the end angle in the direction it winds; a number of turns
//! asked for (or the turns a pitch would give) is a target, and the helix takes the number of
//! turns nearest it that ends at the end angle. [`HelixPlacement`] gives the turns and pitch made.
//!
//! Against the pin: the placement's map is a [`Frame`] (right-handed, `y = z × x`, as the pin's
//! rows are), not a row-vector matrix.

use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, Vec3};

use super::{Helix, HelixError, HelixSpec};

/// The most turns asked for, before the kernel's own bound on the turns of one curve
/// ([`MAX_TURNS`](super::MAX_TURNS)).
pub const MAX_HELIX_TURNS: f64 = 1.0e4;

/// A part of a turn closer than this to a whole turn is a whole turn.
const WHOLE_TURN: f64 = 1.0e-9;

/// A cylinder or a cone: the radius at a point `s` along `axis` from `origin` is
/// `radius_at_origin + slope * s`. A cylinder has slope 0; a cone with its apex at `origin`, its
/// `axis` pointing into it, has radius 0 there and slope `tan(half-angle)`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct RoundSurface {
    /// A point on the axis.
    pub origin: Point3,
    /// The axis, a unit vector.
    pub axis: Vec3,
    /// The radius at `origin`.
    pub radius_at_origin: f64,
    /// How fast the radius grows along `axis`.
    pub slope: f64,
}

impl RoundSurface {
    /// The cylinder of `radius` about the unit `axis` through `origin`.
    #[must_use]
    pub fn cylinder(origin: Point3, axis: Vec3, radius: f64) -> RoundSurface {
        RoundSurface {
            origin,
            axis,
            radius_at_origin: radius,
            slope: 0.0,
        }
    }

    /// The cone with its apex at `apex`, the unit `axis` pointing into it, of `half_angle`
    /// (radians).
    #[must_use]
    pub fn cone(apex: Point3, axis: Vec3, half_angle: f64) -> RoundSurface {
        RoundSurface {
            origin: apex,
            axis,
            radius_at_origin: 0.0,
            slope: fmath::tan(half_angle),
        }
    }

    /// The radius at `s` along the axis from the origin.
    #[must_use]
    pub fn radius_at(&self, s: f64) -> f64 {
        self.radius_at_origin + self.slope * s
    }
}

/// What a helix is given besides where it starts and ends.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum HelixInput {
    /// The turns: the helix runs the face's height (or to the end point), the pitch follows.
    Turns,
    /// The pitch: the helix runs the face's height (or to the end point), the turns follow.
    Pitch,
    /// Both: the height is the turns times the pitch. The end is an angle.
    TurnsAndPitch,
}

/// Where a helix starts or ends.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum HelixEnd {
    /// At an angle about the axis (degrees, from [`angle_reference`]): a start at the face's end
    /// along the axis, an end where the turns or the pitch put it.
    Angle(f64),
    /// At the point on the surface nearest this one along the axis and about it.
    Point(Point3),
}

/// What is asked of a helix on a round face ([`place_helix`]).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HelixAsk {
    /// The face's surface.
    pub surface: RoundSurface,
    /// The face's extent along the axis, `[low, high]`, measured from the surface's origin
    /// ([`axial_extent`]).
    pub extent: [f64; 2],
    /// Which of `turns` and `pitch` are given.
    pub input: HelixInput,
    /// The turns asked for (with [`HelixInput::Turns`] and [`HelixInput::TurnsAndPitch`]).
    pub turns: f64,
    /// The pitch asked for, the rise per turn (with [`HelixInput::Pitch`] and
    /// [`HelixInput::TurnsAndPitch`]).
    pub pitch: f64,
    /// Where it starts.
    pub start: HelixEnd,
    /// Where it ends.
    pub end: HelixEnd,
    /// Clockwise as seen from the start looking along the axis toward the end (a right-hand
    /// helix); otherwise counter-clockwise (a left-hand helix).
    pub clockwise: bool,
}

/// A helix placed: in its own frame it starts at `(radius_start, 0, 0)`, winds about `+z`
/// (anticlockwise seen from `+z` when `right_handed`) and rises `height` over `turns` turns, its
/// radius going linearly to `radius_end`. `frame` takes that frame to the world.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HelixPlacement {
    /// The helix's frame: its origin the point on the axis level with the start, its `x`
    /// toward the start, its `z` the way it rises.
    pub frame: Frame,
    /// The rise from start to end, along the axis, more than 0.
    pub height: f64,
    /// The radius at the start.
    pub radius_start: f64,
    /// The radius at the end.
    pub radius_end: f64,
    /// The turns made.
    pub turns: f64,
    /// The rise per turn made: `height / turns`.
    pub pitch: f64,
    /// Anticlockwise about the frame's `z` as it rises.
    pub right_handed: bool,
    /// The start point.
    pub start: Point3,
    /// The end point.
    pub end: Point3,
}

impl HelixPlacement {
    /// The helix itself ([`helix`](super::helix) in this frame; the pin's `kernel-solidcore`
    /// `helix_curve`). Its interval is the curve's domain.
    ///
    /// # Errors
    ///
    /// Those of [`helix`](super::helix): turns past [`MAX_TURNS`](super::MAX_TURNS) among
    /// them.
    pub fn helix(&self) -> Result<Helix, HelixError> {
        super::helix(
            &self.frame,
            &HelixSpec {
                height: self.height,
                radius_start: self.radius_start,
                radius_end: self.radius_end,
                turns: self.turns,
                right_handed: self.right_handed,
            },
        )
    }
}

/// Why [`place_helix`] places no helix.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum HelixRefusal {
    /// The surface's axis is not a unit vector, or a number is not finite.
    Surface,
    /// The turns are not more than 0 and at most [`MAX_HELIX_TURNS`].
    Turns,
    /// The pitch is not more than 0.
    Pitch,
    /// A start or end point lies on the axis, where it has no angle.
    PointOnAxis,
    /// An angle is not finite.
    Angle,
    /// Turns and pitch fix the height, so the end cannot be a point too.
    EndPointWithTurnsAndPitch,
    /// The start and end are level along the axis: no height.
    NoHeight,
    /// The helix would reach or pass a cone's apex.
    Apex,
    /// Given the pitch and ending at an angle, even the fewest turns that end there rise past
    /// the face's end.
    PitchPastFace,
}

impl core::fmt::Display for HelixRefusal {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        f.write_str(match self {
            Self::Surface => "the face is not a cylinder or a cone the helix can wind on",
            Self::Turns => "the turns must be more than 0 and at most 10000",
            Self::Pitch => "the pitch must be more than 0",
            Self::PointOnAxis => {
                "a start or end point lies on the face's axis, where it has no angle; pick a point on the face"
            }
            Self::Angle => "an angle must be a number of degrees",
            Self::EndPointWithTurnsAndPitch => {
                "turns and pitch fix where the helix ends: end it at an angle, or give only the turns or only the pitch"
            }
            Self::NoHeight => {
                "the helix would have no height: its start and end are level along the face's axis"
            }
            Self::Apex => {
                "the helix would reach the cone's apex: start or end it further from the apex"
            }
            Self::PitchPastFace => {
                "at this pitch the helix would run past the face's end before it reaches the end angle: give a shorter pitch, or end it at a point"
            }
        })
    }
}

impl std::error::Error for HelixRefusal {}

impl HelixRefusal {
    /// The cause's stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Surface => "helix_surface",
            Self::Turns => "helix_turns",
            Self::Pitch => "helix_pitch",
            Self::PointOnAxis => "helix_point_on_axis",
            Self::Angle => "helix_angle",
            Self::EndPointWithTurnsAndPitch => "helix_end_point_with_turns_and_pitch",
            Self::NoHeight => "helix_no_height",
            Self::Apex => "helix_apex",
            Self::PitchPastFace => "helix_pitch_past_face",
        }
    }
}

/// The direction angles about `axis` are measured from: the world axis X, Y or Z least aligned
/// with `axis` (the first of them on a tie), with its part along `axis` taken away, made unit.
/// `None` when `axis` has no length.
#[must_use]
pub fn angle_reference(axis: Vec3) -> Option<Vec3> {
    let k = *axis.normalized()?;
    let mut best = Vec3::X;
    let mut best_dot = f64::INFINITY;
    for e in [Vec3::X, Vec3::Y, Vec3::Z] {
        let d = e.dot(k).abs();
        if d < best_dot {
            best = e;
            best_dot = d;
        }
    }
    (best - k * best.dot(k)).normalized().map(|u| *u)
}

/// The extent along the unit `axis` from `origin` of `points`: the least and the most distance
/// along it. `None` with no points, or a point that is not finite.
#[must_use]
pub fn axial_extent(origin: Point3, axis: Vec3, points: &[Point3]) -> Option<[f64; 2]> {
    let mut out: Option<[f64; 2]> = None;
    for &p in points {
        let s = (p - origin).dot(axis);
        if !s.is_finite() {
            return None;
        }
        out = Some(match out {
            None => [s, s],
            Some([lo, hi]) => [lo.min(s), hi.max(s)],
        });
    }
    out
}

/// The turns nearest `target` (or, `at_most`, the most turns not past it) whose part of a turn is
/// `part` (in `[0, 1)`): a whole number of turns plus `part`. Never fewer than `part`, or one turn
/// when `part` is a whole turn.
fn turns_ending_at(target: f64, part: f64, at_most: bool) -> f64 {
    let part = if part < WHOLE_TURN || part > 1.0 - WHOLE_TURN {
        0.0
    } else {
        part
    };
    let fewest = if part == 0.0 { 1.0 } else { part };
    let whole = if at_most {
        (target - part + WHOLE_TURN).floor()
    } else {
        (target - part).round()
    };
    let turns = whole + part;
    if turns < fewest - WHOLE_TURN {
        fewest
    } else {
        turns
    }
}

/// Where the helix `ask` describes lies ([`HelixPlacement`]): see the module's notes for how the
/// end conditions, the turns and the pitch decide it.
///
/// - The start is at an angle on the face's end along the axis (the low end, or the end further
///   from an end point), or at a point.
/// - It runs along the axis toward the end point, or from a start point toward the face's end
///   further from it, or from the low end toward the high end.
/// - With [`HelixInput::Turns`] the turns are the nearest to those asked that end at the end
///   angle, over the face's height (or to the end point); with [`HelixInput::Pitch`] to the end
///   point, the turns nearest the height over the pitch, and to an angle, the most turns of that
///   pitch that stay on the face (refused when not even the part of a turn to the end angle,
///   or a whole turn back to it, does); with [`HelixInput::TurnsAndPitch`] the turns nearest
///   those asked, the height their product.
///
/// # Errors
///
/// [`HelixRefusal`] for a surface or number that is not finite or not in range, a point on the
/// axis, turns and pitch with an end point, a helix of no height, one that reaches a cone's
/// apex, or a pitch to an end angle that runs past the face.
pub fn place_helix(ask: &HelixAsk) -> Result<HelixPlacement, HelixRefusal> {
    let surface = &ask.surface;
    let finite = |v: [f64; 3]| v.iter().all(|x| x.is_finite());
    let origin = surface.origin;
    if !finite([origin.x, origin.y, origin.z])
        || !finite([surface.axis.x, surface.axis.y, surface.axis.z])
        || !surface.radius_at_origin.is_finite()
        || !surface.slope.is_finite()
    {
        return Err(HelixRefusal::Surface);
    }
    let [lo, hi] = ask.extent;
    if !(lo.is_finite() && hi.is_finite() && lo <= hi) {
        return Err(HelixRefusal::Surface);
    }
    let k = *surface.axis.normalized().ok_or(HelixRefusal::Surface)?;
    let x_ref = angle_reference(k).ok_or(HelixRefusal::Surface)?;
    let y_ref = k.cross(x_ref);
    let wants_turns = matches!(ask.input, HelixInput::Turns | HelixInput::TurnsAndPitch);
    let wants_pitch = matches!(ask.input, HelixInput::Pitch | HelixInput::TurnsAndPitch);
    if wants_turns && !(ask.turns.is_finite() && ask.turns > 0.0 && ask.turns <= MAX_HELIX_TURNS) {
        return Err(HelixRefusal::Turns);
    }
    if wants_pitch && !(ask.pitch.is_finite() && ask.pitch > 0.0) {
        return Err(HelixRefusal::Pitch);
    }
    if ask.input == HelixInput::TurnsAndPitch && matches!(ask.end, HelixEnd::Point(_)) {
        return Err(HelixRefusal::EndPointWithTurnsAndPitch);
    }
    let size = (hi - lo)
        .abs()
        .max(surface.radius_at(lo).abs())
        .max(surface.radius_at(hi).abs())
        .max(1.0);
    // A condition as the direction square to the axis it starts or ends in, and how far along
    // the axis a point puts it.
    let condition = |c: HelixEnd| -> Result<(Vec3, Option<f64>), HelixRefusal> {
        match c {
            HelixEnd::Angle(a) if a.is_finite() => {
                let (sin, cos) = fmath::sin_cos((a % 360.0).to_radians());
                Ok((x_ref * cos + y_ref * sin, None))
            }
            HelixEnd::Angle(_) => Err(HelixRefusal::Angle),
            HelixEnd::Point(p) => {
                if !finite([p.x, p.y, p.z]) {
                    return Err(HelixRefusal::PointOnAxis);
                }
                let v = p - origin;
                let s = v.dot(k);
                let radial = v - k * s;
                if radial.dot(radial).sqrt() <= size * 1e-9 {
                    return Err(HelixRefusal::PointOnAxis);
                }
                Ok((
                    *radial.normalized().ok_or(HelixRefusal::PointOnAxis)?,
                    Some(s),
                ))
            }
        }
    };
    let (start_dir, start_s) = condition(ask.start)?;
    let (end_dir, end_s) = condition(ask.end)?;
    // Where it starts along the axis, and which way it goes.
    let s0 = match (start_s, end_s) {
        (Some(s), _) => s,
        (None, Some(e)) => {
            if (e - lo).abs() >= (e - hi).abs() {
                lo
            } else {
                hi
            }
        }
        (None, None) => lo,
    };
    let far = if (s0 - lo).abs() >= (s0 - hi).abs() {
        lo
    } else {
        hi
    };
    let face_height = (far - s0).abs();
    let up = match end_s {
        Some(e) => e >= s0,
        None => far >= s0,
    };
    let z = if up { k } else { -k };
    let x = start_dir;
    let y = z.cross(x);
    // The part of a turn from the start angle to the end angle, the way it winds.
    let right_handed = ask.clockwise;
    let swept = fmath::atan2(end_dir.dot(y), end_dir.dot(x));
    let swept = if right_handed { swept } else { -swept };
    let part = (swept / core::f64::consts::TAU).rem_euclid(1.0);
    let (turns, height) = match (ask.input, end_s) {
        (HelixInput::Turns, Some(e)) => (turns_ending_at(ask.turns, part, false), (e - s0).abs()),
        (HelixInput::Turns, None) => (turns_ending_at(ask.turns, part, false), face_height),
        (HelixInput::Pitch, Some(e)) => {
            let h = (e - s0).abs();
            (turns_ending_at(h / ask.pitch, part, false), h)
        }
        (HelixInput::Pitch, None) => {
            let t = turns_ending_at(face_height / ask.pitch, part, true);
            let h = t * ask.pitch;
            // The fewest turns (the part of a turn to the end angle, or one turn) may still
            // rise past the face. What is let past is only what is not a real overrun: a
            // billionth of the height (turns that close to whole are whole), and the rounding of
            // the extent. Each end of it is a difference of coordinates dotted with the axis, off
            // by at most about 5 EPSILON of the coordinates' size, 10 for the two ends; 16 is
            // above that.
            let o = Vec3::new(origin.x, origin.y, origin.z);
            let reach = o.dot(o).sqrt() + lo.abs().max(hi.abs()) + size;
            if h > face_height * (1.0 + WHOLE_TURN) + 16.0 * f64::EPSILON * reach {
                return Err(HelixRefusal::PitchPastFace);
            }
            (t, h)
        }
        (HelixInput::TurnsAndPitch, _) => {
            let t = turns_ending_at(ask.turns, part, false);
            (t, t * ask.pitch)
        }
    };
    if !(height.is_finite() && height > size * 1e-9) {
        return Err(HelixRefusal::NoHeight);
    }
    if !(turns.is_finite() && turns > 0.0 && turns <= MAX_HELIX_TURNS + 1.0) {
        return Err(HelixRefusal::Turns);
    }
    let s1 = if up { s0 + height } else { s0 - height };
    let (radius_start, radius_end) = (surface.radius_at(s0), surface.radius_at(s1));
    let tiny = size * 1e-9;
    if !(radius_start > tiny && radius_end > tiny) {
        return Err(HelixRefusal::Apex);
    }
    let centre = origin + k * s0;
    let end_centre = origin + k * s1;
    let frame = Frame::from_axes(centre, x, z).map_err(|_| HelixRefusal::Surface)?;
    Ok(HelixPlacement {
        frame,
        height,
        radius_start,
        radius_end,
        turns,
        pitch: height / turns,
        right_handed,
        start: centre + x * radius_start,
        end: end_centre + end_dir * radius_end,
    })
}

#[cfg(test)]
mod tests;
