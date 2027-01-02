// Written for solidcorex. Apache-2.0.
// After solidcore at 08ddd4cd09: `solidcore-sweep/src/sweep/loft_sections/handles.rs`
// (`outline_lengths`, `outline_point`, `outline_place`, `EndArrowsGiven`, `EndArrows`,
// `end_arrows`, `arrow_angle`, and its two tests) and `solidcore-ops/src/sweep.rs`
// (`loft_outline_lengths`, `loft_outline_place`, `loft_end_arrows`, `loft_arrow_angle`).
// Upstream record (verbatim from the first): The geometry an application's loft handles are
// drawn and dragged with: a section's outline as a polyline measured along its length, a
// point's place along it, the directions an end's arrows stand in, and the angle a pointer
// turns the angle arrow to.
// Changes: points and directions are scx's `Point3`, `Vec3` and `UnitVec3` instead of plain
// arrays; the arrows' directions are unit vectors by type.
//! The geometry an application's loft handles are drawn and dragged with (task `PF123`): a
//! section's outline as a polyline measured along its length ([`outline_lengths`]), a point's
//! place along it ([`outline_place`]), the directions an end's arrows stand in
//! ([`end_arrows`]), and the angle a pointer turns the angle arrow to ([`arrow_angle`]).
//!
//! The arrows stand on an end's [`EndFrame`](super::EndFrame) where the loft gives one, and on
//! the outline alone where it does not.

use scx_num::fmath;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};

/// How far an outline's ends may be apart, relative to its length, for it to close.
const CLOSES: f64 = 1e-6;
/// The share of an outline's length either side of a point its direction there is read over.
const TANGENT_SPAN: f64 = 0.001;
/// A pointer's ray at a smaller cosine than this to the arrows' plane's normal turns nothing:
/// the meeting point would magnify its smallest move.
const RAY_GRAZES: f64 = 0.05;

/// The length along the polyline `points` at each of its points, from 0 at the first, and
/// whether it closes: more than two points, the last within a millionth of the whole length of
/// the first.
#[must_use]
pub fn outline_lengths(points: &[Point3]) -> (Vec<f64>, bool) {
    let mut lengths = Vec::with_capacity(points.len());
    let mut sum = 0.0;
    let mut last: Option<Point3> = None;
    for &p in points {
        if let Some(q) = last {
            sum += p.distance(q);
        }
        lengths.push(sum);
        last = Some(p);
    }
    let ends_meet = match (points.first(), points.last()) {
        (Some(a), Some(b)) => a.distance(*b) <= sum * CLOSES,
        _ => false,
    };
    (lengths, points.len() > 2 && ends_meet)
}

/// The point at the place `s` along the polyline `points` (`lengths` as [`outline_lengths`]
/// gives them), `s` held to the polyline's ends. `None` for fewer than two points or a place or
/// length that is not a number.
fn outline_point(points: &[Point3], lengths: &[f64], s: f64) -> Option<Point3> {
    let n = lengths.len().min(points.len());
    let total = *lengths.last()?;
    if n < 2 || total < 0.0 || !total.is_finite() || !s.is_finite() {
        return None;
    }
    // (max and min, not clamp: they never panic)
    let s = s.max(0.0).min(total);
    let i = lengths
        .partition_point(|l| *l <= s)
        .saturating_sub(1)
        .min(n - 2);
    let (a, b) = (*lengths.get(i)?, *lengths.get(i + 1)?);
    let t = if b > a {
        ((s - a) / (b - a)).clamp(0.0, 1.0)
    } else {
        0.0
    };
    let (pa, pb) = (*points.get(i)?, *points.get(i + 1)?);
    Some(pa + (pb - pa) * t)
}

/// The place along the polyline `points` (its length from the first point; `lengths` as
/// [`outline_lengths`] gives them) of its point nearest `point`: 0 for fewer than two points.
#[must_use]
pub fn outline_place(points: &[Point3], lengths: &[f64], point: Point3) -> f64 {
    let mut best = (f64::INFINITY, 0.0);
    for (w, l) in points.windows(2).zip(lengths) {
        let &[a, b] = w else { continue };
        let (near, t) = scx_num::line::nearest_on_segment(point, a, b);
        let d = near.distance(point);
        if d < best.0 {
            best = (d, l + a.distance(b) * t);
        }
    }
    best.1
}

/// What an end's arrows are drawn from ([`end_arrows`]).
#[derive(Debug, Clone, Default)]
pub struct EndArrowsGiven {
    /// The arrows' foot, on the section.
    pub foot: Point3,
    /// The other end's foot.
    pub other: Option<Point3>,
    /// The direction the loft leaves the section in there, into the loft
    /// ([`EndFrame::leaving`](super::EndFrame::leaving)).
    pub leaving: Option<Vec3>,
    /// The section plane's normal.
    pub normal: Option<Vec3>,
    /// The section's tangent at the foot.
    pub tangent: Option<Vec3>,
    /// The section's outward normal in its plane at the foot.
    pub outward: Option<Vec3>,
    /// The section's outline as a polyline.
    pub outline: Vec<Point3>,
    /// The outline's [`outline_lengths`].
    pub lengths: Vec<f64>,
}

/// The directions an end's arrows stand in ([`end_arrows`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct EndArrows {
    /// The direction the strength arrow stands in at angle 0.
    pub direction: UnitVec3,
    /// The direction square to `direction` that a positive angle turns it towards; `None`
    /// where none can be found.
    pub side: Option<UnitVec3>,
}

/// The directions of an end's arrows from what is `given`:
/// - `direction`: the loft's leaving direction, else the section plane's normal (else the
///   outline's own normal, whichever way round it runs) turned towards the other end's foot;
/// - `side`: the section's tangent (else the outline's direction at the foot) crossed with
///   `direction`, on the side of the outward normal; without a tangent, the outward normal made
///   square to `direction`; without an outward normal, the side away from the outline's middle.
///
/// `None` where no direction can be found.
#[must_use]
pub fn end_arrows(given: &EndArrowsGiven) -> Option<EndArrows> {
    let unit = |v: Vec3| v.normalized();
    let outline = &given.outline;
    #[allow(clippy::cast_precision_loss)] // a count of polyline points
    let share = 1.0 / outline.len().max(1) as f64;
    let centre = Point3::ORIGIN + outline.iter().fold(Vec3::ZERO, |s, p| s + p.to_vec()) * share;
    let turn = outline.windows(2).fold(Vec3::ZERO, |s, w| match w {
        &[a, b] => s + (a - centre).cross(b - centre),
        _ => s,
    });
    let towards_other = |n: UnitVec3| {
        if given.other.is_some_and(|o| (o - given.foot).dot(*n) < 0.0) {
            -n
        } else {
            n
        }
    };
    let direction = match (given.leaving.and_then(unit), given.normal) {
        (Some(l), _) => l,
        (None, Some(n)) => towards_other(unit(n)?),
        (None, None) if !outline.is_empty() => towards_other(unit(turn)?),
        (None, None) => return None,
    };
    let tangent = given.tangent.and_then(unit).or_else(|| {
        let (points, lengths) = (outline.as_slice(), given.lengths.as_slice());
        let s = outline_place(points, lengths, given.foot);
        let span = lengths.last().copied().unwrap_or(0.0) * TANGENT_SPAN;
        unit(outline_point(points, lengths, s + span)? - outline_point(points, lengths, s - span)?)
    });
    let outward = given.outward.and_then(unit);
    let side = match (tangent.and_then(|t| unit(t.cross(*direction))), outward) {
        (Some(s), Some(out)) => Some(if s.dot(*out) < 0.0 { -s } else { s }),
        (None, Some(out)) => unit(*out - *direction * out.dot(*direction)),
        (Some(s), None) => {
            let inward = !outline.is_empty() && (given.foot - centre).dot(*s) < 0.0;
            Some(if inward { -s } else { s })
        }
        (None, None) => None,
    };
    Some(EndArrows { direction, side })
}

/// The angle (degrees) a pointer turns an end's angle arrow to: where the pointer's ray (from
/// `origin` along the unit `ray`) meets the plane through `foot` spanned by the arrows'
/// `direction` and `side` ([`EndArrows`]), as the angle from `side` towards `-direction`, the
/// way the angle arrow turns when the strength arrow turns from `direction` towards `side`.
/// `None` where the ray runs nearly in that plane (within [`RAY_GRAZES`] of it as a cosine),
/// where the meeting point magnifies the pointer's smallest move.
#[must_use]
pub fn arrow_angle(
    origin: Point3,
    ray: Vec3,
    foot: Point3,
    direction: Vec3,
    side: Vec3,
) -> Option<f64> {
    let m = direction.cross(side);
    let den = ray.dot(m);
    if den.is_nan() || den.abs() <= RAY_GRAZES {
        return None;
    }
    let q = origin + ray * ((foot - origin).dot(m) / den) - foot;
    let angle = fmath::atan2(-q.dot(direction), q.dot(side)).to_degrees();
    angle.is_finite().then_some(angle)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn p(x: f64, y: f64, z: f64) -> Point3 {
        Point3::new(x, y, z)
    }

    /// A square's outline measures its sides and closes; a point beside a side is placed at its
    /// foot on that side (the pin's
    /// `a_square_outline_is_measured_and_a_point_placed_on_it`).
    #[test]
    fn a_square_outline_is_measured_and_a_point_placed_on_it() {
        let square = [
            p(0.0, 0.0, 0.0),
            p(2.0, 0.0, 0.0),
            p(2.0, 2.0, 0.0),
            p(0.0, 2.0, 0.0),
            p(0.0, 0.0, 0.0),
        ];
        let (lengths, closed) = outline_lengths(&square);
        assert_eq!(lengths, vec![0.0, 2.0, 4.0, 6.0, 8.0]);
        assert!(closed);
        let place = outline_place(&square, &lengths, p(2.5, 1.5, 0.3));
        assert!((place - 3.5).abs() < 1e-12, "{place}");
        let open = square.get(..3).unwrap_or_default();
        let (lengths, closes) = outline_lengths(open);
        assert_eq!(lengths, vec![0.0, 2.0, 4.0]);
        assert!(!closes);
    }

    /// With no frame from the loft, the arrows stand along the outline's normal turned towards
    /// the other end and turn towards the outside of the section; the pointer's angle is 0 on
    /// the side direction and -90 degrees up the strength arrow (the pin's
    /// `arrows_without_a_frame_stand_on_the_section_and_turn_outward`).
    #[test]
    fn arrows_without_a_frame_stand_on_the_section_and_turn_outward() {
        let square = vec![
            p(-1.0, -1.0, 0.0),
            p(1.0, -1.0, 0.0),
            p(1.0, 1.0, 0.0),
            p(-1.0, 1.0, 0.0),
            p(-1.0, -1.0, 0.0),
        ];
        let (lengths, _) = outline_lengths(&square);
        let given = EndArrowsGiven {
            foot: p(0.0, -1.0, 0.0),
            other: Some(p(0.0, 0.0, -5.0)),
            outline: square,
            lengths,
            ..EndArrowsGiven::default()
        };
        let arrows = end_arrows(&given).expect("arrows");
        assert_eq!(arrows.direction.as_vec(), Vec3::new(0.0, 0.0, -1.0));
        let side = arrows.side.expect("side").as_vec();
        assert!(
            (side - Vec3::new(0.0, -1.0, 0.0)).length() < 1e-12,
            "{side:?}"
        );
        let looking = Vec3::new(1.0, 0.0, 0.0);
        let at = |q: Point3| {
            arrow_angle(
                q - looking * 10.0,
                looking,
                given.foot,
                arrows.direction.as_vec(),
                side,
            )
        };
        assert!(at(p(0.0, -2.0, 0.0)).expect("on the side").abs() < 1e-9);
        assert!((at(p(0.0, -1.0, -1.0)).expect("up the arrow") + 90.0).abs() < 1e-9);
        let along = arrow_angle(
            Point3::ORIGIN,
            Vec3::new(0.0, 1.0, 0.0),
            given.foot,
            arrows.direction.as_vec(),
            side,
        );
        assert_eq!(along, None);
    }
}
