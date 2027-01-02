// Written for solidcorex. Apache-2.0.
//! What a dimension draws (PF5075, research 107 slice S9): its lines and arrows on a drawing
//! plane (the dimension half of SolidCraft's `cad_geom::annotation`), and over a model the way it
//! stands off and the grips of its handle on the screen (`cad_geom::dimension`).
//!
//! | SolidCraft | here |
//! |---|---|
//! | `annotation::{Dimension, DimensionStyle, dimension_lines}` | [`DimensionKind`], [`DimensionStyle`], [`dimension_lines`] |
//! | `Orthogonal { level: bool }` | `Orthogonal { along: Axis2 }` |
//! | `dimension::{outward, handle_end, nearest_within}` | the same names |
//! | `dimension::{screen_distance, screen_unit}` | `Point2::distance`, `Vec2::normalized` |
//! | `dimension::behind(tip, toward, back)` | `tip - *toward * back` |

use scx_num::fmath;
use scx_num::vector2d::{Axis2, Point2, UnitVec2, Vec2};
use scx_num::vector3d::{Point3, UnitVec3};

/// A line no longer than this has no length to draw (the pin's).
const EPS: f64 = 1e-9;

/// How far an arrow's barbs stand off its line, each side (degrees).
const BARB: f64 = 30.0;

/// The dimensions [`dimension_lines`] lays out.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum DimensionKind {
    /// Measures along its two points; its line runs beside them, `height` away.
    Aligned {
        /// How far its line is from the points.
        height: f64,
    },
    /// Measures along x or along y; its line runs `height` away from the first point.
    Orthogonal {
        /// How far its line is from the first point.
        height: f64,
        /// The axis it measures along.
        along: Axis2,
    },
    /// A line from the first point, where its arrow is, to the second.
    Leader,
    /// From the second point, on the circle, where its arrow is, out along the radius.
    Radial {
        /// How far it runs out past the circle.
        leader_length: f64,
    },
    /// A cross on the first point, its arms as long as the second point is far.
    Center,
}

/// The sizes a dimension's lines share. One below 0 is 0.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct DimensionStyle {
    /// How long an arrow's barbs are, each 30 degrees off its line (no arrows at 0).
    pub arrow_length: f64,
    /// How far from its point an extension line starts.
    pub extension_offset: f64,
    /// How far past the dimension line an extension line runs.
    pub extension_height: f64,
    /// Whether the arrows point in at each other rather than out at the extension lines.
    pub inward: bool,
}

/// An arrow with its tip at `tip`, its barbs `length` long back along `back`.
fn arrow(tip: Point2, back: UnitVec2, length: f64) -> impl Iterator<Item = Vec<Point2>> {
    let (sin, cos) = fmath::sincosd(BARB);
    let barbs = [sin, -sin].map(|s| vec![tip + (*back * cos + *back.perp() * s) * length, tip]);
    barbs.into_iter().filter(move |_| length > 0.0)
}

/// `axis`, the way from `from` to `to` along it (`axis` itself where they are level).
fn along_axis(axis: Axis2, from: Point2, to: Point2) -> UnitVec2 {
    let (unit, step) = match axis {
        Axis2::X => (UnitVec2::X, to.x - from.x),
        Axis2::Y => (UnitVec2::Y, to.y - from.y),
    };
    if step < 0.0 { -unit } else { unit }
}

/// The lines of a dimension from `p0` to `p1`, each a polyline: an aligned or orthogonal one's
/// two extension lines, its dimension line and its arrows; any other's line or lines, then its
/// arrow.
///
/// An aligned or orthogonal dimension's line lies on the side of its points its `text` is on.
/// With none, a positive `height` lies along the way it measures turned a quarter from x towards
/// y: to the right of the way from `p0` to `p1` as seen on a plane whose y runs down, to its left
/// on one whose y runs up. Lines of no length or not finite are left out.
///
/// `None` for an aligned or radial dimension whose two points are one: it has no direction.
#[must_use]
pub fn dimension_lines(
    kind: DimensionKind,
    p0: Point2,
    p1: Point2,
    style: DimensionStyle,
    text: Option<Point2>,
) -> Option<Vec<Vec<Point2>>> {
    let barb = style.arrow_length.max(0.0);
    let mut lines: Vec<Vec<Point2>> = Vec::new();
    match kind {
        DimensionKind::Aligned { height } => {
            let along = (p1 - p0).normalized()?;
            measured(&mut lines, [p0, p1], along, height, style, text);
        }
        DimensionKind::Orthogonal { height, along } => {
            let along = along_axis(along, p0, p1);
            measured(&mut lines, [p0, p1], along, height, style, text);
        }
        DimensionKind::Leader => {
            lines.push(vec![p0, p1]);
            if let Some(back) = (p1 - p0).normalized() {
                lines.extend(arrow(p0, back, barb));
            }
        }
        DimensionKind::Radial { leader_length } => {
            let out = (p1 - p0).normalized()?;
            lines.push(vec![p1, p1 + *out * leader_length.max(0.0)]);
            lines.extend(arrow(p1, out, barb));
        }
        DimensionKind::Center => {
            let arm = p1 - p0;
            lines.push(vec![p0 - arm, p0 + arm]);
            lines.push(vec![p0 - arm.perp(), p0 + arm.perp()]);
        }
    }
    lines.retain(|line| {
        let steps = line.iter().zip(line.iter().skip(1));
        line.iter().all(|p| p.is_finite()) && steps.into_iter().any(|(a, b)| a.distance(*b) > EPS)
    });
    Some(lines)
}

/// The lines of a dimension that measures `along` from the first of `points` to the second.
fn measured(
    lines: &mut Vec<Vec<Point2>>,
    points: [Point2; 2],
    along: UnitVec2,
    height: f64,
    style: DimensionStyle,
    text: Option<Point2>,
) {
    let [p0, p1] = points;
    // Where the dimension line, `by` from the first point, meets the two extension lines.
    let crossed = |by: f64| {
        let across = *along.perp();
        [p0 + across * by, p1 + across * (by - (p1 - p0).dot(across))]
    };
    // The text's side of the points, where it is on one: text level with them, to the roundoff of
    // the coordinates, leaves the line on the side its height says.
    let other_side = text.is_some_and(|text| {
        let off = (text - p0).dot(*along.perp());
        let round_off = 8.0 * f64::EPSILON * (text.to_vec().length() + p0.to_vec().length());
        off.abs() > round_off && (off < 0.0) != (height < 0.0)
    });
    let ends = crossed(if other_side { -height } else { height });
    let (offset, beyond) = (
        style.extension_offset.max(0.0),
        style.extension_height.max(0.0),
    );
    for (point, end) in points.into_iter().zip(ends) {
        if let Some(way) = (end - point).normalized() {
            // An offset past the dimension line leaves only the part beyond it.
            let start = if end.distance(point) > offset {
                point + *way * offset
            } else {
                end
            };
            lines.push(vec![start, end + *way * beyond]);
        }
    }
    let [a, b] = ends;
    lines.push(vec![a, b]);
    if let Some(way) = (b - a).normalized() {
        let back = if style.inward { -way } else { way };
        let barb = style.arrow_length.max(0.0);
        lines.extend(arrow(a, back, barb));
        lines.extend(arrow(b, -back, barb));
    }
}

/// The way from `inner` out to `outer` across the plane with `normal`: the way a dimension's line
/// stands off a profile. `None` where the two are one point across that plane, to the roundoff of
/// their coordinates.
#[must_use]
pub fn outward(inner: Point3, outer: Point3, normal: UnitVec3) -> Option<UnitVec3> {
    let out = outer - inner;
    let across = out - *normal * out.dot(*normal);
    // The normal is a unit to an epsilon and each point is held to one of its own size.
    let round_off = 8.0 * f64::EPSILON * (inner.to_vec().length() + outer.to_vec().length());
    if across.length() <= round_off {
        return None;
    }
    across.normalized()
}

/// Where a dimension's handle ends on the screen: at `end`, or, where that is nearer to `start`
/// than `least`, that far from it along `toward`, so a short dimension has a handle to grab.
#[must_use]
pub fn handle_end(start: Point2, end: Point2, toward: UnitVec2, least: f64) -> Point2 {
    if start.distance(end) >= least {
        end
    } else {
        start + *toward * least
    }
}

/// Which of `points` is nearest `at` and within `radius` of it (the first of points as near).
#[must_use]
pub fn nearest_within(
    points: impl IntoIterator<Item = Point2>,
    at: Point2,
    radius: f64,
) -> Option<usize> {
    points
        .into_iter()
        .map(|p| p.distance(at))
        .enumerate()
        .filter(|(_, d)| *d <= radius)
        .min_by(|(_, a), (_, b)| a.total_cmp(b))
        .map(|(i, _)| i)
}

/// The line through `at` straight out from `centre`, `half` either side of `at`, and the angle
/// `at` stands at about `centre` (radians from x, in `(-pi, pi]`): a centre mark's stroke
/// through a hole on a pitch circle (`cad_geom::circle_points::radial_through`). `None` where
/// `at` is on the centre or a number is not finite.
#[must_use]
pub fn radial_through(centre: Point2, at: Point2, half: f64) -> Option<([Point2; 2], f64)> {
    let out = (at - centre).normalized()?;
    let reach = *out * half;
    let ends = [at - reach, at + reach];
    ends.iter()
        .all(|p| p.is_finite())
        .then(|| (ends, out.angle()))
}

/// How far a pointer that went `by` takes the end of the stroke from `from` to `end` along the
/// stroke: nothing for a move across it, less than 0 for one back towards `from`
/// (`cad_geom::circle_points::along`). `None` for a stroke of no length or a number not finite.
#[must_use]
pub fn along(from: Point2, end: Point2, by: Vec2) -> Option<f64> {
    let way = (end - from).normalized()?;
    by.is_finite().then(|| by.dot(*way))
}

/// The end of the stroke from `from` to `end` moved `by` along the stroke, back towards `from`
/// where below 0 (`cad_geom::circle_points::moved_along`). `None` as [`along`].
#[must_use]
pub fn moved_along(from: Point2, end: Point2, by: f64) -> Option<Point2> {
    let way = (end - from).normalized()?;
    by.is_finite().then(|| end + *way * by)
}
