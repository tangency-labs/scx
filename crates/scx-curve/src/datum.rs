// Written for solidcorex. Apache-2.0.
// Ported from solidcore `solidcore/crates/solidcore-kernel/src/geom/datum/curve.rs` (pin
// 08ddd4cd09, #23716), which has no upstream.
// Changes: the curve is scx's [`Curve`] over an extent (the pin's record label and its
// parameter interval); a line's ends are its points at the extent's ends. The length
// brackets are `Curve::length_bracket` taken as they stand and the parameter at a length is
// `Curve::parameter_at_length` (the pin's `length_reached` and
// `find_parameter_at_arc_length_within`). A point whose bound its rounding floors leave wider
// than the tolerance refuses with that floor (`LengthBelowFloor`), as the pin. Refusals are
// `scx_algo::geom::datum::DatumError`. The pin's `straight` is `Curve::line_within`, the one
// line test of a curve: its band is about the line through the curve's ends over the extent
// (the pin's first and last control points, the same for a clamped curve over its knots), and
// it also asks the control points to run along it one way, so a NURBS curve that doubles
// back on its line is refused where the pin took it.
//! A curve's line or circle, certified within the linear tolerance, and the point a fraction
//! of the way along it (or along a chain of curves) by arc length: the curve half of the
//! datum constructions (`scx_algo::geom::datum`).
//!
//! | Rust | solidcore (`geom::datum::curve`) |
//! |---|---|
//! | [`line_of`] (by `Curve::line_within`) | `line_of`, `straight`, `finite`, `euclidean` |
//! | [`circle_of`], [`CircleDatum`] | `circle_of`, `circle_on`, `datum::Circle` |
//! | [`beside`], [`Beside`] | `beside`, `Beside` (#37372) |
//! | [`point_at_fraction`], [`Along`] | `point_at_fraction`, `point_within`, `along_by_arc_length`, `Along` |
//! | [`point_at_fraction_of_chain`] | `point_at_fraction_of_chain`, `end_point` |

use scx_algo::geom::datum::{DatumError, Line, Result, Tolerances, unit_or_no_direction};
use scx_num::certified::gamma;
use scx_num::extent1d::Extent1d;
use scx_num::frame::Sense;
use scx_num::vector3d::{Point3, UnitVec3};
use scx_nurbs::Approach;
use scx_nurbs::arc_length::{ArcLengthError, AtLength};

use crate::{Curve, CurveError};

/// The rounding operations of the closed forms: a line's point is one multiply-add per
/// coordinate, a circle's a sum of products and the angle's sine and cosine. Each is bounded
/// by [`gamma`] of its count of rounded operations (the pin's constants).
const LINE_ROUNDED_OPS: usize = 6;
const CIRCLE_ROUNDED_OPS: usize = 10;

/// The share of the linear tolerance the whole curve's length bracket may be wide: its middle
/// is the target, so a fraction of its half-width, at most `tol / (2 LENGTH_SHARES)`, is added
/// to the bound (the pin's constant).
const LENGTH_SHARES: f64 = 4.0;

/// The share of the linear tolerance the enclosure of the parameter may use; the rest is the
/// target's slack ([`LENGTH_SHARES`]) and the evaluation's rounding (the pin's constant).
const SOLVE_SHARE: f64 = 2.0;

/// A circle: its centre, the unit normal of its plane (the curve runs counter-clockwise about
/// it) and its radius.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CircleDatum {
    /// The centre.
    pub centre: Point3,
    /// The unit normal of the circle's plane.
    pub axis: UnitVec3,
    /// The radius.
    pub radius: f64,
}

/// The point a fraction of the way along a curve, with its unit tangent in the direction of
/// travel, and how far along the curve the point may lie from the exact one.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Along {
    /// The point.
    pub point: Point3,
    /// The unit tangent there, in the direction of travel.
    pub tangent: UnitVec3,
    /// Bounds how far along the curve the point may be from the exact one. A line or a
    /// circle is exact to its rounding; any other curve's is enclosed within the linear
    /// tolerance from its length brackets ([`point_at_fraction`]).
    pub bound: f64,
}

/// The line of a curve over `over`, certified within the linear tolerance by
/// [`Curve::line_within`], the one line test of a curve.
///
/// - A line is its line, from its point at `over`'s start.
/// - A NURBS curve is its line when every control point lies within `tol.linear` of the line
///   through its ends over `over` and they run along it one way: by the convex hull property
///   (Piegl and Tiller, *The NURBS Book*, §2.2 and §4.2) the curve lies within that band.
///   Where the whole curve's points fail and `over` is narrower than its domain, the piece
///   over `over` is read the same way.
/// - Every other kind (a circle, an ellipse, a parabola, a hyperbola) is refused as not
///   straight.
///
/// # Errors
///
/// [`DatumError::NoDirection`] for a line whose points at the ends of `over` are within
/// `tol.linear`, [`DatumError::NotStraight`] for a NURBS curve whose ends are, or that is not
/// straight as above; [`DatumError::NotFinite`] for an end not finite.
pub fn line_of(c: &Curve, over: Extent1d, tol: &Tolerances) -> Result<Line> {
    let short = match c {
        Curve::Line(_) => DatumError::NoDirection,
        Curve::Nurbs(_) => DatumError::NotStraight,
        _ => return Err(DatumError::NotStraight),
    };
    let linear = tol.linear.mm();
    let (a, b) = ends(c, over)?;
    if (b - a).length() <= linear {
        return Err(short);
    }
    let (origin, direction) = c
        .line_within(over, linear)
        .or_else(|| piece_over(c, over)?.line_within(over, linear))
        .ok_or(DatumError::NotStraight)?;
    Ok(Line {
        origin,
        direction: unit_or_no_direction(direction)?,
    })
}

/// A NURBS curve's piece over `over` (on the same parameter), where `over` is narrower than
/// its domain: an edge on part of a longer curve (a loft's side on its whole profile,
/// PF4739) is read by the piece's own control points. `None` otherwise.
/// perf: one trim, only where the whole curve's points are not straight; not measured.
fn piece_over(c: &Curve, over: Extent1d) -> Option<Curve> {
    let Curve::Nurbs(n) = c else { return None };
    let domain = n.domain();
    if over.min() <= domain.min() && over.max() >= domain.max() {
        return None;
    }
    Some(Curve::Nurbs(std::sync::Arc::new(n.trimmed(over).ok()?)))
}

/// The circle of a curve: a circle is its circle, exact (its frame's origin, its axis turned
/// by its sense, and its radius).
///
/// # Errors
///
/// [`DatumError::NotCircular`] for every other kind: no certificate that a free-form or
/// ellipse curve is a circle is built, so none is claimed.
pub fn circle_of(c: &Curve) -> Result<CircleDatum> {
    match c {
        Curve::Circle(circle) => {
            let z = circle.frame().z();
            Ok(CircleDatum {
                centre: circle.frame().origin(),
                axis: match circle.sense() {
                    Sense::Forward => z,
                    Sense::Reversed => -z,
                },
                radius: circle.radius().mm(),
            })
        }
        _ => Err(DatumError::NotCircular),
    }
}

/// How a line or a circle, continued past the ends of the piece of it an edge is, runs beside a
/// point ([`beside`]).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Beside {
    /// The unit tangent of the whole line or circle at its point nearest the point.
    pub tangent: UnitVec3,
    /// How far the point is from the whole line or circle.
    pub across: f64,
    /// How far past the end of the piece the point lies: `sqrt(nearest^2 - across^2)`. For a line
    /// that is the length past the end; past the end of an arc it is a score of distance, neither
    /// the arc's length nor its chord. 0 beside the piece itself, to the root of the rounding of
    /// `nearest` squared.
    pub past: f64,
}

/// How the line or the circle `c` is over `over` runs beside `p`, taken whole: past the ends of
/// the piece over `over`, which lies `nearest` from `p`. A line is [`line_of`]'s and a circle
/// [`circle_of`]'s. `past` is the leg, beside `across`, of the right triangle whose hypotenuse is
/// `nearest` ([`Beside::past`]).
///
/// `None` for a curve that is neither, and for `p` within `tol.linear` of a circle's axis, where
/// every point of the circle is as near and no tangent is meant.
///
/// # Errors
///
/// [`DatumError::NotFinite`] for a number not finite; those of [`line_of`] but for the refusals
/// that say the curve is no line.
pub fn beside(
    c: &Curve,
    over: Extent1d,
    p: Point3,
    nearest: f64,
    tol: &Tolerances,
) -> Result<Option<Beside>> {
    if !p.is_finite() || !nearest.is_finite() {
        return Err(DatumError::NotFinite);
    }
    let past = |across: f64| ((nearest - across) * (nearest + across)).max(0.0).sqrt();
    match line_of(c, over, tol) {
        Ok(line) => {
            let across = (p - line.origin).cross(line.direction.as_vec()).length();
            return Ok(Some(Beside {
                tangent: line.direction,
                across,
                past: past(across),
            }));
        }
        Err(DatumError::NotStraight | DatumError::NoDirection) => {}
        Err(e) => return Err(e),
    }
    let Ok(circle) = circle_of(c) else {
        return Ok(None);
    };
    let axis = circle.axis.as_vec();
    let from_centre = p - circle.centre;
    let out = from_centre - axis * from_centre.dot(axis);
    if out.length() <= tol.linear.mm() {
        return Ok(None);
    }
    let out = unit_or_no_direction(out)?.as_vec();
    let across = p.distance(circle.centre + out * circle.radius);
    Ok(Some(Beside {
        tangent: unit_or_no_direction(axis.cross(out))?,
        across,
        past: past(across),
    }))
}

/// The curve's points at the two ends of `over`.
fn ends(c: &Curve, over: Extent1d) -> Result<(Point3, Point3)> {
    let (a, b) = (c.point(over.min()), c.point(over.max()));
    if a.is_finite() && b.is_finite() {
        Ok((a, b))
    } else {
        Err(DatumError::NotFinite)
    }
}

/// Checks a fraction: [`DatumError::NotFinite`] for NaN, [`DatumError::PastEnd`] outside
/// `[0, 1]`.
fn check_fraction(fraction: f64) -> Result<()> {
    if fraction.is_nan() {
        return Err(DatumError::NotFinite);
    }
    if !(0.0..=1.0).contains(&fraction) {
        return Err(DatumError::PastEnd { fraction });
    }
    Ok(())
}

/// Checks an extent: finite and of positive length.
fn check_extent(over: Extent1d) -> Result<()> {
    if over.min().is_finite() && over.max().is_finite() && over.min() < over.max() {
        Ok(())
    } else {
        Err(DatumError::NotFinite)
    }
}

/// The point a fraction of the way along a curve over `over`, by arc length from `over`'s
/// start, with its unit tangent in the direction of travel.
///
/// - A line: the point at `t = lo + fraction (hi - lo)`, exact to its rounding (`bound` is
///   `gamma(6)` of the ends' magnitudes).
/// - A circle: the point at the angle `lo + fraction (hi - lo)`, exact to its rounding
///   (`bound` is `gamma(10)` of the centre's magnitude and the radius).
/// - Every other kind is enclosed from the certified length brackets of its NURBS form. With
///   the budget `a = tol.linear`: the whole length is bracketed to `a / 4`, the target is
///   `fraction` of the bracket's middle (within `fraction` of its half-width of `fraction` of
///   the exact length), and [`Curve::parameter_at_length`] encloses the parameter of that
///   length to `a / 2`. `bound` is the enclosure's bound plus that half-width share: the arc
///   of the curve the exact point may lie on, below `a` or the call refuses.
///
/// # Errors
///
/// - [`DatumError::PastEnd`] for a fraction outside `[0, 1]`;
/// - [`DatumError::LengthBelowFloor`] when the bound, from the length brackets and the
///   parameter's enclosure as narrow as their rounding lets them be, passes the tolerance;
///   [`DatumError::LengthNotEnclosed`] when the parameter's enclosure fails outright;
/// - [`DatumError::ArcLengthNotSolved`] when no parameter is enclosed within the tolerance
///   (the parameters are too coarse) or the curve cannot be measured;
/// - [`DatumError::NotFinite`] for a fraction that is NaN or an extent not finite and
///   increasing;
/// - [`DatumError::NoDirection`] for a curve of length within `tol.linear`.
pub fn point_at_fraction(
    c: &Curve,
    over: Extent1d,
    fraction: f64,
    tol: &Tolerances,
) -> Result<Along> {
    point_within(c, over, fraction, tol.linear.mm(), tol)
}

/// [`point_at_fraction`] with the bound held within `budget`, the degeneracies decided by
/// `tol` (a chain asks a piece for what its other terms leave of `tol.linear`).
fn point_within(
    c: &Curve,
    over: Extent1d,
    fraction: f64,
    budget: f64,
    tol: &Tolerances,
) -> Result<Along> {
    check_fraction(fraction)?;
    check_extent(over)?;
    let along = over.min() + fraction * (over.max() - over.min());
    match c {
        Curve::Line(l) => {
            let (a, b) = ends(c, over)?;
            if (b - a).length() <= tol.linear.mm() {
                return Err(DatumError::NoDirection);
            }
            Ok(Along {
                point: l.point(along),
                tangent: unit_or_no_direction(l.direction())?,
                bound: gamma(LINE_ROUNDED_OPS) * (a.max_dimension() + b.max_dimension()),
            })
        }
        Curve::Circle(circle) => {
            let jet = circle.jet::<1>(along, Approach::Above);
            Ok(Along {
                point: jet.point,
                tangent: unit_or_no_direction(jet.d[0])?,
                bound: gamma(CIRCLE_ROUNDED_OPS)
                    * (circle.frame().origin().to_vec().max_dimension() + circle.radius().mm()),
            })
        }
        _ => along_by_arc_length(c, over, fraction, budget, tol),
    }
}

/// The length bracket `(lo, hi)` of `c` over `over`, asked `width`: taken as it stands, as
/// the pin's `length_reached`. A bracket its rounding (or the piece cap) leaves wider is still
/// certified; the callers judge their bound against the tolerance, and refuse with that
/// floor only where what the brackets prove is wider than it.
fn bracket(c: &Curve, over: Extent1d, width: f64) -> Result<(f64, f64)> {
    let b = c.length_bracket(over, width).map_err(datum_of)?;
    Ok((b.lower, b.upper))
}

/// A curve cause as a datum refusal: a curve not finite as [`DatumError::NotFinite`], every
/// other cause (the curve cannot be measured) as [`DatumError::ArcLengthNotSolved`].
fn datum_of(e: CurveError) -> DatumError {
    match e {
        CurveError::NotFinite(_) => DatumError::NotFinite,
        _ => DatumError::ArcLengthNotSolved,
    }
}

/// The point a fraction of the way along a curve by arc length, enclosed to the linear
/// tolerance ([`point_at_fraction`]).
fn along_by_arc_length(
    c: &Curve,
    over: Extent1d,
    fraction: f64,
    budget: f64,
    tol: &Tolerances,
) -> Result<Along> {
    let (lower, upper) = bracket(c, over, budget / LENGTH_SHARES)?;
    if upper <= tol.linear.mm() {
        return Err(DatumError::NoDirection);
    }
    // The target is `fraction` of the bracket's middle: within `fraction` of its half-width
    // of `fraction` of the exact length, which the bound adds.
    let target = fraction * 0.5 * (lower + upper);
    let slack = fraction * 0.5 * (upper - lower);
    // A target past the end (the middle of the length bracket may exceed the finer
    // bracket's upper end, as at the fraction 1) is the end: the exact point lies before it
    // by at most the overshoot, which is within `slack` of the target.
    let (param, enclosure) =
        match c.parameter_at_length(over, over.min(), target, budget / SOLVE_SHARE) {
            Ok(AtLength::Reached { param, bound } | AtLength::PastEnd { param, bound }) => {
                (param, bound)
            }
            // the enclosure's floor, with the slack the bound adds, is the point's floor where
            // it passes the tolerance (the pin's order: the bound first); one within it is a
            // parameter not solved to the share asked
            Err(CurveError::ArcLength(ArcLengthError::BelowFloor { floor, .. })) => {
                let floor = floor + slack;
                return Err(if floor > budget {
                    DatumError::LengthBelowFloor {
                        asked: budget,
                        floor,
                    }
                } else {
                    DatumError::ArcLengthNotSolved
                });
            }
            Err(CurveError::ArcLength(ArcLengthError::NotEnclosed)) => {
                return Err(DatumError::LengthNotEnclosed {
                    asked: budget / SOLVE_SHARE,
                });
            }
            Err(e) => return Err(datum_of(e)),
        };
    let bound = enclosure + slack;
    if bound > budget {
        return Err(DatumError::LengthBelowFloor {
            asked: budget,
            floor: bound,
        });
    }
    let jet = c.jet::<1>(param, Approach::Above);
    if !jet.point.is_finite() {
        return Err(DatumError::NotFinite);
    }
    Ok(Along {
        point: jet.point,
        tangent: unit_or_no_direction(jet.d[0])?,
        bound,
    })
}

/// The point a fraction of the way along a chain of curves, each over its extent, by arc
/// length from the first piece's start, with its unit tangent in the piece's direction and
/// its bound.
///
/// The chain must run head to tail: each piece ends within `tol.linear` of where the next
/// one starts, so the chain's length is the sum of its pieces' and it runs one way.
///
/// Each piece's length is bracketed to `tol.linear / (LENGTH_SHARES n)` for n pieces and the
/// brackets summed. The target, `fraction` of the total's middle, falls in the piece `i`
/// where the cumulative middles pass it, at `t` past that piece's start. The point there is
/// that piece's at `t / mid_i` ([`point_at_fraction`]), held within what is left of
/// `tol.linear`. The bound adds the half-widths of the pieces before `i`, the target's slack
/// (`fraction` of the total's half-width), piece `i`'s half-width, the rounding of the sums,
/// the target and the local fraction (`gamma(n + 6)` of the total), and the piece's own
/// bound. Where those leave nothing of the tolerance, the point is refused, not estimated.
///
/// # Errors
///
/// - [`DatumError::PastEnd`] for a fraction outside `[0, 1]`;
/// - [`DatumError::ChainNotConnected`] where piece `after` does not end at piece
///   `after + 1`'s start;
/// - [`DatumError::LengthBelowFloor`] (`asked` the tolerance) when the bound would pass
///   `tol.linear`;
/// - [`DatumError::NoDirection`] for a chain of length within `tol.linear`;
/// - [`DatumError::NoPieces`] for no pieces; [`DatumError::NotFinite`] for a fraction that
///   is NaN or an extent not finite and increasing;
/// - those of [`point_at_fraction`] and the length brackets.
pub fn point_at_fraction_of_chain(
    pieces: &[(&Curve, Extent1d)],
    fraction: f64,
    tol: &Tolerances,
) -> Result<Along> {
    check_fraction(fraction)?;
    if pieces.is_empty() {
        return Err(DatumError::NoPieces);
    }
    let budget = tol.linear.mm();
    let count = pieces.len();
    // the count of pieces as a share of the bracket budget (exact for any count a chain
    // holds)
    #[allow(clippy::cast_precision_loss)]
    let share = budget / (LENGTH_SHARES * count as f64);
    let mut brackets = Vec::with_capacity(count);
    let mut last_end: Option<Point3> = None;
    for (j, (c, over)) in pieces.iter().enumerate() {
        check_extent(*over)?;
        let (first, last) = ends(c, *over)?;
        if let Some(previous) = last_end
            && (first - previous).length() > budget
        {
            return Err(DatumError::ChainNotConnected {
                after: j.saturating_sub(1),
            });
        }
        last_end = Some(last);
        brackets.push(bracket(c, *over, share)?);
    }
    let (lower, upper) = brackets
        .iter()
        .fold((0.0, 0.0), |(l, u), b| (l + b.0, u + b.1));
    if upper <= budget {
        return Err(DatumError::NoDirection);
    }
    let target = fraction * 0.5 * (lower + upper);
    let slack = fraction * 0.5 * (upper - lower);
    // the n-term sums, the cumulative middles, the target and the local fraction: each a few
    // rounded operations on lengths at most the total
    let rounding = gamma(count.saturating_add(6)) * upper;
    // the piece the target falls in: the first whose cumulative middle reaches it, else the
    // last (a target past the cumulative middles, as at the fraction 1)
    let (mut before, mut prior) = (0.0, 0.0);
    let mut found = None;
    for (j, ((c, over), b)) in pieces.iter().zip(&brackets).enumerate() {
        let (mid, half) = (0.5 * (b.0 + b.1), 0.5 * (b.1 - b.0));
        found = Some((*c, *over, mid, half));
        if target <= before + mid || j + 1 == count {
            break;
        }
        before += mid;
        prior += half;
    }
    let Some((c, over, mid, half)) = found else {
        return Err(DatumError::NoPieces);
    };
    let t = (target - before).max(0.0).min(mid);
    let local = if mid > 0.0 { t / mid } else { 0.0 };
    let carried = prior + slack + half + rounding;
    let left = budget - carried;
    if left <= 0.0 {
        return Err(DatumError::LengthBelowFloor {
            asked: budget,
            floor: carried,
        });
    }
    // the piece's floor is reported as the chain's: what it carries added, asked the
    // caller's tolerance
    let along = point_within(c, over, local, left, tol).map_err(|e| match e {
        DatumError::LengthBelowFloor { floor, .. } => DatumError::LengthBelowFloor {
            asked: budget,
            floor: carried + floor,
        },
        _ => e,
    })?;
    let bound = carried + along.bound;
    if bound > budget {
        return Err(DatumError::LengthBelowFloor {
            asked: budget,
            floor: bound,
        });
    }
    Ok(Along { bound, ..along })
}

#[cfg(test)]
mod datum_tests;
