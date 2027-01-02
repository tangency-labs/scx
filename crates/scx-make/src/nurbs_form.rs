// Written for solidcorex. Apache-2.0.
//! The exact NURBS form of a curve over an interval, shared by the constructors that build
//! NURBS surfaces from given curves (`ruled`, `coons`, `n_sided`), and the skin's form of a
//! circle's arc for the loft ([`skin_form`]).

use core::f64::consts::{FRAC_PI_2, TAU};

use scx_curve::{Circle, Curve, CurveError, Ellipse, INNER_POLE_ZONE};
use scx_num::certified::gamma;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::conic::{DEFAULT_ANGLE_TOL, MAX_TURNS};
use scx_nurbs::{CircularArc, ConicDegree, KnotVector, NurbsCurve, NurbsError};

/// Why a curve has no exact NURBS form here.
#[derive(Debug, Clone, PartialEq)]
pub(crate) enum FormFault {
    /// The form's knots or points were refused.
    Nurbs(NurbsError),
    /// The interval is not inside a NURBS curve's domain, or is empty or not finite.
    Interval,
}

/// The exact NURBS form of `curve` over `interval`, on the curve's own parameter at the
/// ends ([`Curve::nurbs_over`], the form of [`Curve::nurbs_form`] over `interval`): a line's
/// degree-1 form, a circle's or an ellipse's rational quadratic arcs on the quarter grid of
/// its frame, a parabola's quadratic Bezier (the pin's `Parabola::make_nurb`), a hyperbola's
/// one rational quadratic arc, a NURBS curve restricted.
pub(crate) fn exact_form(curve: &Curve, interval: Extent1d) -> Result<NurbsCurve<3>, FormFault> {
    curve.nurbs_over(interval).map_err(|e| match e {
        CurveError::Nurbs(e) if !matches!(curve, Curve::Nurbs(_)) => FormFault::Nurbs(e),
        _ => FormFault::Interval,
    })
}

/// The most an end span may turn and still be taken into its neighbour by
/// [`without_end_slivers`], in radians. A span whose control points lie within
/// [`INNER_POLE_ZONE`] on a circle of radius `r` turns about `INNER_POLE_ZONE / r` (a chord
/// `c` subtends `2 asin(c / 2r)`): `1e-3` takes in such slivers on circles of radius
/// somewhat above 1 micrometre (at exactly 1 micrometre a full-zone chord turns slightly
/// more), and leaves a smaller circle's spans, whose control points can all be that close at
/// any turn, as they are.
const SLIVER_TURN: f64 = 1e-3;

/// `form`, the exact form of `circle`'s arc over `over` ([`exact_form`]: rational quadratic
/// spans on the quarter grid of its frame), with an end span that is a sliver taken into the
/// span beside it (row `PF5992`: a corner fill's round section 90 degrees and 8e-6 of a degree,
/// where two cubes' edges cross 2.4e-6 mm apart, left a span of 1.45e-7 mm that the curve check
/// reads as an inner pole on every edge the fill built from it). For the n-sided patch's circle
/// sides only ([`crate::patch`]): a consumer that pairs its sides' parameters (`ruled`,
/// `coons`) keeps the quarter grid's form.
///
/// An end span is a sliver when its control points all lie within [`INNER_POLE_ZONE`] of its
/// first (a candidate filter after the check's inner pole test, which also skips point-sized
/// curves and can leave a comparison undecided) and it turns at most [`SLIVER_TURN`]. Each
/// span's turn is read from the arc's own directed interval: its joints are the multiples of a
/// quarter turn inside `over`, in order, so a merge never takes the arc's complement. The
/// merged span, turning at most a quarter and two slivers (far below a half turn), is the one
/// rational quadratic arc between the two spans' outer ends: its ends are the arc's points as
/// given, its middle point is where their tangents meet (the circle's point at the middle
/// angle, at `1 / cos h` of the radius for the half turn `h`), its weight `cos h sqrt(w0 w1)`
/// (the invariant `w_mid^2 / (w0 w1) = cos^2 h` of a circular arc). Any form that does not
/// read so (one span, joints that do not match the quarters, a turn past the bound) is
/// returned as it is.
pub(crate) fn without_end_slivers(
    form: NurbsCurve<3>,
    circle: &Circle,
    over: Extent1d,
) -> NurbsCurve<3> {
    merged_slivers(&form, circle, over).unwrap_or(form)
}

/// [`without_end_slivers`]' merged form, `None` where it keeps `form`.
fn merged_slivers(form: &NurbsCurve<3>, circle: &Circle, over: Extent1d) -> Option<NurbsCurve<3>> {
    let mut knots: Vec<f64> = form.knots().to_vec();
    knots.dedup();
    let spans = knots.len().checked_sub(1)?;
    let mut weights = form.weights()?.to_vec();
    if form.degree() != 2 || spans < 2 || form.points().len() != 2 * spans + 1 {
        return None;
    }
    let (t0, t1) = (over.min(), over.max());
    // the span ends on the circle's parameter: the quarters inside the arc, in order; where
    // the grid took one within its slack of an end into the end's span, that end's quarter
    // (at most the form's joints and the two end quarters the grid can take in; a parameter so
    // large that the quarter index or its quarter stops advancing is not read)
    let cap = spans + 1;
    let mut quarters: Vec<f64> = Vec::new();
    let mut k = (t0 / FRAC_PI_2).floor() + 1.0;
    loop {
        let q = k * FRAC_PI_2;
        if q.is_nan() || q >= t1 {
            break;
        }
        let advances = k + 1.0 > k && quarters.last().is_none_or(|&p| q > p);
        if quarters.len() >= cap || q <= t0 || !advances {
            return None;
        }
        quarters.push(q);
        k += 1.0;
    }
    while quarters.len() > spans - 1 {
        let (first, last) = (*quarters.first()?, *quarters.last()?);
        if first - t0 <= t1 - last {
            quarters.remove(0);
        } else {
            quarters.pop();
        }
    }
    if quarters.len() != spans - 1 {
        return None;
    }
    let mut ends: Vec<f64> = core::iter::once(t0)
        .chain(quarters)
        .chain(core::iter::once(t1))
        .collect();
    if !ends.windows(2).all(|w| matches!(w, [a, b] if a < b)) {
        return None;
    }
    let mut points: Vec<Point3> = form
        .points()
        .iter()
        .map(|&q| Point3::from_array(q))
        .collect();
    // each span end's point is the circle's at its parameter, or this is not the form read
    let scale = 1.0 + circle.radius().mm() + circle.frame().origin().to_vec().length();
    for (i, &t) in ends.iter().enumerate() {
        if points.get(2 * i)?.distance(circle.point(t)) > 1e-9 * scale {
            return None;
        }
    }
    let sliver = |pts: &[Point3], turn: f64| {
        turn > 0.0
            && turn <= SLIVER_TURN
            && pts
                .split_first()
                .is_some_and(|(&p0, rest)| rest.iter().all(|q| q.distance(p0) <= INNER_POLE_ZONE))
    };
    let o = circle.frame().origin();
    let turn = |ends: &[f64], a: usize| Some(*ends.get(a + 1)? - *ends.get(a)?);
    // the arc from `ends[a]` to `ends[b]` (control points `2a`, `2b`) as one span
    let merged = |weights: &[f64], ends: &[f64], a: usize, b: usize| {
        let (ta, tb) = (*ends.get(a)?, *ends.get(b)?);
        let h = 0.5 * (tb - ta);
        if !(h > 0.0 && h <= 0.5 * (FRAC_PI_2 + 2.0 * SLIVER_TURN)) {
            return None;
        }
        let c = fmath::cos(h);
        let mid = o + (circle.point(ta + h) - o) * (1.0 / c);
        let (wa, wb) = (*weights.get(2 * a)?, *weights.get(2 * b)?);
        Some((mid, c * (wa * wb).sqrt()))
    };
    let mut changed = false;
    // the last span, then the first
    let n = ends.len();
    let m = points.len();
    if sliver(points.get(m - 3..)?, turn(&ends, n - 2)?)
        && let Some((mid, wm)) = merged(&weights, &ends, n - 3, n - 1)
    {
        points.splice(m - 4..m - 1, [mid]);
        weights.splice(m - 4..m - 1, [wm]);
        knots.remove(knots.len() - 2);
        ends.remove(n - 2);
        changed = true;
    }
    if ends.len() > 2
        && sliver(points.get(..3)?, turn(&ends, 0)?)
        && let Some((mid, wm)) = merged(&weights, &ends, 0, 2)
    {
        points.splice(1..4, [mid]);
        weights.splice(1..4, [wm]);
        knots.remove(1);
        changed = true;
    }
    if !changed {
        return None;
    }
    let (&lo, &hi) = (knots.first()?, knots.last()?);
    let inner = knots.get(1..knots.len() - 1)?;
    let full: Vec<f64> = [lo; 3]
        .into_iter()
        .chain(inner.iter().flat_map(|&k| [k, k]))
        .chain([hi; 3])
        .collect();
    let k = KnotVector::new(2, full).ok()?;
    NurbsCurve::new(
        k,
        points.iter().map(|p| p.to_array()).collect(),
        Some(weights),
    )
    .ok()
}

/// The pin's skin form of `curve` over `interval`: a circle's arc as the circle's own NURBS
/// twin (the pin's `Ellipse::make_nurb_owned_with_edge_tol`, `N_CreateCircArcTol` at the default
/// angle tolerance: [`NurbsCurve::circular_arc`], equal rational quadratic spans of at most a
/// quarter turn over the arc, uniform knots), with its domain `interval`; every other kind's
/// [`exact_form`]. The skin pairs its sections' curves by this parameter, so a lofted wall
/// between a line and an arc is the pin's surface only on this form: [`exact_form`]'s quarter
/// grid from the frame's x pairs the same points differently (SolidCraft #3111, #2570).
pub(crate) fn skin_form(curve: &Curve, interval: Extent1d) -> Result<NurbsCurve<3>, FormFault> {
    let Curve::Circle(c) = curve else {
        return exact_form(curve, interval);
    };
    let form = circle_form(c, interval)?;
    // the form's knots run over [0, 1]: its ends exactly the interval's
    let knots = on_interval(&form, interval);
    let knots = KnotVector::new(form.degree(), knots).map_err(FormFault::Nurbs)?;
    let weights = form.weights().map(<[f64]>::to_vec);
    NurbsCurve::new(knots, form.points().to_vec(), weights).map_err(FormFault::Nurbs)
}

/// The piece over `piece` of circle `c`'s arc edge over `whole`, cut from the edge's held form
/// ([`skin_form`] over `whole`: equal rational quadratic spans of at most a quarter turn), as
/// the pin's kernel general fill reads a piece of a loop of one or two edges
/// (`kernel::fill::loop_pieces` then `iso_edge`: the edge's held NURBS segmented,
/// `bspline::segment`). Its knots are the edge's span joints inside the piece; its domain is
/// `piece`. Each end is the held form's parameter at that angle, in closed form: on a span of
/// half-angle `a` a rational quadratic arc reaches the angle `phi` from its middle at
/// `s = (1 + tan(phi / 2) / tan(a / 2)) / 2`; an end within `1e-9` of a span joint is that
/// joint exactly (the pin's `loop_pieces`). The pin cuts at fractions of the held parameter;
/// its pieces (an edge's halves, a closed edge's quarters) end at span joints or middles,
/// where that parameter and the angle agree, so the pieces are the pin's.
///
/// # Errors
///
/// [`FormFault::Interval`] when the arc has no form or `piece` is not inside `whole`;
/// [`FormFault::Nurbs`] where the cut is refused.
pub(crate) fn held_piece(
    c: &Circle,
    whole: Extent1d,
    piece: Extent1d,
) -> Result<NurbsCurve<3>, FormFault> {
    let (t0, t1) = (whole.min(), whole.max());
    if !(t0 <= piece.min() && piece.max() <= t1) {
        return Err(FormFault::Interval);
    }
    let form = circle_form(c, whole)?;
    // the span joints over [0, 1], ends included
    let mut joints: Vec<f64> = form.knots().to_vec();
    joints.dedup();
    let spans = joints.len().saturating_sub(1).max(1);
    let n = spans as f64;
    let held = |t: f64| -> f64 {
        if t <= t0 {
            return 0.0;
        }
        if t >= t1 {
            return 1.0;
        }
        let width = (t1 - t0) / n;
        let i = ((t - t0) / width).floor().clamp(0.0, n - 1.0);
        let phi = t - (t0 + (i + 0.5) * width);
        let s = 0.5 * (1.0 + fmath::tan(0.5 * phi) / fmath::tan(0.25 * width));
        let u = (i + s.clamp(0.0, 1.0)) / n;
        joints
            .iter()
            .copied()
            .find(|k| (k - u).abs() <= 1e-9)
            .unwrap_or(u)
    };
    let (u0, u1) = (held(piece.min()), held(piece.max()));
    if u0 >= u1 {
        return Err(FormFault::Interval);
    }
    // the far end first, where `NurbsCurve::trimmed` cuts at the near one first: that rounds
    // differently, and these bits reach the net of the patch the piece bounds
    let mut cut = form;
    if u1 < 1.0 {
        cut = cut.split(u1).map_err(FormFault::Nurbs)?.0;
    }
    if u0 > 0.0 {
        cut = cut.split(u0).map_err(FormFault::Nurbs)?.1;
    }
    // the cut's knots (over [u0, u1]) onto `piece`, its ends exactly the piece's
    let (p0, p1) = (piece.min(), piece.max());
    let scale = (p1 - p0) / (u1 - u0);
    let knots = cut
        .knots()
        .iter()
        .map(|&u| match u {
            _ if u <= u0 => p0,
            _ if u >= u1 => p1,
            _ => p0 + (u - u0) * scale,
        })
        .collect();
    let knots = KnotVector::new(cut.degree(), knots).map_err(FormFault::Nurbs)?;
    let weights = cut.weights().map(<[f64]>::to_vec);
    NurbsCurve::new(knots, cut.points().to_vec(), weights).map_err(FormFault::Nurbs)
}

/// What writing a turn as `start + TAU` may lose of its length, radians: a last place of the
/// numbers up to about fifty turns, 4.5e-14.
pub(crate) fn turn_slack() -> f64 {
    TAU * gamma(64)
}

/// The turns nearest to `interval`, at least one and at most [`MAX_TURNS`]: past that the length does
/// not tell where the arc ends.
fn nearest_turns(interval: Extent1d) -> Option<f64> {
    let turns = (interval.length() / TAU).round();
    (1.0..=MAX_TURNS as f64).contains(&turns).then_some(turns)
}

/// The whole turns `interval` is ([`nearest_turns`]): to [`turn_slack`] and what storing its ends
/// rounds off. Far from 0 that says little, and where the ends lie must agree too.
pub(crate) fn whole_turns(interval: Extent1d) -> Option<f64> {
    let turns = nearest_turns(interval)?;
    let stored = gamma(2) * interval.min().abs().max(interval.max().abs());
    let whole = (interval.length() - turns * TAU).abs() <= turn_slack() + stored;
    whole.then_some(turns)
}

/// How far apart the ends of a turn of radius `radius` may lie where nothing counts the distance:
/// its rounding, and a ten-thousandth of the resolution.
fn uncounted(radius: f64) -> f64 {
    1e-9 + turn_slack() * radius
}

/// The axes `x`, `y` turned to where `interval` begins, and the degrees it sweeps from there. The
/// form is built from its own start: an angle taken to degrees keeps its size, and what that rounds,
/// a last place of the angle, would turn the whole arc.
///
/// An arc longer than a turn is one turn where its own `ends` lie at most `most` apart, whatever
/// angle that is on its radius, and it is of no more than [`MAX_TURNS`]. Any other has no form: it
/// runs on past its start, and only what it has over a turn would be built.
///
/// The distance is between the ends as evaluated, not the chord of the overrun: far from the origin
/// it is rounded as the coordinates are, and an arc near the limit may close there and not at home
/// (at 2^33 mm, where they are 1.9e-6 mm apart, a chord of 2.525e-6 mm is measured as 1.9e-6).
fn from_start(
    x: Vec3,
    y: Vec3,
    interval: Extent1d,
    ends: [Point3; 2],
    most: f64,
) -> Result<(Vec3, Vec3, f64), FormFault> {
    let [start, end] = ends;
    let sweep = if interval.length() <= TAU {
        interval.length().to_degrees()
    } else if nearest_turns(interval).is_some() && start.distance(end) <= most {
        360.0
    } else {
        return Err(FormFault::Interval);
    };
    let (sin, cos) = fmath::sin_cos(interval.min());
    Ok((x * cos + y * sin, y * cos - x * sin, sweep))
}

/// [`circle_form_within`] for a caller that counts no distance between a turn's ends.
///
/// # Errors
///
/// As [`circle_form_within`].
pub(crate) fn circle_form(c: &Circle, interval: Extent1d) -> Result<NurbsCurve<3>, FormFault> {
    circle_form_within(c, interval, uncounted(c.radius().mm()))
}

/// The rational quadratic form of circle `c` over `interval` with its knots over `[0, 1]`
/// (its spans' joints at exact fractions there, whatever the interval). An arc longer than a turn
/// whose ends lie at most `most` apart is one turn from its start.
///
/// # Errors
///
/// [`FormFault::Interval`] when the arc has no form, one that overruns its own start among them.
pub(crate) fn circle_form_within(
    c: &Circle,
    interval: Extent1d,
    most: f64,
) -> Result<NurbsCurve<3>, FormFault> {
    let frame = c.frame();
    let y = match c.sense() {
        Sense::Forward => frame.y().as_vec(),
        Sense::Reversed => -frame.y().as_vec(),
    };
    let ends = [interval.min(), interval.max()].map(|t| c.point(t));
    let (x, y, sweep) = from_start(frame.x().as_vec(), y, interval, ends, most)?;
    let arc = CircularArc {
        center: frame.origin().to_array(),
        x: x.to_array(),
        y: y.to_array(),
        radius: c.radius().mm(),
        start: 0.0,
        end: sweep,
    };
    NurbsCurve::circular_arc(&arc, DEFAULT_ANGLE_TOL, ConicDegree::Quadratic)
        .map_err(|_| FormFault::Interval)
}

/// The rational quadratic form of ellipse `e` over `interval` with its knots over `[0, 1]`:
/// [`circle_form`]'s arc of the unit circle over the same angles (equal spans of at most a
/// quarter turn), its control points stretched onto the ellipse's axes (an affine map, exact on
/// a rational curve with its weights kept).
///
/// # Errors
///
/// [`FormFault::Interval`] when the arc has no form, one that overruns its own start among them.
pub(crate) fn ellipse_form(e: &Ellipse, interval: Extent1d) -> Result<NurbsCurve<3>, FormFault> {
    let frame = e.frame();
    let (x, y) = (frame.x().as_vec(), frame.y().as_vec());
    let y = match e.sense() {
        Sense::Forward => y,
        Sense::Reversed => -y,
    };
    let ends = [interval.min(), interval.max()].map(|t| e.point(t));
    let most = uncounted(e.semi_x().mm().max(e.semi_y().mm()));
    let (from, across, sweep) = from_start(Vec3::X, Vec3::Y, interval, ends, most)?;
    let arc = CircularArc {
        center: [0.0; 3],
        x: from.to_array(),
        y: across.to_array(),
        radius: 1.0,
        start: 0.0,
        end: sweep,
    };
    let unit = NurbsCurve::circular_arc(&arc, DEFAULT_ANGLE_TOL, ConicDegree::Quadratic)
        .map_err(|_| FormFault::Interval)?;
    let (a, b) = (e.semi_x().mm(), e.semi_y().mm());
    let o = frame.origin();
    let points = unit
        .points()
        .iter()
        .map(|q| (o + x * (a * q[0]) + y * (b * q[1])).to_array())
        .collect();
    let weights = unit.weights().map(<[f64]>::to_vec);
    let knots = on_interval(&unit, interval);
    let knots = KnotVector::new(unit.degree(), knots).map_err(FormFault::Nurbs)?;
    NurbsCurve::new(knots, points, weights).map_err(FormFault::Nurbs)
}

/// `form`'s knots (over `[0, 1]`) carried onto `interval`, its ends exactly the interval's.
fn on_interval(form: &NurbsCurve<3>, interval: Extent1d) -> Vec<f64> {
    let (t0, t1) = (interval.min(), interval.max());
    form.knots()
        .iter()
        .map(|&u| match u {
            _ if u <= 0.0 => t0,
            _ if u >= 1.0 => t1,
            _ => t0 + u * (t1 - t0),
        })
        .collect()
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]

    use scx_curve::Hyperbola;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_nurbs::Approach;

    use super::*;

    /// A form begins and ends where its curve does, however large the angle is written: through
    /// degrees a start of 1e11 turned the arc by up to 1.5e-5.
    #[test]
    fn a_form_begins_at_its_own_angle() {
        let mm = Length::from_mm;
        for sense in [Sense::Forward, Sense::Reversed] {
            let c = Circle::new(Frame::WORLD, mm(20.0), sense).unwrap();
            let e = Ellipse::new(Frame::WORLD, mm(20.0), mm(8.0), sense).unwrap();
            for from in [0.0, 0.9, 1e4, 1e11 + 0.9, 1e14] {
                for sweep in [1.0, 3.0, 6.0] {
                    let on = Extent1d::new(from, from + sweep).unwrap();
                    for (form, curve) in [
                        (circle_form(&c, on).unwrap(), Curve::Circle(c)),
                        (ellipse_form(&e, on).unwrap(), Curve::Ellipse(e)),
                    ] {
                        let ends = [form.points().first(), form.points().last()];
                        for (p, t) in ends.into_iter().zip([on.min(), on.max()]) {
                            let miss = Point3::from_array(*p.unwrap()).distance(curve.point(t));
                            assert!(miss <= 1e-12, "{from} {sweep}: {miss}");
                        }
                    }
                }
            }
        }
    }

    /// A turn, or a whole number of them, is one turn from its start. One whose ends lie apart has no
    /// form, nor one of so many turns that its length no longer tells.
    #[test]
    fn a_form_past_its_start_is_a_whole_turn_or_none() {
        let c = Circle::new(Frame::WORLD, Length::from_mm(20.0), Sense::Forward).unwrap();
        let (a, b) = (Length::from_mm(20.0), Length::from_mm(8.0));
        let e = Ellipse::new(Frame::WORLD, a, b, Sense::Forward).unwrap();
        let forms = |[a, b]: [f64; 2]| {
            let on = Extent1d::new(a, b).unwrap();
            [circle_form(&c, on), ellipse_form(&e, on)]
        };
        for [a, b] in [
            [0.0, TAU],
            [0.0, TAU.next_up()],
            [0.9, 0.9 + TAU],
            [101.3, 101.3 + TAU],
            [0.0, 2.0 * TAU],
            // 2e-11 mm apart.
            [0.0, TAU + 1e-12],
        ] {
            for form in forms([a, b]) {
                let form = form.unwrap();
                let (first, last) = (form.points().first(), form.points().last());
                assert_eq!(first, last, "{a} {b}");
                assert_eq!(form.points().len(), 9, "{a} {b}");
            }
        }
        let most = MAX_TURNS as f64;
        for on in [
            // 2e-8 mm apart on the circle, 8e-9 mm on the ellipse, and nothing here counts it.
            [0.0, TAU + 1e-9],
            [0.0, 360.0099_f64.to_radians()],
            [0.0, 360.0101_f64.to_radians()],
            [0.0, 720.0099_f64.to_radians()],
            [0.0, 1.5 * TAU],
            [0.0, (most + 1.0) * TAU],
            [1e14, 1e14 + 2.0 * TAU],
            [0.0, 1e16],
            [0.0, 1e17],
            [-f64::MAX, f64::MAX],
        ] {
            for form in forms(on) {
                assert_eq!(form, Err(FormFault::Interval), "{on:?}");
            }
        }
        // Short of a turn the arc form's own tolerance closes it, as before (PF12018).
        for form in forms([0.0, 359.9901_f64.to_radians()]) {
            let form = form.unwrap();
            assert_eq!(form.points().first(), form.points().last());
        }
        for form in forms([0.0, 359.9899_f64.to_radians()]) {
            let form = form.unwrap();
            assert_ne!(form.points().first(), form.points().last());
        }
    }

    /// What an overrun may be is asked of the distance it leaves, not of its angle.
    #[test]
    fn an_overrun_closes_by_the_distance_of_its_ends() {
        let most = 2.5e-6;
        for radius in [0.01, 20.0, 1e6] {
            let c = Circle::new(Frame::WORLD, Length::from_mm(radius), Sense::Forward).unwrap();
            for turns in [1.0, 2.0] {
                let over = |mm: f64| Extent1d::new(0.0, turns * TAU + mm / radius).unwrap();
                let form = circle_form_within(&c, over(0.99 * most), most).unwrap();
                assert_eq!(form.points().first(), form.points().last());
                let past = circle_form_within(&c, over(1.01 * most), most);
                assert_eq!(past, Err(FormFault::Interval), "{radius} {turns}");
            }
        }
    }

    /// A hyperbola's form over a span cut into arcs lies on the branch: every station of the
    /// form is within rounding of `(x / a)^2 - (y / b)^2 = 1` with `x > 0`, and its ends are
    /// the branch's at the interval's ends.
    #[test]
    fn a_hyperbola_s_form_lies_on_its_branch() {
        let frame = Frame::new(
            Point3::new(1.0, -2.0, 3.0),
            Vec3::new(0.3, 0.4, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let (a, b) = (2.0, 0.5);
        let h = Hyperbola::new(
            frame,
            Length::from_mm(a),
            Length::from_mm(b),
            Sense::Forward,
        )
        .unwrap();
        let curve = Curve::Hyperbola(h);
        for (t0, t1) in [(-0.4, 0.9), (-2.5, 3.0)] {
            let over = Extent1d::new(t0, t1).unwrap();
            let form = exact_form(&curve, over).unwrap();
            let at = |u: f64| {
                let [x, y, z] = form.point(u, Approach::Above).unwrap();
                Point3::new(x, y, z)
            };
            // the form's knots run on the curve's parameter at the ends
            let (k0, k1) = (t0, t1);
            for (k, t) in [(k0, t0), (k1, t1)] {
                let p = at(k);
                assert!(p.distance(curve.point(t)) <= 1e-12, "end {t}");
            }
            for i in 0..=64 {
                let u = k0 + (k1 - k0) * f64::from(i) / 64.0;
                let p = at(u) - frame.origin();
                let (x, y) = (p.dot(frame.x().as_vec()), p.dot(frame.y().as_vec()));
                assert!(
                    p.dot(frame.z().as_vec()).abs() <= 1e-12,
                    "off the plane at {u}"
                );
                let (xa, yb) = (x / a, y / b);
                let g = xa * xa - yb * yb - 1.0;
                assert!(x > 0.0 && g.abs() <= 1e-12, "{g} at {u} over [{t0}, {t1}]");
            }
        }
    }

    /// The circle of radius `r` about `frame` in `sense`, and its arc over `[t0, t1]` in the
    /// n-sided patch's section form ([`without_end_slivers`]) with that form's span count.
    fn section(r: f64, sense: Sense, t0: f64, t1: f64) -> (Circle, Extent1d, NurbsCurve<3>) {
        let frame = Frame::new(
            Point3::new(4.0, 19.6, 21.0),
            Vec3::new(-0.7, -0.7, 0.1),
            Vec3::new(0.7, -0.7, 0.0),
        )
        .unwrap();
        let c = Circle::new(frame, Length::from_mm(r), sense).unwrap();
        let over = Extent1d::new(t0, t1).unwrap();
        let form = exact_form(&Curve::Circle(c), over).unwrap();
        (c, over, without_end_slivers(form, &c, over))
    }

    fn spans(form: &NurbsCurve<3>) -> usize {
        let mut joints = form.knots().to_vec();
        joints.dedup();
        joints.len() - 1
    }

    /// Row `PF5992`: a circle's arc a sliver past a quarter joint at either end or both (1.45e-7
    /// of a radian, a round's section where two cubes' edges cross 2.4e-6 mm apart), and a half
    /// turn and three quarters with slivers at both ends, take each sliver into the span beside
    /// it: no span is a sliver, the ends are the arc's, every station lies on the circle, and the
    /// form runs the arc asked for in its direction (its stations' angles rise from `t0` to `t1`
    /// and the middle span's middle is the arc's, not its complement's). An arc of exactly a
    /// quarter keeps its one span.
    #[test]
    fn an_arc_a_sliver_past_a_quarter_takes_the_sliver_into_one_span() {
        let eps = 1.453e-7;
        let q = FRAC_PI_2;
        for sense in [Sense::Forward, Sense::Reversed] {
            for (t0, t1, want) in [
                (0.0, q, 1),
                (0.0, q + eps, 1),
                (-eps, q, 1),
                (-eps, q + eps, 1),
                (0.0, 3.0 * q + eps, 3),
                (-eps, 2.0 * q + eps, 2),
                (-eps, 3.0 * q + eps, 3),
            ] {
                let (c, _, form) = section(1.0, sense, t0, t1);
                assert_eq!(spans(&form), want, "[{t0}, {t1}]");
                let d = form.domain();
                let at = |u: f64| Point3::from_array(form.point(u, Approach::Above).unwrap());
                assert!(
                    at(d.min()).distance(c.point(t0)) <= 1e-12,
                    "start of [{t0}, {t1}]"
                );
                assert!(
                    at(d.max()).distance(c.point(t1)) <= 1e-12,
                    "end of [{t0}, {t1}]"
                );
                let frame = c.frame();
                // the angle in the circle's own parameter, unwrapped from `t0`
                let mut last = t0;
                for i in 0..=512 {
                    let u = d.min() + d.length() * f64::from(i) / 512.0;
                    let v = at(u) - frame.origin();
                    let (x, y) = (v.dot(frame.x().as_vec()), v.dot(frame.y().as_vec()));
                    assert!(
                        (v.length() - 1.0).abs() <= 1e-12
                            && v.dot(frame.z().as_vec()).abs() <= 1e-12,
                        "off the circle at {u} over [{t0}, {t1}]"
                    );
                    let raw = fmath::atan2(y, x) * sense.sign();
                    let turns = ((last - raw) / TAU).round();
                    let t = raw + turns * TAU;
                    assert!(
                        t >= last - 1e-9 && t <= t1 + 1e-9,
                        "backwards at {u} over [{t0}, {t1}]"
                    );
                    last = t;
                }
                assert!((last - t1).abs() <= 1e-9, "[{t0}, {t1}] ends at {last}");
                for span in form.points().windows(3).step_by(2) {
                    let p0 = Point3::from_array(span[0]);
                    assert!(
                        span.iter()
                            .any(|q| Point3::from_array(*q).distance(p0) > INNER_POLE_ZONE),
                        "a sliver span over [{t0}, {t1}]"
                    );
                }
            }
        }
    }

    /// Review of row `PF5992`: on a circle so small that whole quarter spans have their control
    /// points within the inner pole zone (radius 8.5e-7 mm over `[pi/2 - 1, pi + 1]`, 9e-7 mm
    /// over a half turn), the spans are not slivers by their turn, and the form is the quarter
    /// grid's as it is: no merge takes an arc past half a turn or its complement.
    #[test]
    fn a_tiny_circle_s_whole_spans_are_not_slivers() {
        let q = FRAC_PI_2;
        for (r, d) in [(8.5e-7, 1.0), (9e-7, 0.5 * q)] {
            let (c, over, form) = section(r, Sense::Forward, q - d, 2.0 * q + d);
            let exact = exact_form(&Curve::Circle(c), over).unwrap();
            assert_eq!(form, exact, "radius {r}");
            assert_eq!(spans(&form), 3, "radius {r}");
        }
    }

    /// Review of row `PF5992`: the shared exact form, read by the constructors that pair their
    /// sides' parameters (`ruled`), keeps an arc a sliver past a quarter on the quarter grid: an
    /// ellipse (0.1, 100) mm over `[0, pi/2 + 8e-6]` keeps its two spans, the second its sliver.
    #[test]
    fn the_shared_exact_form_keeps_a_sliver_span() {
        let frame = Frame::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let e = Ellipse::new(
            frame,
            Length::from_mm(0.1),
            Length::from_mm(100.0),
            Sense::Forward,
        )
        .unwrap();
        let over = Extent1d::new(0.0, FRAC_PI_2 + 8e-6).unwrap();
        assert_eq!(spans(&exact_form(&Curve::Ellipse(e), over).unwrap()), 2);
        let c = Circle::new(frame, Length::from_mm(1.0), Sense::Forward).unwrap();
        let over = Extent1d::new(0.0, FRAC_PI_2 + 1.453e-7).unwrap();
        assert_eq!(spans(&exact_form(&Curve::Circle(c), over).unwrap()), 2);
    }

    /// Review of row `PF5992`: an arc whose parameter is so large (about 1.4e16, either sign)
    /// that the quarter index stops advancing, six radians wide, is not read and keeps its
    /// form; the reading ends.
    #[test]
    fn an_arc_at_a_parameter_past_the_quarter_index_keeps_its_form() {
        let c = Circle::new(Frame::WORLD, Length::from_mm(1.0), Sense::Forward).unwrap();
        for (t0, t1) in [
            (14_148_475_504_056_876.0, 14_148_475_504_056_882.0),
            (-14_148_475_504_056_882.0, -14_148_475_504_056_876.0),
        ] {
            let over = Extent1d::new(t0, t1).unwrap();
            if let Ok(form) = exact_form(&Curve::Circle(c), over) {
                assert_eq!(
                    without_end_slivers(form.clone(), &c, over),
                    form,
                    "[{t0}, {t1}]"
                );
            }
        }
    }
}
