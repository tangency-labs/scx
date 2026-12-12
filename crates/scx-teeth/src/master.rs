// Derived from solidcore `solidcore/crates/solidcore/src/teeth/master_spline.rs` at commit
// 03e16c9ee766de5b9b1ced845e5149d62ff493b8.
// Upstream record (none at the pin; its first module-doc paragraph, verbatim): Master splines:
// one tooth of a splined shaft and its hub made different from the others, so that the hub goes
// on the shaft one way only, as a removable steering wheel must.
// Changes: the parts are bodies of exact pieces, each with its tooth's exact turn, so a piece
// is kept or dropped whole and turned by its turn (a flank or a fillet cannot be rebuilt at a
// new angle; its turn is data). The period starts at the first piece whose start is on the
// circle within `64 eps` of its radius (the pin took `1e-6 (1 + r)` and picked the nearest
// joint). `Role` is gone (no piece carries one). The arc that replaces a period runs from the
// joint of one period to the same joint of the next, both stored points. Turning a body is a
// composition of its tooth turns with the placement turn, from `sin_cos` (`Body::turned`).
// The angle, tooth and count checks name their `Quantity`; the pin's `MOST_ANGLE` stays.
//! Master splines: one tooth of a splined shaft and its hub made different from the others, so
//! that the hub goes on the shaft one way only, as a removable steering wheel must.
//!
//! A master spline is made in one of two forms ([`Form`]): a tooth left out of the shaft (and
//! the hub's space that would hold it left uncut, so the hub keeps one wide tooth), or a space
//! of the shaft left uncut (a wide tooth) with the hub's tooth that would sit in it left out.
//! Both come from the pieces of an ordinary shaft and hub with no new curve: one period of a
//! part (from a joint on a circle about the axis to the same joint a pitch on) is replaced by
//! an arc of that circle. Nothing comes closer to the other part than before, so the
//! clearances of the fit are kept, and turned on by a pitch the hub meets the shaft, so it
//! goes on in one position only.

use core::f64::consts::TAU;

use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::vector2d::Point2;

use crate::error::{Quantity, TeethError, TeethRefusal, above, out_of_range, refused, within};
use crate::mesh::{Body, Material, Placed};
use crate::pair::{Motion, Pair};

type P = [f64; 2];

/// Which part gives up a tooth for the master spline.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Form {
    /// A tooth is left out of the shaft and the hub's space for it is left uncut.
    ToothLeftOut,
    /// A space of the shaft is left uncut, which joins two of its teeth into one wide tooth,
    /// and a tooth is left out of the hub.
    WideTooth,
}

/// Which circle of a part the arc that replaces a period lies on.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Circle {
    /// The part's smallest circle about the axis: a shaft's root circle, a hub's circle of tips.
    Smallest,
    /// The part's largest circle: a shaft's tip circle, a hub's circle of roots.
    Largest,
}

impl Form {
    /// The circle on which the arcs of this form lie, on the shaft and in the hub alike.
    #[must_use]
    pub const fn circle(self) -> Circle {
        match self {
            Self::ToothLeftOut => Circle::Smallest,
            Self::WideTooth => Circle::Largest,
        }
    }
}

/// An arc about the axis: its radius and the angles (radians, counter-clockwise from the x
/// axis) it starts and ends at.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Span {
    /// The radius of the arc.
    pub radius: f64,
    /// The angle of its first point.
    pub start: f64,
    /// The angle of its last point, a pitch on from the first.
    pub end: f64,
}

/// Where a master spline goes on a spline of a count of teeth, for an angle a person gives.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Placement {
    /// The tooth left out, or for a wide tooth the tooth before the space that is left uncut,
    /// counted counter-clockwise from the tooth on the x axis (0).
    pub tooth: u32,
    /// How many pitches the middle of the master spline is from the tooth on the x axis before
    /// the turn: a whole count for a tooth left out, a whole count and a half for a wide tooth.
    pub middle: f64,
    /// The turn of the whole spline, shaft and hub together, in radians, that puts the middle
    /// of the master spline exactly at the angle given: at most half a pitch either way.
    pub turn: f64,
}

/// A shaft and its hub with their master spline.
#[derive(Clone, Debug)]
pub struct MasterSpline {
    /// The pair: the same axes, motion and start of the hub as the pair without the master
    /// spline, both parts turned by the placement's turn, and a cycle of a whole turn.
    pub pair: Pair,
    /// Where the master spline is.
    pub placement: Placement,
    /// The angle of the middle of the master spline after the turn, in radians.
    pub middle: f64,
    /// The arc of the shaft that replaces a period, after the turn.
    pub shaft_arc: Span,
    /// The arc of the hub that replaces a period, in the hub's own coordinates, after the
    /// turn: add the pair's `second_start` to lay it over the shaft.
    pub hub_arc: Span,
}

/// The largest angle accepted by [`placement`], either way, in degrees.
pub const MOST_ANGLE: f64 = 360.0;

/// How far from a circle's radius, as a share of it, a joint may be to lie on it: the rounding
/// of a point's distance from the axis, sixty-four roundings wide.
const ON_CIRCLE: f64 = 64.0 * f64::EPSILON;

fn radius(p: P) -> f64 {
    fmath::hypot(p[0], p[1])
}

/// The angle counter-clockwise from `a` to `b`, from 0 up to a whole turn.
fn ccw(a: P, b: P) -> f64 {
    let t = fmath::atan2(a[0] * b[1] - a[1] * b[0], a[0] * b[0] + a[1] * b[1]);
    if t < 0.0 { t + TAU } else { t }
}

/// An arc about the origin in the piece: its start, end and radius, counter-clockwise.
fn origin_arc(p: &Placed) -> Option<(P, P, f64)> {
    let ([c, a, b], sense) = p.arc()?;
    (c == [0.0, 0.0] && sense == Sense::Forward).then(|| (a, b, radius(a)))
}

/// The body with the period that holds the angle `at` replaced by an arc about the axis on the
/// circle asked for, as one tooth that goes all the way round, and the arc's span. A period
/// runs from the first joint of a tooth's pieces that lies on that circle to the same joint of
/// the next tooth. Only whole pieces are kept or dropped; an arc of the part about the axis on
/// that circle that the new arc runs on into (before it, after it, or both) is made one arc
/// with it.
///
/// # Errors
/// [`TeethRefusal::OutOfRange`] for fewer than two teeth or an `at` that is not a number;
/// [`TeethRefusal::NoCornerOnCircle`] where no joint lies on the circle.
pub fn replaced_period(body: &Body, circle: Circle, at: f64) -> Result<(Body, Span), TeethError> {
    let z = body.teeth();
    above(Quantity::Teeth, f64::from(z), 1.0, f64::from(u32::MAX))?;
    within(Quantity::Angle, at, -f64::MAX, f64::MAX)?;
    let n = body.per_tooth();
    let joints = body.items().iter().take(n).map(|p| radius(p.start()));
    let on = match circle {
        Circle::Smallest => joints.clone().fold(f64::INFINITY, f64::min),
        Circle::Largest => joints.clone().fold(0.0, f64::max),
    };
    let near = ON_CIRCLE * on;
    let Some((first, _)) = joints
        .enumerate()
        .filter(|(_, r)| (r - on).abs() <= near)
        .min_by(|a, b| (a.1 - on).abs().total_cmp(&(b.1 - on).abs()))
    else {
        return Err(refused(TeethRefusal::NoCornerOnCircle));
    };
    // The items going round from that joint: period `k` is `[k n, (k + 1) n)`.
    let mut round: Vec<Placed> = body.items().iter().skip(first).copied().collect();
    round.extend(body.items().iter().take(first).copied());
    let pitch = TAU / f64::from(z);
    let joint = |k: usize| round.get(k * n % round.len().max(1)).map(Placed::start);
    let (Some(from), Some(first_joint)) = (joint(0), round.first().map(Placed::start)) else {
        return Err(refused(TeethRefusal::NoCornerOnCircle));
    };
    let start0 = fmath::atan2(first_joint[1], first_joint[0]);
    let k = ((at - start0).rem_euclid(TAU) / pitch).floor();
    // Whole and below z, so the cast loses nothing.
    let k = if k.is_finite() && k > 0.0 {
        (k as usize).min(z as usize - 1)
    } else {
        0
    };
    let _ = from;
    let (Some(a), Some(b)) = (joint(k), joint(k + 1)) else {
        return Err(refused(TeethRefusal::NoCornerOnCircle));
    };
    let r = radius(a);
    let new = Placed::of_arc(
        Point2::new(0.0, 0.0),
        Point2::new(a[0], a[1]),
        Point2::new(b[0], b[1]),
        Sense::Forward,
    );
    let mut items: Vec<Placed> = round.iter().take(k * n).copied().collect();
    let at_new = items.len();
    items.push(new);
    items.extend(round.iter().skip((k + 1) * n).copied());
    let items = run_on(items, at_new);
    let span = Span {
        radius: r,
        start: fmath::atan2(a[1], a[0]),
        end: fmath::atan2(a[1], a[0]) + pitch,
    };
    let len = items.len();
    Ok((Body::from_items(items, body.material(), 1, len), span))
}

/// The pieces with the arc at `at` and the arcs it runs on into made one arc: a neighbour (the
/// piece before it, after it, or both, going round) that is an arc about the axis of the same
/// radius turning the same way lies on the arc's own circle, so the two are one curve.
fn run_on(items: Vec<Placed>, at: usize) -> Vec<Placed> {
    let n = items.len();
    if n < 3 {
        return items;
    }
    let (before, after) = (
        at.checked_sub(1).unwrap_or(n - 1),
        if at + 1 >= n { 0 } else { at + 1 },
    );
    let Some((s, e, r)) = items.get(at).and_then(origin_arc) else {
        return items;
    };
    let same = |i: usize| {
        items
            .get(i)
            .and_then(origin_arc)
            .filter(|&(_, _, q)| (q - r).abs() <= 16.0 * f64::EPSILON * r)
    };
    let (b, a) = (same(before), same(after));
    if b.is_none() && a.is_none() {
        return items;
    }
    let from = b.map_or(s, |x| x.0);
    let to = a.map_or(e, |x| x.1);
    let total = b.map_or(0.0, |x| ccw(x.0, x.1)) + ccw(s, e) + a.map_or(0.0, |x| ccw(x.0, x.1));
    if total.is_nan() || total >= TAU {
        return items;
    }
    let joined = Placed::of_arc(
        Point2::new(0.0, 0.0),
        Point2::new(from[0], from[1]),
        Point2::new(to[0], to[1]),
        Sense::Forward,
    );
    items
        .into_iter()
        .enumerate()
        .filter_map(|(i, p)| {
            if i == at {
                Some(joined)
            } else if (b.is_some() && i == before) || (a.is_some() && i == after) {
                None
            } else {
                Some(p)
            }
        })
        .collect()
}

/// Where a master spline goes on a spline of `teeth` teeth so that its middle is at `angle`
/// degrees (counter-clockwise from the x axis, from -360 to 360): the tooth nearest to that
/// angle (for a wide tooth, the space nearest to it), and the turn of the whole spline, at most
/// half a pitch, that puts the middle exactly there. An angle just between two takes the one
/// further on.
///
/// # Errors
/// [`TeethRefusal::OutOfRange`] for fewer than two teeth or an angle beyond [`MOST_ANGLE`].
pub fn placement(teeth: u32, form: Form, angle: f64) -> Result<Placement, TeethError> {
    above(Quantity::Teeth, f64::from(teeth), 1.0, f64::from(u32::MAX))?;
    within(Quantity::Angle, angle, -MOST_ANGLE, MOST_ANGLE)?;
    let z = f64::from(teeth);
    let half = if form == Form::WideTooth { 0.5 } else { 0.0 };
    let near = (angle / 360.0 * z - half + 0.5).floor();
    // Whole and below z, so the cast loses nothing.
    let tooth = (near.rem_euclid(z) as u32).min(teeth - 1);
    let middle = near + half;
    Ok(Placement {
        tooth,
        middle,
        turn: (angle - middle * 360.0 / z).to_radians(),
    })
}

/// The pair of a shaft and its hub with a master spline of `form` at `tooth` (counted
/// counter-clockwise from the tooth on the x axis; for a wide tooth, the tooth before the
/// space that is filled). The pair keeps its axes, its motion and the hub's start; its cycle is
/// a whole turn. Nothing is turned: see [`master_spline`].
///
/// # Errors
/// As [`replaced_period`]; [`TeethRefusal::NotAShaftAndHub`] when the pair is not a shaft (its
/// material inside) and its hub (outside) of one count of teeth on one axis turning as one;
/// [`TeethRefusal::OutOfRange`] for a `tooth` that is not one of the shaft's.
pub fn master_pair(pair: &Pair, form: Form, tooth: u32) -> Result<(Pair, Span, Span), TeethError> {
    let teeth = pair.first.body.teeth();
    let one_axis = pair.first.axis == pair.second.axis;
    let as_one = matches!(pair.motion, Motion::Turning { ratio } if ratio == 1.0);
    let shaft_and_hub = pair.first.body.material() == Material::Inside
        && pair.second.body.material() == Material::Outside;
    if !(pair.second.body.teeth() == teeth && shaft_and_hub && one_axis && as_one) {
        return Err(refused(TeethRefusal::NotAShaftAndHub));
    }
    if tooth >= teeth {
        return Err(out_of_range(
            Quantity::Tooth,
            f64::from(tooth),
            -1.0,
            f64::from(teeth.saturating_sub(1)),
        ));
    }
    within(Quantity::Angle, pair.second_start, -f64::MAX, f64::MAX)?;
    let circle = form.circle();
    let half = if form == Form::WideTooth { 0.5 } else { 0.0 };
    let at = TAU / f64::from(teeth) * (f64::from(tooth) + half);
    let (shaft, shaft_arc) = replaced_period(&pair.first.body, circle, at)?;
    let (hub, hub_arc) = replaced_period(&pair.second.body, circle, at - pair.second_start)?;
    let mut keyed = pair.clone();
    keyed.first.body = shaft;
    keyed.second.body = hub;
    keyed.cycle = TAU;
    Ok((keyed, shaft_arc, hub_arc))
}

/// A shaft and its hub with a master spline of `form` whose middle sits exactly at `angle`
/// degrees (counter-clockwise from the x axis, from -360 to 360): the nearest tooth or space is
/// taken ([`placement`]) and the whole spline, shaft and hub together, is turned by at most
/// half a pitch to put it there.
///
/// # Errors
/// As [`placement`] and [`master_pair`].
pub fn master_spline(pair: &Pair, form: Form, angle: f64) -> Result<MasterSpline, TeethError> {
    let teeth = pair.first.body.teeth();
    let placement = placement(teeth, form, angle)?;
    let (mut keyed, shaft_arc, hub_arc) = master_pair(pair, form, placement.tooth)?;
    let turn = placement.turn;
    keyed.first.body = keyed.first.body.turned(turn)?;
    keyed.second.body = keyed.second.body.turned(turn)?;
    let moved = |s: Span| Span {
        radius: s.radius,
        start: s.start + turn,
        end: s.end + turn,
    };
    let middle = placement.middle * (TAU / f64::from(teeth)) + turn;
    Ok(MasterSpline {
        pair: keyed,
        placement,
        middle,
        shaft_arc: moved(shaft_arc),
        hub_arc: moved(hub_arc),
    })
}
