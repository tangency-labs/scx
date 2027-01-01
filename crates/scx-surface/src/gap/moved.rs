// Written for solidcorex. Apache-2.0.
//! Two curves moved together to the origin, for [`curve_curve_gap`](super::curve_curve_gap)
//! (row PF13336). A distance does not change when both curves are moved alike, but its rounding
//! does: read in the coordinates of a part 10,000 mm out it is known to a few times 1e-12, and the
//! searches that ask for a width below their floor there never met it. The move itself is exact but
//! for the rounding of each moved coordinate, which is stated ([`Pair::off`]).

use std::sync::Arc;

use scx_curve::{Circle, Curve, Ellipse, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::vector3d::Point3;
use scx_nurbs::less_point;

use super::{Bracket, GapError, Short};

/// A curve and the parameters it is read over.
type Over<'a> = (&'a Curve, (f64, f64));

/// Two curves moved alike, on their own parameters.
pub(super) struct Pair {
    pub a: Curve,
    pub b: Curve,
    /// How far a point of one and a point of the other may lie, together, from their exact
    /// places: their distance is changed by no more.
    pub off: f64,
}

/// `a` and `b` moved so that the middle of `a`'s ends and midpoint is the origin. `None` where
/// that leaves more than a quarter of the coordinates of `a` (it stands there already, or is as
/// large as it is far), for a parabola or a hyperbola, for a spline asked past its domain, where
/// the rounding of its moved points is not bounded by theirs ([`in_domain`]), or where a moved
/// curve cannot be made.
///
/// # Errors
///
/// [`GapError::Undecided`] where `stop` is set, or `budget` cannot pay a unit for each
/// [`A_UNIT`] control points of a curve to be copied; both are read before the copy.
pub(super) fn pair(
    (a, a_over): Over<'_>,
    (b, b_over): Over<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Pair>, GapError> {
    if !(in_domain(a, a_over) && in_domain(b, b_over)) {
        return Ok(None);
    }
    let ends = [a_over.0, f64::midpoint(a_over.0, a_over.1), a_over.1].map(|t| a.point(t));
    let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    for p in ends {
        for ((l, h), x) in lo.iter_mut().zip(&mut hi).zip([p.x, p.y, p.z]) {
            *l = l.min(x);
            *h = h.max(x);
        }
    }
    let mut c = lo;
    for (c, h) in c.iter_mut().zip(hi) {
        *c = f64::midpoint(*c, h);
    }
    let (mut far, mut size) = (0.0_f64, 0.0_f64);
    for ((l, h), c) in lo.iter().zip(&hi).zip(c) {
        far = far.max(l.abs()).max(h.abs());
        size = size.max(h - c).max(c - l);
    }
    if !(far.is_finite() && size <= 0.25 * far) {
        return Ok(None);
    }
    let undecided = |why| GapError::Undecided {
        reached: Bracket {
            lower: 0.0,
            upper: f64::INFINITY,
        },
        why,
    };
    stop.check().map_err(|_| undecided(Short::Stopped))?;
    let units = copied(a, a_over).saturating_add(copied(b, b_over));
    budget
        .charge(units)
        .map_err(|e| undecided(Short::Exhausted(e)))?;
    let (Some((a, off_a)), Some((b, off_b))) = (less(a, a_over, c), less(b, b_over, c)) else {
        return Ok(None);
    };
    let off = (off_a + off_b).next_up();
    let off = if off_a == 0.0 && off_b == 0.0 {
        0.0
    } else {
        off
    };
    Ok(off.is_finite().then_some(Pair { a, b, off }))
}

/// Whether `curve` over `[lo, hi]` stays in its domain where it is a spline: there each point is a
/// mean of the control points, so it is moved from its exact place by no more than one of them.
/// Past the domain the end piece goes on, and what each point is off grows with the way out.
fn in_domain(curve: &Curve, (lo, hi): (f64, f64)) -> bool {
    match curve {
        Curve::Nurbs(n) => {
            let d = n.domain();
            d.min() <= lo && hi <= d.max()
        }
        _ => true,
    }
}

/// The control points copied for a budget unit: a unit is a point of a search, a curve's
/// evaluation and a few bounds.
const A_UNIT: usize = 64;

/// The units [`less`] is charged, one for a curve without control points.
fn copied(curve: &Curve, (lo, hi): (f64, f64)) -> u64 {
    match curve {
        Curve::Nurbs(n) => {
            u64::try_from(n.spans_over(lo, hi).2.div_ceil(A_UNIT)).unwrap_or(u64::MAX)
        }
        _ => 1,
    }
}

/// `curve` over `[lo, hi]` less `c`, and how far a point of it may lie from its exact place.
fn less(curve: &Curve, (lo, hi): (f64, f64), c: [f64; 3]) -> Option<(Curve, f64)> {
    let place = |o: Point3| {
        let (to, off) = less_point([o.x, o.y, o.z], None, c);
        (Point3::from(to), off)
    };
    let frame = |f: &Frame| {
        let (to, off) = place(f.origin());
        let moved = Frame::from_axes(to, *f.x(), *f.z()).ok()?;
        Some((moved, off))
    };
    match curve {
        Curve::Line(l) => {
            let (to, off) = place(l.origin());
            Some((Line::new(to, l.direction()).ok()?.into(), off))
        }
        Curve::Circle(k) => {
            let (f, off) = frame(k.frame())?;
            Some((Circle::new(f, k.radius(), k.sense()).ok()?.into(), off))
        }
        Curve::Ellipse(e) => {
            let (f, off) = frame(e.frame())?;
            let moved = Ellipse::new(f, e.semi_x(), e.semi_y(), e.sense()).ok()?;
            Some((moved.into(), off))
        }
        Curve::Nurbs(n) => {
            let (moved, off) = n.less_over(c, lo, hi).ok()?;
            Some((Curve::Nurbs(Arc::new(moved)), off))
        }
        _ => None,
    }
}
