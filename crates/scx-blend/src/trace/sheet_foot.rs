// Written for solidcorex. Apache-2.0.
//! Feet on the side of the wall a round's edge lies on (row `PF7381`).
//!
//! The nearest point of a support is the ball's foot on it only while the support has one
//! side there. A wall that turns round a thin part's tip holds both of the part's sides (a
//! closed profile swept to one wall), and past some size the other side is the nearer: the
//! ball was then rolled along the far side, where it found a round of the wrong wall, or
//! none, and a bound on the radius that is not this edge's. The ball meant is the one that
//! continues the last: [`centre`] solves its two feet and its centre together from the last
//! feet.
//!
//! A first ball has no last one. It is grown from the edge, where a ball of no size touches
//! both faces at the edge's own point, to its size in steps, each started from the one
//! before: [`GROWN`] equal ones in [`first_feet`] for the first station; `end_ball`'s own
//! growth, which can halve a step, for an end of the centre curve.

use scx_curve::{Curve, Line};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::blend::{Blend, Section, Size, Support};
use scx_surface::{Definition, Surface};

use crate::trace::sections::SETTLED;

/// The steps a ball is grown in. Each starts Newton's search only, which corrects it.
pub(super) const GROWN: u32 = 8;

/// Whether `s` is a swept wall, which can turn round a part's tip.
pub(super) fn swept_wall(s: &Surface) -> bool {
    matches!(s, Surface::Procedural(p) if matches!(p.definition(), Definition::Sweep(_)))
}

/// Whether one of `supports` is a [`swept_wall`].
pub(super) fn swept(supports: &[Support; 2]) -> bool {
    supports.iter().any(|s| swept_wall(s.surface()))
}

/// The radius of the ball held at offsets `o` off `supports`, where [`centre`] solves it:
/// beside a swept wall, both offsets the same.
pub(super) fn one_ball(supports: &[Support; 2], [o0, o1]: [f64; 2]) -> Option<f64> {
    (o0 == o1 && swept(supports)).then_some(o0)
}

/// The centre, on the plane through `a` normal to `n`, of the ball of `radius` touching both
/// `supports`, and the centre curve's unit tangent there (`m0 x m1`): Newton on both feet at
/// once from the last ones `uv`, which it moves to its own. `None` where it does not settle
/// within `aim`.
///
/// Feet dropped from a guessed centre, each on its own, do not continue the last ones here:
/// where the ball is nearly as wide as the wall's bend at the tip, the foot moves much farther
/// than the centre does, and the drop went over to the tip's other side.
pub(super) fn centre(
    supports: &[Support; 2],
    uv: &mut [Point2; 2],
    radius: f64,
    (a, n): (Point3, Vec3),
    aim: f64,
) -> Option<(Point3, Vec3)> {
    let plane = Curve::Line(Line::new(a, n).ok()?);
    let ball = Blend::new(
        supports.clone(),
        plane,
        Size::Constant(Length::from_mm(radius)),
        Section::Circle,
    )
    .ok()?;
    let near = ball.feet_settled_from(0.0, *uv).ok()?;
    if near.residual.is_nan() || near.residual > aim {
        return None;
    }
    let mut normals = [Vec3::ZERO; 2];
    for ((slot, s), at) in normals.iter_mut().zip(supports).zip(near.uv) {
        *slot = s.surface().normal(at, [Approach::Above; 2])?.as_vec() * s.side().sign();
    }
    let [m0, m1] = normals;
    let tangent = m0.cross(m1).normalized()?.as_vec();
    *uv = near.uv;
    Some((near.centre, tangent))
}

/// The feet at `t` of the ball of `blend`, grown from the feet `from` of the edge's own
/// point: `None` where a support is no swept wall, the section is no circle of one radius, or a
/// step does not settle (within [`SETTLED`] of `tol`). `far` is where the caller would start
/// the ball itself, which says how the first step sets out.
pub(super) fn first_feet(
    blend: &Blend,
    t: f64,
    [from, far]: [[Point2; 2]; 2],
    tol: f64,
) -> Option<[Point2; 2]> {
    let Size::Constant(radius) = blend.size() else {
        return None;
    };
    if blend.section() != Section::Circle || !swept(blend.supports()) {
        return None;
    }
    // the first step sets out along each face as the ball's own start does, as far as its
    // share of that way, measured on the face
    let mut last = from;
    let mut start = from;
    for (((slot, s), a), b) in start.iter_mut().zip(blend.supports()).zip(from).zip(far) {
        *slot = toward(s.surface(), a, b)?;
    }
    for i in 1..=GROWN {
        let size = Size::Constant(*radius * (f64::from(i) / f64::from(GROWN)));
        let ball = Blend::new(
            blend.supports().clone(),
            blend.spine().clone(),
            size,
            Section::Circle,
        )
        .ok()?;
        let near = ball.feet_from(t, start).ok()?;
        if near.residual.is_nan() || near.residual > SETTLED * tol {
            return None;
        }
        // the next starts as far on again
        for ((slot, now), was) in start.iter_mut().zip(near.uv).zip(last) {
            *slot = now + (now - was);
        }
        last = near.uv;
    }
    Some(last)
}

/// The point of `s` a [`GROWN`]th of the way from `a` toward `b` in space, by the tangent
/// plane at `a`; `None` where there is none.
fn toward(s: &Surface, a: Point2, b: Point2) -> Option<Point2> {
    let j = s.jet::<1>(a, [Approach::Above; 2]);
    let (su, sv) = (j.get(1, 0)?, j.get(0, 1)?);
    let step = (s.point(b) - s.point(a)) * (1.0 / f64::from(GROWN));
    let (e, f, g) = (su.dot(su), su.dot(sv), sv.dot(sv));
    let det = e * g - f * f;
    let (gu, gv) = (su.dot(step), sv.dot(step));
    let at = Point2::new(a.x + (g * gu - f * gv) / det, a.y + (e * gv - f * gu) / det);
    (at.x.is_finite() && at.y.is_finite()).then_some(at)
}
