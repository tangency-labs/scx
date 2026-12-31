// Written for solidcorex. Apache-2.0.
//! Where along an edge its touch with a face stands, by the face's own rim (PF12649).
//!
//! **The case.** A round's contact line is tangent to a hole's rim, both on one flat. The rim
//! touches the round there too, and leaves it by the fourth power of the way along (the line leaves
//! the rim by the square, and the round leaves the flat by the square of that): `1e-20` mm at
//! `2.5e-5` mm. No solve of the rim against the round can say where in that stretch the touch is. The hit
//! stood `2.5e-5` mm from the place where the rim meets the line, which the line's own hit on the
//! hole's wall gives to rounding. They are farther apart than the merge joins, so one touch became
//! two points with a short edge between, and the next Boolean, its hit elsewhere in the stretch, a third.
//!
//! **The rule.** That the edge lies on the surface to rounding between two places does not say that it
//! touches there once: a circle that crosses a cylinder's generator at a small angle, in the plane
//! that touches the cylinder along it, touches it at each of its two crossings, and lies within
//! `2e-13` mm between crossings `5e-3` mm apart. So a hit is moved only where the shapes leave room for
//! one touch ([`one_touch`]):
//!
//! - the face is a cylinder, the rim a generator of it, and the edge a circle in the plane that touches
//!   the cylinder along that generator. A point of that plane off the generator is off the
//!   cylinder, so the circle touches the cylinder where it meets the generator and nowhere else;
//! - the circle meets the generator with one direction, their distance there no more than the
//!   rounding of the two points. A circle and its tangent line have that one point in common.
//!
//! All of it is read to the rounding of the stored numbers: what crosses by less is taken as touching.
//! The circle is then proved within [`ON_IT`] of the reach of the surface from the hit to the meeting.
//! Every other hit stays where it was found, beside whatever rim.

use scx_brep::{Edge, EdgeShape, Face};
use scx_curve::{Circle, Curve, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::consts::PARALLEL_ANGLE_RAD;
use scx_num::extent1d::Extent1d;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::{Aim, Cylinder, Surface, curve_surface_gap};

use crate::error::BooleanError;
use crate::guard::{closed_form_curve_origin, coords_rounding, inf_norm};
use crate::returning::unproved;

/// The share of the reach the edge may leave the surface by between the hit and the meeting.
const ON_IT: f64 = 1e-3;

/// Newton steps to the meeting. They only place it: that it is one is measured there.
const STEPS: usize = 4;

/// A touch of an edge with a rim: the parameter and point on each, the edge's first.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Meeting {
    /// On the edge.
    pub(crate) mine: (f64, Point3),
    /// On the rim.
    pub(crate) theirs: (f64, Point3),
}

/// The meeting of `edge` with `rim` of the other side's face `face` that the edge's tangent hit at `t` on
/// that face stands for (see the module), `t2` its foot on the rim; `None` where the hit stays.
pub(crate) fn meeting(
    (edge, t): (Edge<'_>, f64),
    face: Face<'_>,
    (rim, t2): (Edge<'_>, f64),
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Meeting>, BooleanError> {
    let (
        EdgeShape::Curve { curve: a, interval },
        EdgeShape::Curve {
            curve: b,
            interval: over,
        },
    ) = (edge.shape(), rim.shape())
    else {
        return Ok(None);
    };
    place(
        (a, interval, t),
        face.surface(),
        (b, over, t2),
        reach,
        budget,
        stop,
    )
}

/// [`meeting`] on the curves over their intervals and the surface.
fn place(
    (a, interval, t): (&Curve, &Extent1d, f64),
    surface: &Surface,
    (b, over, t2): (&Curve, &Extent1d, f64),
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Meeting>, BooleanError> {
    let (Curve::Circle(round), Surface::Cylinder(wall), Curve::Line(line)) = (a, surface, b) else {
        return Ok(None);
    };
    if !one_touch(round, wall, line) {
        return Ok(None);
    }
    let (Some(oa), Some(ob)) = (closed_form_curve_origin(a), closed_form_curve_origin(b)) else {
        return Ok(None);
    };
    let from = a.point(t);
    // perf: for a tangent hit on a rim alone: up to four steps of three jets each, and one gap
    // search over the stretch where the edge does meet the rim tangent.
    budget.charge(1)?;
    let mut at = (t, t2);
    for _ in 0..STEPS {
        let Some(next) = level(a, at.0, b, at.1) else {
            return Ok(None);
        };
        at = next;
    }
    // Either may end where they meet: a step past its end by rounding is that end.
    let at = (
        at.0.clamp(interval.min(), interval.max()),
        at.1.clamp(over.min(), over.max()),
    );
    let (p, q) = (a.point(at.0), b.point(at.1));
    let rounding = coords_rounding(inf_norm(p).max(inf_norm(q)), inf_norm(oa).max(inf_norm(ob)));
    // Within half the reach every hit of the touch is one place to the merge as it is.
    let here = p.distance(from) <= 0.5 * reach;
    let turn = turned(a, at.0, b, at.1).map(|(turn, _)| turn.length());
    if here || p.distance(q) > rounding || turn.is_none_or(|x| x.is_nan() || x > PARALLEL_ANGLE_RAD)
    {
        return Ok(None);
    }
    let Some(stretch) = Extent1d::new(t.min(at.0), t.max(at.0)) else {
        return Ok(None);
    };
    let bar = ON_IT * reach;
    match curve_surface_gap(a, &stretch, surface, Aim::Against(bar), budget, stop) {
        Ok(gap) if gap.exceeds(bar) == Some(false) => Ok(Some(Meeting {
            mine: (at.0, p),
            theirs: (at.1, q),
        })),
        // Not shown to be on the surface between the two: the hit stays.
        Ok(_) => Ok(None),
        Err(e) => unproved(&e).map(|()| None),
    }
}

/// Whether `line` is a generator of `wall` and `round` lies in the plane that touches `wall` along it, to
/// the rounding of their stored numbers over the circle's size.
fn one_touch(round: &Circle, wall: &Cylinder, line: &Line) -> bool {
    let (c, o, l) = (round.frame().origin(), wall.frame().origin(), line.origin());
    let axis = Vec3::from(wall.frame().z());
    let rounding = coords_rounding(
        inf_norm(c).max(inf_norm(l)),
        inf_norm(o).max(inf_norm(c)).max(inf_norm(l)),
    );
    let out = (l - o) - axis * (l - o).dot(axis);
    let far = out.length();
    let size = round.radius().mm();
    let turned = |v: Vec3, w: Vec3| v.cross(w).length() * size / (v.length() * w.length());
    [
        far - wall.radius().mm(),
        turned(line.direction(), axis),
        turned(out, Vec3::from(round.frame().z())),
        (c - l).dot(out) / far,
    ]
    .iter()
    .all(|off| off.abs() <= rounding)
}

/// The unit tangent of `a` at `s` less that of `b` at `t`, whichever way `b` runs, and the curvature
/// vector of `a` less that of `b`; `None` where a curve stands still.
fn turned(a: &Curve, s: f64, b: &Curve, t: f64) -> Option<(Vec3, Vec3)> {
    let run = |c: &Curve, x: f64| {
        let d = c.jet::<2>(x, Approach::Above).d;
        let speed = d[0].length();
        let way = d[0] / speed;
        (speed > 0.0 && speed.is_finite())
            .then(|| (way, (d[1] - way * d[1].dot(way)) / (speed * speed)))
    };
    let ((u, p), (v, q)) = (run(a, s)?, run(b, t)?);
    let v = if u.dot(v) < 0.0 { -v } else { v };
    Some((u - v, p - q))
}

/// The parameters of `a` near `s` and of `b` near `t` where the two run level: one Newton step on the turn
/// between them along the way they bend apart, and one from there to `b`'s nearest point. `None` where
/// they bend alike.
fn level(a: &Curve, s: f64, b: &Curve, t: f64) -> Option<(f64, f64)> {
    let (turn, bend) = turned(a, s, b, t)?;
    let along = turn.dot(bend) / bend.dot(bend);
    let s = s - along / a.jet::<1>(s, Approach::Above).d[0].length();
    let on = b.jet::<1>(t, Approach::Above);
    let v = on.d[0];
    let t = t + (a.point(s) - on.point).dot(v) / v.dot(v);
    (s.is_finite() && t.is_finite()).then_some((s, t))
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use scx_curve::{Circle, Curve, Ellipse, Line};
    use scx_num::budget::{Budget, Stop};
    use scx_num::extent1d::Extent1d;
    use scx_num::fmath;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector3d::{Point3, Vec3};

    use scx_surface::{Cylinder, Surface};

    use super::{Meeting, level, place};

    /// A line and a circle of radius 5 that touches it: from up to 0.01 mm along, four steps end where
    /// they touch, whichever way either runs. A line beside a line has no such place.
    #[test]
    fn the_steps_end_where_a_line_touches_a_circle() {
        let line = |way: f64| {
            let at = Point3::new(20.0, 0.5, 5.0);
            Curve::Line(Line::new(at, Vec3::new(43.0 * way, 0.0, 0.0)).unwrap())
        };
        let frame = Frame::new(
            Point3::new(20.0, 5.5, 5.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(0.0, -1.0, 0.0),
        )
        .unwrap();
        let round = Circle::new(frame, Length::from_mm(5.0), Sense::Forward).unwrap();
        let round = Curve::Circle(round);
        for way in [1.0, -1.0] {
            for off in [1e-2, 2.5e-5, -2e-5, -1e-2] {
                let mut at: (f64, f64) = (off / 5.0, way * off / 43.0);
                for _ in 0..super::STEPS {
                    at = level(&round, at.0, &line(way), at.1).unwrap();
                }
                let (s, t) = at;
                assert!(s.abs().max(t.abs()) < 1e-14, "{way} {off}: {s} {t}");
            }
            assert_eq!(level(&line(1.0), 0.0, &line(way), 0.0), None);
        }
    }

    /// The cylinder of radius 1 about x at height 1, which stands on `z = 0` along x.
    fn wall() -> Surface {
        let frame = Frame::new(
            Point3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, -1.0),
        )
        .unwrap();
        Surface::Cylinder(Cylinder::new(frame, Length::from_mm(1.0), Sense::Forward).unwrap())
    }

    /// `(5 sin t, 5 (cos t - cos h), 0)`: over the line `y = 0` between `-h` and `h`.
    fn arch(h: f64) -> Curve {
        let frame = Frame::new(
            Point3::new(0.0, -5.0 * fmath::cos(h), 0.0),
            Vec3::new(0.0, 0.0, -1.0),
            Vec3::new(0.0, 1.0, 0.0),
        )
        .unwrap();
        Curve::Circle(Circle::new(frame, Length::from_mm(5.0), Sense::Forward).unwrap())
    }

    /// Where the hit of `edge` at `t` on [`wall`] goes beside `rim`, its foot there at `t2`.
    fn placed(edge: &Curve, t: f64, rim: &Curve, t2: f64) -> Option<Meeting> {
        let over = Extent1d::new(-10.0, 10.0).unwrap();
        let (edge, rim) = ((edge, &over, t), (rim, &over, t2));
        place(
            edge,
            &wall(),
            rim,
            1e-5,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
    }

    /// The generator `y = z = 0`.
    fn generator() -> Curve {
        let at = Point3::new(0.0, 0.0, 0.0);
        Curve::Line(Line::new(at, Vec3::new(1.0, 0.0, 0.0)).unwrap())
    }

    /// The circle touches the generator, and so the cylinder, at 0 alone: hits beside it go there.
    #[test]
    fn a_circle_that_touches_the_generator_touches_once() {
        for t in [5e-6, -4e-6] {
            let made = placed(&arch(0.0), t, &generator(), 5.0 * t).unwrap();
            assert!(made.mine.0.abs() < 1e-14 && made.theirs.0.abs() < 1e-14);
        }
    }

    /// Two touches `5e-3` mm apart, the circle within `2e-13` mm of the cylinder between them: both stay.
    /// Beside the generator, which the circle crosses at each, and beside the rim of the plane
    /// `y = tan(h) (x + 5 sin h)`, an ellipse tangent to the circle at `-h` and `2.5e-6` mm from the
    /// touch at `h`, inside the reach.
    #[test]
    fn two_touches_close_together_both_stay() {
        let h = 5e-4;
        let (sin, cos) = (fmath::sin(h), fmath::cos(h));
        let edge = arch(h);
        for t in [h, -h] {
            assert_eq!(placed(&edge, t, &generator(), 5.0 * fmath::sin(t)), None);
        }
        // the centre (-5 sin h, 0, 1), one way down by 1, the other along (cot h, 1, 0)
        let long = Vec3::new(cos / sin, 1.0, 0.0);
        let frame = Frame::new(
            Point3::new(-5.0 * sin, 0.0, 1.0),
            Vec3::new(0.0, 0.0, -1.0).cross(long),
            Vec3::new(0.0, 0.0, -1.0),
        )
        .unwrap();
        let (down, along) = (Length::from_mm(1.0), Length::from_mm(long.length()));
        let rim = Curve::Ellipse(Ellipse::new(frame, down, along, Sense::Forward).unwrap());
        let t2 = 10.0 * sin * sin * cos;
        assert!(rim.point(0.0).distance(edge.point(-h)) < 1e-12);
        assert!(rim.point(t2).distance(edge.point(h)) < 1e-5);
        assert_eq!(placed(&edge, h, &rim, t2), None);
        assert_eq!(placed(&edge, -h, &rim, 0.0), None);
    }
}
