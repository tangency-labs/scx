// Written for solidcorex. Apache-2.0.
//! A surface read as a revolution together with its turn's angle ([`Turning`], row PF6060): what
//! a closed form needs that is told in angles about an axis, asked of a revolution's record and
//! of its NURBS image alike.

use std::borrow::Cow;
use std::sync::Arc;

use scx_curve::Curve;
use scx_curve::arcs::Arcs;
use scx_num::certified::gamma;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

use super::NurbsRevolution;
use crate::Surface;
use crate::procedural::{Definition, Profile, Revolution, TURN};

const TAU: f64 = core::f64::consts::TAU;

/// A surface read as a revolution, and its turning parameter as an angle about the axis.
#[derive(Debug, Clone)]
pub struct Turning<'a> {
    /// The revolution: a procedural record's own, or the one of a net's row at the start of its
    /// turn.
    pub revolution: Cow<'a, Revolution>,
    /// How far (mm) the surface may stand from it at one angle and one generator parameter:
    /// 0 for a record.
    pub gap: f64,
    /// The parameter that turns.
    pub axis: ParamAxis,
    round: Round,
}

#[derive(Debug, Clone)]
enum Round {
    /// A record's turn, a period of 1 in quarter arcs.
    Record(Arcs),
    /// A net's: the arcs of its row, one after another, and its period where it has one.
    Net {
        arcs: Vec<NetArc>,
        period: Option<f64>,
    },
}

/// One rational quadratic arc of a net's row.
#[derive(Debug, Clone, Copy)]
struct NetArc {
    /// Its parameters.
    range: Extent1d,
    /// The angle it starts at, from the row's first point, and the angle it turns.
    start: f64,
    sweep: f64,
    /// Its homogeneous points `(w x, w y)`, `x` along its own first radius.
    points: [[f64; 2]; 3],
}

impl NetArc {
    /// The angle at `t`, from the row's first point.
    fn angle(&self, t: f64) -> f64 {
        let s = ((t - self.range.min()) / self.range.length()).clamp(0.0, 1.0);
        let r = 1.0 - s;
        let [[ax, ay], [bx, by], [cx, cy]] = self.points;
        let at = |a: f64, b: f64, c: f64| r * r * a + 2.0 * r * s * b + s * s * c;
        let (x, y) = (at(ax, bx, cx), at(ay, by, cy));
        self.start + fmath::atan2(y, x).clamp(0.0, self.sweep)
    }

    /// The parameter at an `angle` within the arc.
    fn parameter(&self, angle: f64) -> f64 {
        let (sin, cos) = {
            let a = (angle - self.start).clamp(0.0, self.sweep);
            (fmath::sin(a), fmath::cos(a))
        };
        // The point's part square to the radius at `angle` is nought: from at most 0 at the
        // start to at least 0 at the end, a quadratic of one root in between. With `m` its
        // ratio `s / (1 - s)`, `c m^2 + 2 b m + a = 0`, `a <= 0 <= c`.
        let [a, b, c] = self.points.map(|[x, y]| y * cos - x * sin);
        let (a, c) = (a.min(0.0), c.max(0.0));
        let root = (b * b - a * c).max(0.0).sqrt();
        // s = m / (1 + m), each form without a difference of like terms
        let s = if b >= 0.0 {
            -a / (b + root - a)
        } else {
            (root - b) / (root - b + c)
        };
        let s = if s.is_finite() {
            s.clamp(0.0, 1.0)
        } else {
            0.0
        };
        self.range.min() + s * self.range.length()
    }
}

impl Turning<'_> {
    /// The angle of the turning parameter `t` about the revolution's axis, right-handed from its
    /// generator, in radians; a period of the parameter is a whole turn.
    #[must_use]
    pub fn angle(&self, t: f64) -> f64 {
        match &self.round {
            Round::Record(turn) => turn.angle(t),
            Round::Net { arcs, period } => {
                let (Some(first), Some(last)) = (arcs.first(), arcs.last()) else {
                    return f64::NAN;
                };
                let turns = match period {
                    Some(p) if t < first.range.min() || t > last.range.max() => {
                        ((t - first.range.min()) / p).floor()
                    }
                    _ => 0.0,
                };
                let own = t - turns * period.unwrap_or(0.0);
                let arc = arcs.iter().find(|a| own <= a.range.max()).unwrap_or(last);
                turns * TAU + arc.angle(own)
            }
        }
    }

    /// The turning parameter at `angle`, [`Turning::angle`]'s inverse; held to the ends of a net
    /// that is not periodic.
    #[must_use]
    pub fn parameter(&self, angle: f64) -> f64 {
        match &self.round {
            Round::Record(turn) => turn.parameter(angle),
            Round::Net { arcs, period } => {
                let Some(last) = arcs.last() else {
                    return f64::NAN;
                };
                let turns = match period {
                    Some(_) if !(0.0..=TAU).contains(&angle) => (angle / TAU).floor(),
                    _ => 0.0,
                };
                let own = angle - turns * TAU;
                let arc = arcs
                    .iter()
                    .find(|a| own <= a.start + a.sweep)
                    .unwrap_or(last);
                turns * period.unwrap_or(0.0) + arc.parameter(own)
            }
        }
    }

    /// The same reading over the part `v` of the generator's range, its parameters kept: what
    /// two patches of one surface, cut from it at different `v`, are compared on. The cut's
    /// rounding is counted in the gap. `None` where `v` reaches past the range or the generator
    /// has no net of positive weights.
    #[must_use]
    pub fn over(&self, v: Extent1d) -> Option<Self> {
        let r = &self.revolution;
        if v == r.range() {
            return Some(self.clone());
        }
        let whole = r.generator_nurbs()?;
        let cut = whole.trimmed(v).ok()?;
        // Each cut takes `degree` means of neighbours, a factor and two products and a sum
        // each, on points and weights alike; with weights above 0 a point is then off by at
        // most twice that share of the farthest control point's distance.
        let most = |w: Option<&[f64]>| w.is_none_or(|w| w.iter().all(|&w| w > 0.0));
        if !most(whole.weights()) || !most(cut.weights()) {
            return None;
        }
        let far = whole
            .points()
            .iter()
            .map(|&p| (Point3::from_array(p) - Point3::ORIGIN).length())
            .fold(0.0_f64, f64::max);
        let rounded = 3.0 * gamma(16 * whole.degree()) * far;
        let cut = Profile::new(&Curve::Nurbs(Arc::new(cut)), v).ok()?;
        let revolution = Revolution::checked(cut, r.origin(), r.axis()).ok()?;
        Some(Turning {
            revolution: Cow::Owned(revolution),
            gap: self.gap + rounded,
            axis: self.axis,
            round: self.round.clone(),
        })
    }

    /// The surface's `uv` at the turning parameter `t` and the generator's `v`.
    #[must_use]
    pub fn uv(&self, t: f64, v: f64) -> Point2 {
        match self.axis {
            ParamAxis::U => Point2::new(t, v),
            ParamAxis::V => Point2::new(v, t),
        }
    }
}

/// `surface` read as a revolution with its turn's angle: a procedural revolution as it is, a
/// NURBS net within [`RECOGNISED`](super::RECOGNISED) of one ([`super::net_revolution`]'s
/// reading, turning along `u` or along `v`); `None` for every other surface. Nothing is sampled.
#[must_use]
pub fn turning(surface: &Surface) -> Option<Turning<'_>> {
    match surface {
        Surface::Procedural(p) => match p.definition() {
            Definition::Revolution(r) => Some(Turning {
                revolution: Cow::Borrowed(r),
                gap: 0.0,
                axis: ParamAxis::U,
                round: Round::Record(TURN),
            }),
            _ => None,
        },
        Surface::Nurbs(n) => {
            let of = |n: &NurbsSurface<3>, axis, period| {
                let r = NurbsRevolution::of(n)?;
                Some(Turning {
                    revolution: Cow::Owned(r.revolution().ok()?),
                    gap: r.slack,
                    axis,
                    round: Round::Net {
                        arcs: arcs(&r, n)?,
                        period,
                    },
                })
            };
            of(n, ParamAxis::U, n.period(ParamAxis::U)).or_else(|| {
                // perf: the swapped net is a copy of the net, made only where `v` is of degree 2
                // and the `u` reading found no turn.
                (n.degree(ParamAxis::V) == 2)
                    .then(|| of(&n.swapped(), ParamAxis::V, n.period(ParamAxis::V)))?
            })
        }
        _ => None,
    }
}

/// The arcs of the row `r` read of `n`, which turns along `u`: each less than half a turn
/// (`one_circle`).
fn arcs(r: &NurbsRevolution, n: &NurbsSurface<3>) -> Option<Vec<NetArc>> {
    let mut knots = n.knot_vector(ParamAxis::U).knots().to_vec();
    knots.dedup();
    let mut out = Vec::with_capacity(knots.len());
    let mut start = 0.0;
    let rows = r.rows.windows(3).step_by(2);
    let ratios = r.ratios.windows(3).step_by(2);
    if knots.len() != rows.len() + 1 {
        return None;
    }
    for ((k, p), w) in knots.windows(2).zip(rows).zip(ratios) {
        let (&[k0, k1], &[p0, p1, p2], &[w0, w1, w2]) = (k, p, w) else {
            return None;
        };
        let x = p0.normalized()?.as_vec();
        let y = r.z.cross(x);
        let sweep = fmath::atan2(p2.dot(y), p2.dot(x));
        out.push(NetArc {
            range: Extent1d::new(k0, k1)?,
            start,
            sweep,
            points: [(p0, w0), (p1, w1), (p2, w2)].map(|(p, w)| [p.dot(x) * w, p.dot(y) * w]),
        });
        start += sweep;
    }
    Some(out)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::panic)]

    use scx_curve::Line;
    use scx_num::extent2d::Extent2d;
    use scx_num::vector3d::Vec3;

    use super::*;
    use crate::Procedural;

    /// A cone's wall off the origin about a leaning axis, as a record.
    fn wall() -> Surface {
        let (o, z) = (Point3::new(3.0, -2.0, 7.0), Vec3::new(0.3, -0.2, 0.9));
        let x = z.cross(Vec3::Y).normalized().unwrap().as_vec();
        let line = Line::through(o + x * 2.0, o + x * 5.0 + z * 4.0).unwrap();
        let r = Revolution::new(&Curve::Line(line), Extent1d::new(0.0, 1.0).unwrap(), o, z);
        Surface::Procedural(Arc::new(Procedural::new(r.unwrap()).unwrap()))
    }

    /// A record and its images over a whole turn, a turn from elsewhere and a part of one, along
    /// `u` and along `v`: the angle is the one the surface's own point stands at, a turn grows by
    /// a whole angle, and the parameter is the angle's.
    #[test]
    fn a_turn_s_angle_is_its_point_s() {
        let s = wall();
        let image = |lo: f64, hi: f64| {
            s.to_nurbs(&Extent2d::from_bounds(lo, 0.0, hi, 1.0).unwrap())
                .unwrap()
        };
        let whole = image(0.0, 1.0);
        let closed = whole.clone().with_period(ParamAxis::U).unwrap();
        for (n, lo, hi) in [
            (whole.clone(), 0.0, 1.0),
            (whole.swapped(), 0.0, 1.0),
            (closed, -1.0, 2.0),
            (image(0.3, 1.3), 0.3, 1.3),
            (image(0.1, 0.35), 0.1, 0.35),
        ] {
            let s = Surface::Nurbs(Arc::new(n));
            let read = turning(&s).expect("a revolution");
            let r = &read.revolution;
            let z = r.axis().as_vec();
            let radial = |p: Point3| {
                let d = p - r.origin();
                d - z * d.dot(z)
            };
            // the angle from the generator, where the record starts
            let from = if hi > 1.5 { 0.0 } else { lo };
            let start = radial(s.point(read.uv(from, 0.5)));
            let mut last = f64::NEG_INFINITY;
            for i in 0..=64 {
                let t = lo + (hi - lo) * f64::from(i) / 64.0;
                let a = read.angle(t);
                assert!(a > last, "{a} after {last} at {t}");
                last = a;
                let to = radial(s.point(read.uv(t, 0.5)));
                let (x, y) = (start.dot(to), z.dot(start.cross(to)));
                let off = fmath::atan2(y, x) - a;
                let off = off - TAU * (off / TAU).round();
                assert!(off.abs() < 1e-12, "{off} at {t}");
                assert!((read.parameter(a) - t).abs() < 1e-12, "{t}");
            }
            if hi > 1.5 {
                assert!((read.angle(1.25) - read.angle(0.25) - TAU).abs() < 1e-12);
            }
        }
        assert!(turning(&s).is_some_and(|r| r.gap == 0.0));
    }

    /// A generator climbs its axis where every leg of its control polygon does, up or down, by
    /// the least leg's share; one that turns back in height or runs level does not.
    #[test]
    fn a_generator_that_turns_back_or_runs_level_does_not_climb() {
        let of = |points: &[(f64, f64)]| {
            let n = scx_nurbs::NurbsCurve::new(
                scx_nurbs::KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
                points.iter().map(|&(r, h)| [r, 0.0, h]).collect(),
                None,
            )
            .unwrap();
            let whole = Extent1d::new(0.0, 1.0).unwrap();
            let c = Curve::Nurbs(Arc::new(n));
            let r = Revolution::new(&c, whole, Point3::ORIGIN, Vec3::Z).unwrap();
            crate::climb(&r)
        };
        let up = of(&[(2.0, 0.0), (5.0, 4.0), (5.0, 9.0)]).expect("climbs");
        assert!((up.least - 0.8).abs() < 1e-12 && up.sense > 0.0, "{up:?}");
        assert!((up.far - 106f64.sqrt()).abs() < 1e-12, "{up:?}");
        let down = of(&[(5.0, 9.0), (5.0, 4.0), (2.0, 0.0)]).expect("climbs");
        assert!(
            (down.least - 0.8).abs() < 1e-12 && down.sense < 0.0,
            "{down:?}"
        );
        assert!(of(&[(5.0, 2.0), (3.0, -0.5), (3.0, 0.0)]).is_none());
        assert!(of(&[(2.0, 1.0), (4.0, 1.0), (5.0, 3.0)]).is_none());
    }
}
