// Written for solidcorex. Apache-2.0.
//! The line of a support's net that a round's rail runs along (issue 3647), read for what it costs.
//!
//! The rail comes as a fit, and where it touches the support is known: the support's own contact curve
//! at the rail's two ends says along which parameter it runs, in which sense, and at which value of the
//! other. So there is one line to look at, and no search. In this order:
//!
//! 1. The line has to cover the rail at the rail's own parameter, and to have fewer knots there than the
//!    fit: two looks in a sorted list.
//! 2. It has to pass within the tolerance of the fit at the rail's ends and middle: up to two sets of three
//!    points, first for the net's nearer side, then for the contact's own value. Three points prove nothing
//!    between them: they only turn away what is no such line, and the caller proves the rest.
//! 3. Its control points are read, `degree + 1` of the net's for each, 64 of the net's for a unit, paid for
//!    before they are read.
//!
//! Neither the length of the fit nor that of the net outside the rail is walked.

use scx_num::extent1d::Extent1d;
use scx_num::vector2d::Point2;
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

/// How many of the net's control points a unit pays for.
const POINTS: usize = 64;

/// The line of `net` along which `fit` runs over `over`, on the fit's parameter and over no more of it than
/// the fit's domain; `ends` are the contact's places on the net at `over`'s two ends. `None` where there is
/// none (module docs). `pay` is asked for units before what they pay for, and where it polls a stop it is
/// what sees one.
///
/// # Errors
///
/// Those of `pay`.
pub(crate) fn beside<E>(
    net: &NurbsSurface<3>,
    fit: &NurbsCurve<3>,
    over: Extent1d,
    ends: [Point2; 2],
    tol: f64,
    pay: &mut dyn FnMut(u64) -> Result<(), E>,
) -> Result<Option<NurbsCurve<3>>, E> {
    pay(1)?;
    let Some(line) = Line::told(net, fit, over, ends, tol) else {
        return Ok(None);
    };
    line.read(net, pay)
}

/// One line of a net, not yet read.
struct Line {
    /// The parameter that stays, and its value.
    axis: ParamAxis,
    at: f64,
    /// Whether the rail runs against the other parameter, which is then its own negated.
    back: bool,
    /// What is read of the other parameter.
    part: Extent1d,
}

impl Line {
    /// Steps 1 and 2 of the module docs.
    fn told(
        net: &NurbsSurface<3>,
        fit: &NurbsCurve<3>,
        over: Extent1d,
        [a, b]: [Point2; 2],
        tol: f64,
    ) -> Option<Self> {
        let d = b - a;
        // which of the two it runs along, by the share of the net's domain it covers
        let size = net.domain();
        let share = [
            d.x / size.x_interval().length(),
            d.y / size.y_interval().length(),
        ];
        let along_u = share[0].abs() > share[1].abs();
        let (axis, other, at, run) = if along_u {
            (ParamAxis::V, ParamAxis::U, a.y, d.x)
        } else {
            (ParamAxis::U, ParamAxis::V, a.x, d.y)
        };
        if !(run != 0.0 && run.is_finite() && at.is_finite()) {
            return None;
        }
        let back = run < 0.0;
        let turned = |x: Extent1d| {
            if back {
                Extent1d::new(-x.max(), -x.min())
            } else {
                Some(x)
            }
        };
        let dom = net.knot_vector(other).domain();
        let (whole, own) = (turned(fit.domain())?, turned(over)?);
        if !(own.min() >= dom.min() && own.max() <= dom.max()) {
            return None;
        }
        let part = whole.intersect(dom)?;
        let kv = net.knot_vector(other);
        let inside = kv
            .knots()
            .partition_point(|&k| k < part.max())
            .saturating_sub(kv.knots().partition_point(|&k| k <= part.min()));
        if inside + 2 * (kv.degree() + 1) >= fit.knots().len() {
            return None;
        }
        // a rail on a side of the net is that side
        let sides = net.knot_vector(axis).domain();
        let side = if at - sides.min() <= sides.max() - at {
            sides.min()
        } else {
            sides.max()
        };
        let passes = |f: f64| {
            [over.min(), over.mid(), over.max()].iter().all(|&t| {
                let s = if back { -t } else { t };
                let uv = if along_u { [s, f] } else { [f, s] };
                let on = net.point(
                    uv,
                    [
                        inward(net, ParamAxis::U, uv[0]),
                        inward(net, ParamAxis::V, uv[1]),
                    ],
                );
                match (on, fit.point(t, Approach::Below)) {
                    (Ok([x, y, z]), Ok([p, q, r])) => {
                        scx_num::fmath::hypot(scx_num::fmath::hypot(x - p, y - q), z - r) <= tol
                    }
                    _ => false,
                }
            })
        };
        let at = [side, at.clamp(sides.min(), sides.max())]
            .into_iter()
            .find(|&f| passes(f))?;
        Some(Self {
            axis,
            at,
            back,
            part,
        })
    }

    /// Step 3.
    fn read<E>(
        &self,
        net: &NurbsSurface<3>,
        pay: &mut dyn FnMut(u64) -> Result<(), E>,
    ) -> Result<Option<NurbsCurve<3>>, E> {
        let other = match self.axis {
            ParamAxis::U => ParamAxis::V,
            ParamAxis::V => ParamAxis::U,
        };
        let kv = net.knot_vector(other);
        let (dom, part) = (kv.domain(), self.part);
        let Ok(across) =
            (net.knot_vector(self.axis)).basis(self.at, inward(net, self.axis, self.at))
        else {
            return Ok(None);
        };
        // the pieces that meet the part, and the next one where an end of it is a knot inside the domain, so
        // that the cut there leaves a clamped end
        let from = if part.min() > dom.min() {
            Approach::Below
        } else {
            Approach::Above
        };
        let to = if part.max() < dom.max() {
            Approach::Above
        } else {
            Approach::Below
        };
        let (Ok(first), Ok(last)) = (kv.span(part.min(), from), kv.span(part.max(), to)) else {
            return Ok(None);
        };
        let p = kv.degree();
        let (first, n) = (first - p, last + p + 1 - first);
        let (weights, stored) = (
            net.weights(),
            net.weighted_points().unwrap_or_else(|| net.points()),
        );
        let (mut points, mut sums) = (Vec::new(), Vec::new());
        let rows = across.values().len();
        let step = (POINTS / rows).max(1);
        let mut j = 0;
        while j < n {
            pay(1)?;
            for j in j..n.min(j + step) {
                let (mut point, mut sum) = ([0.0; 3], 0.0);
                for (i, &b) in across.values().iter().enumerate() {
                    let (row, col) = match self.axis {
                        ParamAxis::U => (across.first() + i, first + j),
                        ParamAxis::V => (first + j, across.first() + i),
                    };
                    let Some(q) = stored.get(row, col) else {
                        return Ok(None);
                    };
                    for (x, q) in point.iter_mut().zip(q) {
                        *x += b * q;
                    }
                    sum += b * weights
                        .and_then(|w| w.get(row, col))
                        .copied()
                        .unwrap_or(1.0);
                }
                points.push(point);
                sums.push(sum);
            }
            j += step;
        }
        let Some(knots) = kv.knots().get(first..first + n + p + 1) else {
            return Ok(None);
        };
        let made = KnotVector::new(p, knots.to_vec()).and_then(|knots| {
            let line = if weights.is_some() {
                NurbsCurve::from_homogeneous(knots, points, sums)?
            } else {
                NurbsCurve::new(knots, points, None)?
            };
            line.trimmed(part)
        });
        Ok(made
            .ok()
            .map(|line| if self.back { line.reversed() } else { line }))
    }
}

/// From which side a value of `axis` is read: from inside the net at its end.
fn inward(net: &NurbsSurface<3>, axis: ParamAxis, x: f64) -> Approach {
    if x >= net.knot_vector(axis).domain().max() {
        Approach::Below
    } else {
        Approach::Above
    }
}

#[cfg(test)]
mod tests;
