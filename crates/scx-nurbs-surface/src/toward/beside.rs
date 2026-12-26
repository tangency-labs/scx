// Written for solidcorex. Apache-2.0.
//! The surface a little way in from a side that is one point to rounding.
//!
//! The rows `(w P, w)` a rational surface is stored by are rounded, so a pole's row is seldom one
//! point exactly: `10 w` is not a number of the format for most `w`. The side then moves by a
//! rounding, and at the side itself the partial along it, that rounding, is all of the normal's
//! numerator. A little way in it is nothing beside the pole's own opening. So nothing is said of a
//! limit at such a side: the surface is enclosed over a strip along it, and its normals on the
//! strip's far line, where it is regular.
//!
//! With `Y = X - c W` (`S = c + Y / W`) the normal is along
//! `S_s x S_t = (W (Y_s x Y_t) + W_t (Y x Y_s) + W_s (Y_t x Y)) / W^3`, all of it: the rows' own
//! spread is in `Y`. `Y` is taken from the net point by point, with the products `c w` exact, before
//! anything is restricted, so its rounding is of the size of the net and not of the distance the net
//! lies from the origin.

use scx_algo::bernstein::{Bernstein2, Bounded, Bounded3};
use scx_num::certified::{UNIT, gamma};
use scx_num::eft::two_prod;
use scx_nurbs::Approach;

use super::fail;
use crate::{Boundary, CollapseCause, NurbsSurface, ParamAxis, Result, SideOrigin};

/// One span of the strip along a side that is one point to rounding
/// ([`NurbsSurface::beside_pole`]), every form with a bound on its rounding. The surface less the
/// point it is read about is `points / weight`. The first parameter runs along the side.
#[derive(Debug, Clone)]
pub struct BesidePole {
    /// The numerators over the strip, the side at one end of the second parameter.
    pub points: Bounded3,
    /// The weight over the strip.
    pub weight: Bounded,
    /// The numerators on the strip's far line.
    pub far: Bounded3,
    /// The weight on the strip's far line.
    pub far_weight: Bounded,
    /// The surface's normals on the far line, up to a positive factor and one sign for the side.
    pub normals: Bounded3,
}

impl NurbsSurface<3> {
    /// The strip of the surface along `side`, a side that is one point to rounding, span by span as
    /// each is asked for, read about the point `about` near it.
    ///
    /// The strip is as deep on every span, so that together they end on one iso-line. The depth is
    /// chosen from the speeds the surface leaves the side at, for that line to pass `about` at the
    /// distance `clear` and more: farther where the rounding of the forms asks for it, as the
    /// normals' share of it falls with the distance and their turning grows with it. The choice
    /// proves nothing: how far the line lies is for the caller to read from `far`. It is at most
    /// the net's first span across.
    ///
    /// # Errors
    ///
    /// [`crate::NurbsSurfaceError::Collapse`] over [`CollapseCause::Range`] (no depth to
    /// cut) or [`CollapseCause::PoleSearch`] (a product past the
    /// forms' degree); those of [`Self::jet`] and [`Self::bernstein_over`].
    pub fn beside_pole(
        &self,
        side: Boundary,
        about: [f64; 3],
        clear: f64,
    ) -> Result<impl Iterator<Item = Result<BesidePole>> + use<>> {
        let (net, size) = self.about(about);
        let (p, q) = (self.degree(ParamAxis::U), self.degree(ParamAxis::V));
        // a piece's coefficients to `gamma(16 (p + q))` of the net's largest, as
        // `Self::certify_no_fold` takes them, and the few operations of `Self::about`
        let unit = gamma(64 * (p + q + 1));
        let heaviest = self
            .weights()
            .map_or(1.0, |w| w.points().iter().fold(0.0_f64, |hi, &w| hi.max(w)));
        let ([m0, m1, m2], [c0, c1, c2]) = (size, about);
        // the products `c w` are exact in two parts, but for what is lost past the second
        let errors = [(m0, c0), (m1, c1), (m2, c2)].map(|(m, c)| {
            unit * m + 4.0 * UNIT * UNIT * c.abs() * heaviest + 4.0 * f64::MIN_POSITIVE
        });
        let weight_error = self.weights().map_or(0.0, |_| unit * heaviest);

        let strip = self.strip(side);
        let (along, at_min, [t0, t1]) = (strip.along, strip.at_min, strip.range);
        let mut slowest = f64::INFINITY;
        for ends in strip.cuts.windows(2) {
            let &[a, b] = ends else { continue };
            for s in [a, 0.5 * (a + b), b] {
                slowest = slowest.min(self.speed_across(side, s)?);
            }
        }
        let extent = size.iter().map(|m| m * m).sum::<f64>().sqrt()
            / self.weights().map_or(1.0, |w| {
                w.points().iter().fold(f64::INFINITY, |lo, &w| lo.min(w))
            });
        let away = (2.0 * clear).max(extent * (8.0 * unit).sqrt());
        let depth = (away / slowest).min(t1 - t0);
        let range = if at_min {
            [t0, (t0 + depth).min(t1)]
        } else {
            [(t1 - depth).max(t0), t1]
        };
        Ok(strip.boxes(range).map(move |(_, _, uv)| {
            let form = net.bernstein_over(&uv?)?;
            // the side's parameter first
            let turned = |c: &Bernstein2| match along {
                ParamAxis::U => c.clone(),
                ParamAxis::V => c.transpose_uv(),
            };
            let [x, y, z] = form.coordinates() else {
                return Err(fail(CollapseCause::PoleSearch { side }));
            };
            let [ex, ey, ez] = errors;
            let within = |c, err| Bounded { f: turned(c), err };
            let points = Bounded3::new(within(x, ex), within(y, ey), within(z, ez));
            let weight = form.weight().map_or_else(
                || Bounded::exact(Bernstein2::constant(1.0)),
                |w| within(w, weight_error),
            );
            strip_of(points, weight, at_min).ok_or_else(|| fail(CollapseCause::PoleSearch { side }))
        }))
    }

    /// The surface less `c`, by its homogeneous points `X - c W`, and the largest of each
    /// component. Each is within two units of itself and four units squared of `c W`.
    fn about(&self, c: [f64; 3]) -> (Self, [f64; 3]) {
        let less = |x: &[f64; 3], w: f64| {
            let [x0, x1, x2] = *x;
            let [c0, c1, c2] = c;
            [(x0, c0), (x1, c1), (x2, c2)].map(|(x, c)| {
                let (product, rest) = two_prod(c, w);
                (x - product) - rest
            })
        };
        let (points, rational) = match self.weighted_points().zip(self.weights()) {
            None => (self.points().map(|x| less(x, 1.0)), None),
            Some((wp, w)) => {
                let weighted = wp.zip_map(w, |x, &w| less(x, w));
                let points = weighted.zip_map(w, |x, &w| x.map(|x| x / w));
                (points, Some((w.clone(), weighted)))
            }
        };
        let homogeneous = rational.as_ref().map_or(&points, |(_, weighted)| weighted);
        let size = homogeneous.points().iter().fold([0.0; 3], |m, x| {
            let ([m0, m1, m2], [x0, x1, x2]) = (m, x.map(f64::abs));
            [x0.max(m0), x1.max(m1), x2.max(m2)]
        });
        let (u, v) = (
            self.knot_vector(ParamAxis::U).clone(),
            self.knot_vector(ParamAxis::V).clone(),
        );
        let sides = self.side_origins().map(SideOrigin::older);
        (Self::from_valid_parts(u, v, points, rational, sides), size)
    }

    /// How fast the surface leaves `side` at the parameter `s` along it.
    fn speed_across(&self, side: Boundary, s: f64) -> Result<f64> {
        let (lo, hi) = (self.domain().min(), self.domain().max());
        let (at, along_end) = match side {
            Boundary::UMin => ([lo.x, s], s >= hi.y),
            Boundary::UMax => ([hi.x, s], s >= hi.y),
            Boundary::VMin => ([s, lo.y], s >= hi.x),
            Boundary::VMax => ([s, hi.y], s >= hi.x),
        };
        let from = |end| {
            if end {
                Approach::Below
            } else {
                Approach::Above
            }
        };
        let across_end = from(matches!(side, Boundary::UMax | Boundary::VMax));
        let (sides, order) = match side.along() {
            ParamAxis::U => ([from(along_end), across_end], (0, 1)),
            ParamAxis::V => ([across_end, from(along_end)], (1, 0)),
        };
        let jet = self.jet::<1>(at, sides)?;
        let partial = jet.get(order.0, order.1).unwrap_or([0.0; 3]);
        Ok(partial.iter().map(|c| c * c).sum::<f64>().sqrt())
    }
}

/// The strip's forms from its numerators and weight, the side at the second parameter's start for
/// `at_min` and at its end otherwise; `None` for a product past the forms' degree.
fn strip_of(points: Bounded3, weight: Bounded, at_min: bool) -> Option<BesidePole> {
    // the coefficients of the `k`-th line in from the far one
    let line = |c: &Bounded, k: usize| -> Option<Bounded> {
        let (du, dv) = c.f.degrees();
        let j = if at_min { dv.checked_sub(k)? } else { k };
        let coefficients = c.f.coefficients().iter().skip(j).step_by(dv + 1);
        let f = Bernstein2::new(du, 0, coefficients.copied().collect()).ok()?;
        Some(Bounded { f, err: c.err })
    };
    // the far line and the partial across it there, away from the side
    let leaving = |c: &Bounded| -> Option<(Bounded, Bounded)> {
        let dv = c.f.degrees().1;
        let far = line(c, 0)?;
        if dv == 0 {
            return Some((far, Bounded::exact(Bernstein2::constant(0.0))));
        }
        let n = f64::from(u32::try_from(dv).ok()?);
        let across = far.sub(&line(c, 1)?).ok()?.scale(n);
        Some((far, across))
    };
    let [(x, xt), (y, yt), (z, zt)] = [
        leaving(&points.x)?,
        leaving(&points.y)?,
        leaving(&points.z)?,
    ];
    let (far, across) = (Bounded3::new(x, y, z), Bounded3::new(xt, yt, zt));
    let (far_weight, weight_across) = leaving(&weight)?;
    let along = far.deriv_u();
    let times = |v: &Bounded3, s: &Bounded| -> Option<Bounded3> {
        Some(Bounded3::new(
            v.x.mul_wide(s).ok()?,
            v.y.mul_wide(s).ok()?,
            v.z.mul_wide(s).ok()?,
        ))
    };
    let opening = along.cross_wide(&across).ok()?;
    let normals = if weight.f.degrees() == (0, 0) {
        opening
    } else {
        let turning = times(&far.cross_wide(&along).ok()?, &weight_across)?;
        let sliding = times(&across.cross_wide(&far).ok()?, &far_weight.deriv_u())?;
        times(&opening, &far_weight)?
            .add(&turning)
            .ok()?
            .add(&sliding)
            .ok()?
    };
    Some(BesidePole {
        points,
        weight,
        far,
        far_weight,
        normals,
    })
}
