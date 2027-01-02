// Written for solidcorex. Apache-2.0.
//! What shape a space curve is within a tolerance: a point, a line, a plane curve, a circular
//! arc, and which runs of spans are straight (nurbs slice 11).
//!
//! | solidcore at the pin | here |
//! |---|---|
//! | `crv_basic::Curve::is_degen_tol` (`N_CrvIsDegen`), `is_degen` | [`NurbsCurve::is_degenerate`] |
//! | `crv_basic::Curve::is_line` (`N_CrvIsLine`) | [`NurbsCurve::is_line`] |
//! | `crv_basic::Curve::is_planar` (`N_CrvIsPlanar`) | [`NurbsCurve::planarity`] ([`Planarity`]) |
//! | `crv_nurb::Curve::get_type` (`N_CrvGetType`) | [`NurbsCurve::shape`] ([`CurveShape`]) |
//! | `crv_nurb::Curve::linear_segs` (`N_CrvGetLinearSegs`) | [`NurbsCurve::linear_runs`] ([`LinearRun`]) |
//!
//! [`NurbsCurve::is_degenerate`], [`NurbsCurve::is_line`] and [`NurbsCurve::planarity`] test
//! the control points, so a curve they accept lies within the tolerance of the point, the
//! segment or the plane (a curve lies in the convex hull of its control points, rational
//! ones with positive weights too). [`NurbsCurve::linear_runs`] builds on
//! [`NurbsCurve::is_line`] and is as sound.
//!
//! [`NurbsCurve::shape`] is the pin's sampled test: a line where `2p` points per span lie on
//! the segment between the end points, a circle where the osculating circles at those points
//! agree in radius and the points lie on their mean circle. At a knot the samples take the
//! span that starts there (the pin's `Side::Left`), so a curve whose derivatives jump there
//! is read as the pin reads it. A curve that passes is close to the line or circle at the
//! samples, not proved so between them.
//! The answer carries [`Owed::ShapeSamples`].
//!
//! Deviations from the pin:
//! - A segment that has collapsed to a point in [`NurbsCurve::is_line`]'s perpendicular test
//!   counts as that point only when its ends are equal; the pin takes any segment shorter than
//!   `NL_MTOL` as its midpoint.
//! - Where the pin's [`NurbsCurve::shape`] fails (a zero-length axis from the first point to
//!   the mean centre, or an angle that cannot be formed) it answers an error; here the curve is
//!   [`CurveShape::FreeForm`], as the pin answers wherever a sample cannot be read.
//! - [`NurbsCurve::linear_runs`] answers degree 1 too (every span straight, runs merged while
//!   they stay one line); the pin refuses degrees below 2.

use std::borrow::Cow;
use std::cell::LazyCell;

use scx_num::cert::Owed;

use crate::{Approach, NurbsCurve, Result};

/// The pin's `NL_PTOL`: end points this close make [`NurbsCurve::shape`] call the curve closed
/// and not a line.
const POINT_TOL: f64 = 1.0e-12;

/// The cosine of the angle at a control polygon's vertex below which a span is not straight
/// in [`NurbsCurve::linear_runs`] (the pin's `0.99985`, about 1 degree).
const STRAIGHT_COS: f64 = 0.99985;

/// The answer of [`NurbsCurve::planarity`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Planarity {
    /// Every control point lies within the tolerance of the plane through `point` with unit
    /// `normal`, so the curve does.
    Flat {
        /// The control points' centroid.
        point: [f64; 3],
        /// The mean of the control polygon's corner normals, normalised.
        normal: [f64; 3],
    },
    /// The plane fitted as for [`Planarity::Flat`] has a control point further than the
    /// tolerance from it.
    NotFlat {
        /// The control points' centroid.
        point: [f64; 3],
        /// The fitted unit normal.
        normal: [f64; 3],
    },
    /// No plane is fitted: fewer than three control points, a curve within the tolerance of a
    /// point or a line, or a control polygon with no corner.
    NoPlane,
}

/// The answer of [`NurbsCurve::shape`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum CurveShape {
    /// Within the tolerance of the segment from `start` to `start + direction` at the
    /// samples.
    Line {
        /// The first control point.
        start: [f64; 3],
        /// The last control point less the first.
        direction: [f64; 3],
        /// [`Owed::ShapeSamples`] where the answer rests on the samples; `None` for a curve of
        /// two control points, a segment.
        owed: Option<Owed>,
    },
    /// Within the tolerance of a circular arc at the samples.
    Circle {
        /// The mean of the osculating circles' centres.
        center: [f64; 3],
        /// The mean of their normals (not normalised, as the pin's).
        normal: [f64; 3],
        /// The unit direction from the centre to the first control point.
        x_axis: [f64; 3],
        /// `normal x x_axis`.
        y_axis: [f64; 3],
        /// The mean distance of the samples from the centre.
        radius: f64,
        /// The angle swept in degrees, from the first control point to the last about
        /// `normal`; `360` for a closed curve.
        angle: f64,
        /// [`Owed::ShapeSamples`]: the answer rests on the samples.
        owed: Owed,
    },
    /// Neither.
    FreeForm,
}

/// The osculating circle at a sample of [`NurbsCurve::shape`].
struct Osculating {
    /// The curve's point.
    point: [f64; 3],
    /// The circle's centre.
    center: [f64; 3],
    /// The circle's unit normal, the binormal.
    normal: [f64; 3],
    /// The curvature.
    kappa: f64,
}

/// One run of [`NurbsCurve::linear_runs`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct LinearRun {
    /// The parameters it runs between.
    pub range: [f64; 2],
    /// Whether it is straight.
    pub linear: bool,
}

impl NurbsCurve<3> {
    /// Whether every control point lies within `tolerance` of their centroid (the pin's
    /// `is_degen_tol`), so the curve does.
    #[must_use]
    pub fn is_degenerate(&self, tolerance: f64) -> bool {
        let pts = self.points();
        let fac = 1.0 / pts.len() as f64;
        let mut m = [0.0; 3];
        for q in pts {
            m = add(m, *q);
        }
        let m = scale(m, fac);
        pts.iter().all(|&q| dist(q, m) <= tolerance)
    }

    /// Whether every interior control point lies within `tolerance` of the segment between
    /// the first and the last, the segment lengthened by `tolerance` at each end, its foot on
    /// it (the pin's `is_line`); a curve whose ends are within `tolerance` must also have
    /// every point within `tolerance` of the first.
    #[must_use]
    pub fn is_line(&self, tolerance: f64) -> bool {
        on_line(self.points(), tolerance)
    }

    /// Whether the curve lies in a plane within `tolerance` (the pin's `is_planar`): the
    /// plane through the control points' centroid, normal to the mean of the control polygon's
    /// corner normals (each turned to agree with those before; corners turning by less than 1
    /// or more than 179 degrees count only when there are no others), every control point
    /// within `tolerance` of it.
    #[must_use]
    pub fn planarity(&self, tolerance: f64) -> Planarity {
        let p = self.points();
        if p.len() < 3 || self.is_degenerate(tolerance) || self.is_line(tolerance) {
            return Planarity::NoPlane;
        }
        let (mut count1, mut count2) = (0_usize, 0_usize);
        let mut cg = [0.0; 3];
        let (mut nn1, mut nn2) = ([0.0; 3], [0.0; 3]);
        let mut ang = f64::NAN;
        for (i, &pi) in p.iter().enumerate() {
            cg = add(cg, pi);
            let (Some(&prev), Some(&next)) =
                (i.checked_sub(1).and_then(|j| p.get(j)), p.get(i + 1))
            else {
                continue;
            };
            let v1 = sub(pi, prev);
            let v2 = sub(next, pi);
            if let Some(a) = angle_degrees(v1, v2) {
                ang = a;
            }
            // A corner whose normal does not normalise adds nothing.
            let Some(mut vn) = unit(cross(v1, v2)) else {
                continue;
            };
            let reference = if count1 > 0 {
                Some(nn1)
            } else if count2 > 0 {
                Some(nn2)
            } else {
                None
            };
            if reference.is_some_and(|r| dot(vn, r) < 0.0) {
                vn = scale(vn, -1.0);
            }
            if (1.0..=179.0).contains(&ang) {
                nn1 = add(nn1, vn);
                count1 += 1;
            } else {
                nn2 = add(nn2, vn);
                count2 += 1;
            }
        }
        if count1 + count2 == 0 {
            return Planarity::NoPlane;
        }
        let point = scale(cg, 1.0 / p.len() as f64);
        let mean = if count1 > 0 {
            scale(nn1, 1.0 / count1 as f64)
        } else {
            scale(nn2, 1.0 / count2 as f64)
        };
        let Some(normal) = unit(mean) else {
            return Planarity::NoPlane;
        };
        let d = -dot(point, normal);
        if p.iter().all(|&q| (dot(normal, q) + d).abs() <= tolerance) {
            Planarity::Flat { point, normal }
        } else {
            Planarity::NotFlat { point, normal }
        }
    }

    /// Whether the curve is a line or a circular arc within `tolerance` at `2p` samples per
    /// span (the pin's `get_type`; sampled, module docs).
    #[must_use]
    pub fn shape(&self, tolerance: f64) -> CurveShape {
        if let Some(line) = self.sampled_line(tolerance) {
            return line;
        }
        self.sampled_circle(tolerance)
            .unwrap_or(CurveShape::FreeForm)
    }

    /// The line test of [`NurbsCurve::shape`].
    fn sampled_line(&self, tolerance: f64) -> Option<CurveShape> {
        let pts = self.points();
        let (&a, &b) = (pts.first()?, pts.last()?);
        let t = sub(b, a);
        let dab = norm(t);
        // Closed curves are not lines.
        if dab <= POINT_TOL {
            return None;
        }
        if pts.len() <= 2 {
            return Some(CurveShape::Line {
                start: a,
                direction: t,
                owed: None,
            });
        }
        let dab2 = dab * dab;
        for (tl, tr, last) in self.spans() {
            let kh = if last {
                2 * self.degree() - 1
            } else {
                2 * self.degree()
            };
            let ti = (tr - tl) / (2 * self.degree()) as f64;
            for k in 1..=kh {
                let u = if k == kh && !last {
                    tr
                } else {
                    tl + k as f64 * ti
                };
                let q = self.point(u, Approach::Above).ok()?;
                // Project q onto the segment.
                let d = dot(sub(q, a), t) / dab2;
                if !(0.0..=1.0).contains(&d) {
                    return None;
                }
                let r = add(a, scale(t, d));
                if dist(q, r) > tolerance || dist(q, a) > dab {
                    return None;
                }
            }
        }
        Some(CurveShape::Line {
            start: a,
            direction: t,
            owed: Some(Owed::ShapeSamples),
        })
    }

    /// The circle test of [`NurbsCurve::shape`].
    fn sampled_circle(&self, tolerance: f64) -> Option<CurveShape> {
        let pts = self.points();
        let (&a, &b) = (pts.first()?, pts.last()?);
        let closed = dist(a, b) < tolerance;
        let kh = 2 * self.degree();
        let tol2 = 2.0 * tolerance;
        let (mut minrad, mut maxrad) = (f64::INFINITY, 0.0_f64);
        let (mut ca, mut na) = ([0.0; 3], [0.0; 3]);
        let mut ps = Vec::new();
        for (index, (tl, tr, last)) in self.spans().enumerate() {
            let kl = usize::from(index > 0);
            let kr = if closed && last { kh - 1 } else { kh };
            let ti = (tr - tl) / kh as f64;
            for k in kl..=kr {
                let u = if k == kh { tr } else { tl + k as f64 * ti };
                let Osculating {
                    point,
                    center,
                    normal,
                    kappa,
                } = self.osculating(u)?;
                let r = 1.0 / kappa;
                if !r.is_finite() {
                    return None;
                }
                minrad = minrad.min(r);
                maxrad = maxrad.max(r);
                if maxrad - minrad > tol2 {
                    return None;
                }
                ps.push(point);
                ca = add(ca, center);
                na = add(na, normal);
            }
        }
        let fac = 1.0 / ps.len() as f64;
        let (ca, na) = (scale(ca, fac), scale(na, fac));
        // The samples' distances from the mean circle's plane and centre.
        let na_len = norm(na);
        let (mut ra, mut minrad, mut maxrad) = (0.0, f64::INFINITY, 0.0_f64);
        for &pi in &ps {
            let off_plane = dot(sub(pi, ca), na).abs() / na_len;
            if off_plane.is_nan() || off_plane > tolerance {
                return None;
            }
            let r = dist(pi, ca);
            ra += r;
            minrad = minrad.min(r);
            maxrad = maxrad.max(r);
        }
        ra *= fac;
        if (maxrad - ra).abs() > tolerance || (ra - minrad).abs() > tolerance {
            return None;
        }
        let x_axis = unit(sub(a, ca))?;
        let y_axis = cross(na, x_axis);
        let angle = if closed {
            360.0
        } else {
            let t = sub(b, ca);
            let ang = angle_degrees(x_axis, t)?;
            if dot(y_axis, t) < 0.0 {
                360.0 - ang
            } else {
                ang
            }
        };
        Some(CurveShape::Circle {
            center: ca,
            normal: na,
            x_axis,
            y_axis,
            radius: ra,
            angle,
            owed: Owed::ShapeSamples,
        })
    }

    /// The point, the osculating circle's centre and unit normal, and the curvature at `u`
    /// (at a knot, from the span that starts there: the pin's `Side::Left`); `None` where the
    /// curvature or the frame cannot be formed.
    fn osculating(&self, u: f64) -> Option<Osculating> {
        let [d0, d1, d2] = self.derivs::<3>(u, Approach::Above).ok()?;
        let a = cross(d1, d2);
        let speed = norm(d1);
        let kappa = norm(a) / (speed * speed * speed);
        if !(kappa.is_finite() && kappa > 0.0) {
            return None;
        }
        let tangent = unit(d1)?;
        let binormal = unit(a)?;
        let normal = cross(binormal, tangent);
        let center = add(d0, scale(normal, 1.0 / kappa));
        Some(Osculating {
            point: d0,
            center,
            normal: binormal,
            kappa,
        })
    }

    /// Each span `(start, end, last)` of the domain in order, `last` for the final one.
    fn spans(&self) -> impl Iterator<Item = (f64, f64, bool)> + '_ {
        let breaks: Vec<f64> = self.knot_vector().breakpoints().map(|(k, _)| k).collect();
        let n = breaks.len().saturating_sub(1);
        (0..n).filter_map(move |i| Some((*breaks.get(i)?, *breaks.get(i + 1)?, i + 1 == n)))
    }

    /// The domain split into maximal straight and curved runs (the pin's `linear_segs`): a
    /// span is straight where its control polygon turns by less than about one degree at every
    /// vertex ([`STRAIGHT_COS`]) and the span is a line within `tolerance`
    /// ([`NurbsCurve::is_line`]); neighbouring straight spans are one run while their union is
    /// a line, and neighbouring curved spans are one run.
    ///
    /// # Errors
    ///
    /// Those of the trims to the spans and runs.
    pub fn linear_runs(&self, tolerance: f64) -> Result<Vec<LinearRun>> {
        let p = self.degree();
        let pts = self.points();
        let knots = self.knots();
        let mut runs: Vec<LinearRun> = Vec::new();
        let cut = LazyCell::new(|| self.points_when_cut());
        // Whether the curve trimmed to `[a, b]` is a line.
        // perf: read on the curve's own points where the trim keeps them (a joined path's ends
        // are knots of full multiplicity): a trim copies the curve, and one or two per span were
        // quadratic in the spans. Joining straight spans still reads the run again at each.
        let is_line = |a: f64, b: f64| -> Result<bool> {
            if a <= self.domain().min() && b >= self.domain().max() {
                return Ok(self.is_line(tolerance));
            }
            let own = self.uncut_points(a, b);
            match own.and_then(|own| cut.as_ref()?.get(own)) {
                Some(q) => Ok(on_line(q, tolerance)),
                None => Ok(self.trimmed(span(a, b)?)?.is_line(tolerance)),
            }
        };
        for (tl, tr, _) in self.spans() {
            // The span's points P[i - p..=i] for its knot index i.
            let i = knots.partition_point(|&k| k <= tl) - 1;
            let span_pts = pts.get(i - p..=i).unwrap_or(&[]);
            let turns = span_pts.windows(3).any(|w| match *w {
                [q0, q1, q2] => {
                    cos_angle(sub(q1, q0), sub(q2, q1)).is_some_and(|c| c < STRAIGHT_COS)
                }
                _ => false,
            });
            let straight = !turns && is_line(tl, tr)?;
            match runs.last_mut() {
                Some(run) if run.linear && straight => {
                    let start = run.range[0];
                    if is_line(start, tr)? {
                        run.range[1] = tr;
                    } else {
                        run.range[1] = tl;
                        runs.push(LinearRun {
                            range: [tl, tr],
                            linear: true,
                        });
                    }
                }
                Some(run) if !run.linear && !straight => run.range[1] = tr,
                Some(run) => {
                    run.range[1] = tl;
                    runs.push(LinearRun {
                        range: [tl, tr],
                        linear: straight,
                    });
                }
                None => runs.push(LinearRun {
                    range: [tl, tr],
                    linear: straight,
                }),
            }
        }
        Ok(runs)
    }

    /// The control points as a cut gives them: a rational curve's divided by their weights again.
    /// `None` where one of them is not finite: a cut errs there, so the curve is to be cut.
    fn points_when_cut(&self) -> Option<Cow<'_, [[f64; 3]]>> {
        let Some((weighted, weights)) = self.weighted_points().zip(self.weights()) else {
            return Some(Cow::Borrowed(self.points()));
        };
        (weighted.iter().zip(weights))
            .map(|(q, &w)| {
                let point = q.map(|x| x / w);
                point.iter().all(|x| x.is_finite()).then_some(point)
            })
            .collect()
    }
}

/// [`NurbsCurve::is_line`] of the control points `pts`.
fn on_line(pts: &[[f64; 3]], tolerance: f64) -> bool {
    let (Some(&a), Some(&b)) = (pts.first(), pts.last()) else {
        return false;
    };
    let interior = pts.get(1..pts.len() - 1).unwrap_or(&[]);
    if dist(a, b) <= tolerance && interior.iter().any(|&q| dist(a, q) > tolerance) {
        return false;
    }
    // Lengthen the segment so small hooks at the ends still project onto it.
    let mut line = sub(b, a);
    let length = norm(line);
    if let Some(unit) = unit(line) {
        line = unit;
    }
    let b_out = add(a, scale(line, length + tolerance));
    let a_out = add(b, scale(line, -(length + tolerance)));
    interior
        .iter()
        .all(|&q| perpendicular(q, a_out, b_out).is_some_and(|d| d <= tolerance))
}

/// The span `[a, b]` as an extent.
fn span(a: f64, b: f64) -> Result<scx_num::extent1d::Extent1d> {
    scx_num::extent1d::Extent1d::new(a, b).ok_or(crate::NurbsError::EmptyDomain { at: a })
}

/// The perpendicular distance from `q` to the segment `[a, b]` when its foot is on it; a
/// segment with equal ends is its point.
fn perpendicular(q: [f64; 3], a: [f64; 3], b: [f64; 3]) -> Option<f64> {
    if a == b {
        return Some(dist(q, a));
    }
    let ba = sub(b, a);
    let qa = sub(q, a);
    if dot(qa, ba) < 0.0 || dot(sub(b, q), ba) < 0.0 {
        return None;
    }
    let d = norm(cross(qa, ba)) / norm(ba);
    d.is_finite().then_some(d)
}

/// The cosine of the angle between `a` and `b`; `None` where it cannot be formed.
fn cos_angle(a: [f64; 3], b: [f64; 3]) -> Option<f64> {
    let c = dot(a, b) / (dot(a, a) * dot(b, b)).sqrt();
    c.is_finite().then(|| c.clamp(-1.0, 1.0))
}

/// The angle between `a` and `b` in degrees; `None` where it cannot be formed.
fn angle_degrees(a: [f64; 3], b: [f64; 3]) -> Option<f64> {
    let c = dot(a, b) / (norm(a) * norm(b));
    c.is_finite()
        .then(|| 180.0 * (scx_num::fmath::acos(c.clamp(-1.0, 1.0)) / core::f64::consts::PI))
}

fn add(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}

fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn scale(a: [f64; 3], s: f64) -> [f64; 3] {
    [a[0] * s, a[1] * s, a[2] * s]
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn norm(a: [f64; 3]) -> f64 {
    dot(a, a).sqrt()
}

fn dist(a: [f64; 3], b: [f64; 3]) -> f64 {
    norm(sub(a, b))
}

/// `a` over its length; `None` where that is zero or not finite.
fn unit(a: [f64; 3]) -> Option<[f64; 3]> {
    let n = norm(a);
    let u = scale(a, 1.0 / n);
    (n > 0.0 && u.iter().all(|x| x.is_finite())).then_some(u)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{KnotVector, NurbsError};

    /// The points [`NurbsCurve::linear_runs`] reads between two joints are the trimmed curve's to
    /// the bit, also where a rational curve's stored point differs by a rounding from its numerator
    /// over its weight, which is what a cut keeps.
    #[test]
    fn a_rational_curve_is_read_on_the_points_a_cut_gives() {
        let joints = (1..6).flat_map(|i| [f64::from(i); 2]);
        let knots = [0.0; 3].into_iter().chain(joints).chain([6.0; 3]).collect();
        let knots = KnotVector::new(2, knots).unwrap();
        let of = |i: usize| (i as f64, 1.0 + i as f64 * 0.37);
        let (points, weights) = (0..knots.point_count())
            .map(of)
            .map(|(x, w)| ([0.1 + x, 0.7 * x, 0.3], w))
            .unzip();
        let c = NurbsCurve::new(knots, points, Some(weights)).unwrap();
        let cut = c.points_when_cut().unwrap();
        assert_ne!(*cut, *c.points(), "no point shows the difference");
        for a in 0..6_u8 {
            for b in a + 1..=6 {
                if b - a == 6 {
                    continue;
                }
                let (a, b) = (f64::from(a), f64::from(b));
                let want = c.trimmed(span(a, b).unwrap()).unwrap();
                let own = c.uncut_points(a, b).unwrap();
                assert_eq!(cut[own], *want.points(), "[{a}, {b}]");
            }
        }
    }

    /// A moved curve's points can be finite where its numerators over its weights are not. A cut
    /// refuses such a curve, and so do its runs, also where every range ends at full knots. The
    /// whole curve is not cut, so a curve of one span is read as it is.
    #[test]
    fn a_curve_that_no_cut_takes_has_no_runs() {
        let x = 0.06 * f64::MAX;
        let moved = |knots: Vec<f64>| {
            let knots = KnotVector::new(1, knots).unwrap();
            let points: Vec<[f64; 3]> = (0..knots.point_count())
                .map(|i| [x, i as f64, 0.0])
                .collect();
            let weights = vec![0.1; points.len()];
            let c = NurbsCurve::new(knots, points, Some(weights)).unwrap();
            c.moved([f64::MAX - x, 0.0, 0.0]).unwrap()
        };
        let two = moved(vec![0.0, 0.0, 1.0, 2.0, 2.0]);
        assert!(two.points().iter().flatten().all(|x| x.is_finite()));
        let refused = NurbsError::PointNotFinite { index: 0 };
        assert_eq!(two.trimmed(span(0.0, 1.0).unwrap()).unwrap_err(), refused);
        assert_eq!(two.linear_runs(1e-5).unwrap_err(), refused);
        let one = moved(vec![0.0, 0.0, 1.0, 1.0]);
        let range = [0.0, 1.0];
        assert_eq!(
            one.linear_runs(1e-5).unwrap(),
            [LinearRun {
                range,
                linear: true
            }]
        );
    }
}
