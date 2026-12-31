// Written for solidcorex. Apache-2.0.
//! Surfaces made from curves by net arithmetic (R10K5): the swung surface, the translational
//! sweep, and the cross-boundary derivative strip of a vector field. Each is exact: the net is
//! a closed form of the curves' control points, so nothing is fitted or bounded.
//!
//! | solidcore at the pin (`nurbs::srf_adv`) | here |
//! |---|---|
//! | `p3::create_swung_srf(cur_p, cur_t, alf)` (`N_CreateSwungSrf`) | [`NurbsSurface::swung`]: the profile in `[x, z]` and the trajectory in `[x, y]` as plane curves, so no coordinate is read and ignored |
//! | `p3::create_trans_sweep_srf(cur_t, cur_s)` (`N_CreateTransSweepSrf`) | [`NurbsSurface::translational`] |
//! | `p1::cross_boundary_derivs_vector_field(cur, vfield, bndy)` | [`NurbsSurface::derivative_strip`] |
//! | the pin's `NOW` weight sentinel and product weights | a curve without weights has weight 1; the surface is rational when either curve is |

use core::fmt;

use scx_num::error::ErrorKind;
use scx_num::expansion::Expansion as X;
use scx_num::vector3d::Vec3;
use scx_nurbs::{KnotVector, NurbsCurve};

use crate::{Boundary, Net, NurbsSurface, NurbsSurfaceError, ParamAxis};

/// Why a surface cannot be made from curves.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum SweepError {
    /// The scale of a swung surface is infinite or NaN.
    Scale {
        /// The scale given.
        scale: f64,
    },
    /// The vector field of a derivative strip is not on the curve's knot vector (the pin's
    /// knot comparison).
    FieldKnots,
    /// The surface cannot be built from the net: a point overflowed, or the knots carry no
    /// surface. A context frame over the surface's error.
    Surface(NurbsSurfaceError),
}

impl SweepError {
    /// What the caller can do about it (research 62 §1.1).
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Scale { .. } | Self::FieldKnots => ErrorKind::Refused,
            Self::Surface(e) => e.kind(),
        }
    }

    /// The cause's stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Scale { .. } => "sweep_scale",
            Self::FieldKnots => "sweep_field_knots",
            Self::Surface(_) => "sweep_surface",
        }
    }
}

impl fmt::Display for SweepError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Scale { scale } => write!(f, "the scale {scale} is not finite"),
            Self::FieldKnots => f.write_str("the vector field is not on the curve's knots"),
            Self::Surface(_) => f.write_str("the surface could not be built from the net"),
        }
    }
}

impl std::error::Error for SweepError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Surface(e) => Some(e),
            _ => None,
        }
    }
}

/// The net of `rows` by `cols` values.
fn net<P>(rows: usize, cols: usize, values: Vec<P>) -> Result<Net<P>, SweepError> {
    Net::new(rows, cols, values).map_err(SweepError::Surface)
}

/// The weight of control point `i` of `c`: 1 for a polynomial curve.
fn weight<const D: usize>(c: &NurbsCurve<D>, i: usize) -> f64 {
    c.weights().and_then(|w| w.get(i)).copied().unwrap_or(1.0)
}

/// The tensor net `f(a_i, b_j)` with the weights' products, rational when either curve is.
fn product<const A: usize, const B: usize, const D: usize>(
    a: &NurbsCurve<A>,
    b: &NurbsCurve<B>,
    f: impl Fn(&[f64; A], &[f64; B]) -> [f64; D],
) -> Result<NurbsSurface<D>, SweepError> {
    let (rows, cols) = (a.points().len(), b.points().len());
    let mut points = Vec::with_capacity(rows * cols);
    for p in a.points() {
        for q in b.points() {
            points.push(f(p, q));
        }
    }
    let weights = (a.is_rational() || b.is_rational()).then(|| {
        let mut w = Vec::with_capacity(rows * cols);
        for i in 0..rows {
            for j in 0..cols {
                w.push(weight(a, i) * weight(b, j));
            }
        }
        w
    });
    let weights = weights.map(|w| net(rows, cols, w)).transpose()?;
    NurbsSurface::new(
        a.knot_vector().clone(),
        b.knot_vector().clone(),
        net(rows, cols, points)?,
        weights,
    )
    .map_err(SweepError::Surface)
}

impl NurbsSurface<3> {
    /// The swung surface of `profile`, a curve in the `[x, z]` plane, about the z axis along
    /// `trajectory`, a curve in the `[x, y]` plane, scaled by `scale` (The NURBS Book §10.4):
    /// `S(u, v) = (s P_x(u) T_x(v), s P_x(u) T_y(v), P_z(u))`, the control points
    /// `Q[i][j] = (s x_i a_j, s x_i b_j, z_i)` with the weights' products. The profile is `u`
    /// (degree and knots), the trajectory `v`.
    ///
    /// A trajectory that is the unit circle gives the surface of revolution of the profile; a
    /// straight profile on a circle a cylinder or a cone.
    ///
    /// # Errors
    ///
    /// [`SweepError::Scale`] for a scale that is not finite; [`SweepError::Surface`] when a
    /// control point overflows.
    pub fn swung(
        profile: &NurbsCurve<2>,
        trajectory: &NurbsCurve<2>,
        scale: f64,
    ) -> Result<Self, SweepError> {
        if !scale.is_finite() {
            return Err(SweepError::Scale { scale });
        }
        product(profile, trajectory, |&[x, z], &[a, b]| {
            [scale * x * a, scale * x * b, z]
        })
    }
}

impl<const D: usize> NurbsSurface<D> {
    /// The translational sweep of `section` along `trajectory` (The NURBS Book §10.5):
    /// `S(u, v) = C(u) + T(v)` for polynomial curves, the control points `C_i + T_j` with the
    /// weights' products. The section is `u`, the trajectory `v`.
    ///
    /// # Errors
    ///
    /// [`SweepError::Surface`] when a control point overflows.
    pub fn translational(
        section: &NurbsCurve<D>,
        trajectory: &NurbsCurve<D>,
    ) -> Result<Self, SweepError> {
        product(section, trajectory, |c, t| {
            let mut sum = *c;
            for (s, x) in sum.iter_mut().zip(t) {
                *s += x;
            }
            sum
        })
    }

    /// The strip of degree 1 across `boundary` whose boundary is `curve` and whose derivative
    /// across it is the vector field `field` (the pin's
    /// `cross_boundary_derivs_vector_field`): the control lines `[P_i, P_i + V_i]` at the
    /// minimum sides and `[P_i - V_i, P_i]` at the maximum sides, on `[0, 0, 1, 1]` across
    /// and the curve's knots along, with the curve's weights on both lines. For a polynomial
    /// curve the cross derivative is `V(t)` exactly.
    ///
    /// # Errors
    ///
    /// [`SweepError::FieldKnots`] when the field is not on the curve's knot vector;
    /// [`SweepError::Surface`] when a control point overflows.
    pub fn derivative_strip(
        curve: &NurbsCurve<D>,
        field: &NurbsCurve<D>,
        boundary: Boundary,
    ) -> Result<Self, SweepError> {
        if curve.knot_vector() != field.knot_vector() {
            return Err(SweepError::FieldKnots);
        }
        let (moved_first, along_u) = match boundary {
            Boundary::UMin => (false, false),
            Boundary::UMax => (true, false),
            Boundary::VMin => (false, true),
            Boundary::VMax => (true, true),
        };
        let n = curve.points().len();
        let shifted: Vec<[f64; D]> = curve
            .points()
            .iter()
            .zip(field.points())
            .map(|(p, v)| {
                let mut q = *p;
                for (q, x) in q.iter_mut().zip(v) {
                    if moved_first {
                        *q -= x;
                    } else {
                        *q += x;
                    }
                }
                q
            })
            .collect();
        let base = curve.points().to_vec();
        let (first, second) = if moved_first {
            (shifted, base)
        } else {
            (base, shifted)
        };
        let weights = curve.weights().map(<[f64]>::to_vec);
        let across = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).map_err(|_| {
            SweepError::Surface(NurbsSurfaceError::Defect {
                why: "the strip's knots were refused",
            })
        })?;
        let along = curve.knot_vector().clone();
        let surface = if along_u {
            // Rows along the curve, two columns across.
            let points = first
                .iter()
                .zip(&second)
                .flat_map(|(a, b)| [*a, *b])
                .collect();
            let w = weights
                .map(|w| net(n, 2, w.iter().flat_map(|&x| [x, x]).collect()))
                .transpose()?;
            NurbsSurface::new(along, across, net(n, 2, points)?, w)
        } else {
            let points = first.into_iter().chain(second).collect();
            let w = weights
                .map(|w| net(2, n, w.iter().chain(&w).copied().collect()))
                .transpose()?;
            NurbsSurface::new(across, along, net(2, n, points)?, w)
        };
        surface.map_err(SweepError::Surface)
    }
}

impl<const D: usize> NurbsSurface<D> {
    /// The net indices `(row, column)` of each ruling's two control points, first row's (or
    /// column's) first, where the net is degree 1 with two rows (or, failing that, two
    /// columns): every point of the surface lies on the segment of a ruling's points moved
    /// along it. `None` for any other net. The one reading of a ruled net's shape, for
    /// [`NurbsSurface::extrusion_axis`] and readers that judge the rulings themselves.
    #[must_use]
    pub fn ruling_pairs(&self) -> Option<Vec<[(usize, usize); 2]>> {
        Some(self.rulings()?.collect())
    }

    /// The pairs [`Self::ruling_pairs`] lists, one at a time: whether there are any is read from the net's
    /// degrees and size alone, for a reader that pays for the rulings as it goes.
    #[must_use]
    pub fn rulings(&self) -> Option<impl ExactSizeIterator<Item = [(usize, usize); 2]>> {
        self.rulings_along(ParamAxis::U)
            .or_else(|| self.rulings_along(ParamAxis::V))
    }

    /// [`Self::ruling_pairs`] of the rulings that run in the parameter `axis`.
    fn pairs_along(&self, axis: ParamAxis) -> Option<Vec<[(usize, usize); 2]>> {
        Some(self.rulings_along(axis)?.collect())
    }

    /// [`Self::rulings`] of the rulings that run in the parameter `axis`.
    fn rulings_along(
        &self,
        axis: ParamAxis,
    ) -> Option<impl ExactSizeIterator<Item = [(usize, usize); 2]>> {
        let points = self.points();
        let (across, along) = match axis {
            ParamAxis::U => (points.nrows(), points.ncols()),
            ParamAxis::V => (points.ncols(), points.nrows()),
        };
        (self.degree(axis) == 1 && across == 2).then(|| {
            (0..along).map(move |k| match axis {
                ParamAxis::U => [(0, k), (1, k)],
                ParamAxis::V => [(k, 0), (k, 1)],
            })
        })
    }
}

impl NurbsSurface<3> {
    /// The sweep direction of a surface whose net is a constant extrusion (the pin's
    /// `net_extrusion_axis`): degree 1 with two rows (or, failing that, two columns), each
    /// pair across them of equal weight, and one translation for every pair, compared exactly
    /// on the homogeneous points (`d_i w_0 = d_0 w_i`). The unit direction from the first
    /// pair to the second; `None` where the net is not one.
    #[must_use]
    pub fn extrusion_axis(&self) -> Option<Vec3> {
        self.one_translation(&self.ruling_pairs()?)
    }

    /// How far past either side, in lengths of its domain, the surface carried on along the
    /// parameter `axis` is still the extrusion it is between them; `None` where it is not one that
    /// way, or for no length at all.
    ///
    /// Infinite where one translation takes every ruling's first control point to its second by
    /// [`Self::extrusion_axis`]'s exact comparison, on the rulings that run that way (so each way
    /// on its own for a net of two by two).
    ///
    /// Where the translations `d_i` differ (a turned net's, by its rounding) the rulings may meet
    /// a finite way on. With `e` the most any differs from `d_0`, the section `reach` lengths past a
    /// side is the first one, `C`, moved along `d_0`, but for at most `(1 + reach) e` at each point.
    /// The length given holds for the other parameter in the net's own domain only, where no
    /// control point counts negatively. It keeps two things there:
    /// - that is at most `tol`, a length;
    /// - the surface folds nowhere: no section does, closes up, or crosses another. Seen along the
    ///   fixed `n`, square to `d_0` and to the way from `C`'s first control point to its last, every
    ///   `d_i` keeps to one side of every leg `l` of every section's polygon: `n . (d_i x l) > 0`.
    ///   For `C`'s leg `l_0` and `d_0` it is at least `m`; the others change it by at most
    ///   `e |l_0| + 2 (1 + reach) e (|d_0| + e)`, kept to `m / 2`. A ruling's direction is a sum of
    ///   the `d_i` and a section's tangent one of its legs, none counted negatively (the
    ///   weights are positive, and equal along a ruling), so the surface's two partials keep
    ///   `n . (S_a x S_b) > 0`. Two of its points are apart by some of the one and some of the
    ///   other, so no two places give one point.
    #[must_use]
    pub fn extruded_past(&self, axis: ParamAxis, tol: f64) -> Option<f64> {
        let pairs = self.pairs_along(axis)?;
        if self.one_translation(&pairs).is_some() {
            return Some(f64::INFINITY);
        }
        let points = self.weighted_points().unwrap_or_else(|| self.points());
        let weights = self.weights();
        // the way from one control point to another, each coordinate exact but for its reading
        let way = |(i, j): (usize, usize), (k, l): (usize, usize)| -> Option<Vec3> {
            let w = |i, j| weights.map_or(Some(1.0), |w| w.get(i, j).copied());
            let (wa, wb) = (w(i, j)?, w(k, l)?);
            if !(wa > 0.0 && wb > 0.0) {
                return None;
            }
            let (wa, wb) = (X::of(wa), X::of(wb));
            let both = wa.mul(&wb);
            let [ax, ay, az] = *points.get(i, j)?;
            let [bx, by, bz] = *points.get(k, l)?;
            let [x, y, z] = [(ax, bx), (ay, by), (az, bz)].map(|(a, b)| {
                let apart = X::of(b).mul(&wa).sub(&X::of(a).mul(&wb));
                apart.quotient(&both)
            });
            Some(Vec3::new(x, y, z))
        };
        let (&[p0, q0], &[last, _]) = (pairs.first()?, pairs.last()?);
        let d0 = way(p0, q0)?;
        let n = d0.cross(way(p0, last)?).normalized()?.as_vec();
        // what a reading of a way, and the sums on it, may lose of its length
        let read = 16.0 * f64::EPSILON;
        let mut e = 0.0_f64;
        for &[p, q] in &pairs {
            let one_weight = weights.is_none_or(|w| w.get(p.0, p.1) == w.get(q.0, q.1));
            let d = way(p, q)?;
            if !one_weight {
                return None;
            }
            e = e.max((d - d0).length() + read * (d.length() + d0.length()));
        }
        let long = d0.length();
        let mut span = tol / e;
        for (&[p, _], &[q, _]) in pairs.iter().zip(pairs.iter().skip(1)) {
            let leg = way(p, q)?;
            let m = n.dot(d0.cross(leg)) - read * long * leg.length();
            span = span.min((0.5 * m - e * leg.length()) / (2.0 * e * (long + e)));
        }
        let reach = span - 1.0;
        (reach.is_finite() && reach > 0.0).then_some(reach)
    }

    /// The unit direction of the one translation that takes each of `pairs`' first control point
    /// to its second, both of one weight: compared exactly, on the homogeneous points
    /// ([`Self::extrusion_axis`]).
    fn one_translation(&self, pairs: &[[(usize, usize); 2]]) -> Option<Vec3> {
        let points = self.weighted_points().unwrap_or_else(|| self.points());
        let weights = self.weights();
        let at = |(i, j): (usize, usize)| -> Option<([f64; 3], f64)> {
            let w = weights.map_or(Some(1.0), |w| w.get(i, j).copied())?;
            Some((*points.get(i, j)?, w))
        };
        let mut reference: Option<([X; 3], f64)> = None;
        for &[p, q] in pairs {
            let ((a, wa), (b, wb)) = (at(p)?, at(q)?);
            if wa != wb || !wa.is_finite() || wa <= 0.0 {
                return None;
            }
            let [ax, ay, az] = a;
            let [bx, by, bz] = b;
            let delta = [
                X::difference(bx, ax),
                X::difference(by, ay),
                X::difference(bz, az),
            ];
            if let Some((first, first_weight)) = &reference {
                let (fw, w) = (X::of(*first_weight), X::of(wa));
                if delta
                    .iter()
                    .zip(first)
                    .any(|(d, r)| d.mul(&fw).sub(&r.mul(&w)).sign() != 0)
                {
                    return None;
                }
            } else {
                reference = Some((delta, wa));
            }
        }
        let ([x, y, z], w) = reference?;
        let w = X::of(w);
        let v = Vec3::new(x.quotient(&w), y.quotient(&w), z.quotient(&w));
        let len = v.length();
        (len.is_finite() && len > 0.0).then(|| v * (1.0 / len))
    }

    /// The sweep direction of a net that is an extrusion to within `tol` (a length): the net
    /// [`Self::extrusion_axis`] reads ([`Self::ruling_pairs`]), each pair across of one weight exactly, but the pairs'
    /// Cartesian translations each within `tol` of the first's rather than equal on the
    /// homogeneous points (a loft or a Boolean writes rational nets whose `w P` carry
    /// rounding). Every point of the surface then lies within `tol` of the first row's curve
    /// swept by the first translation, `C(u) + v a`, whose normal is one all along each
    /// ruling. The unit direction of the first translation; `None` where the net is not one.
    #[must_use]
    pub fn extrusion_within(&self, tol: f64) -> Option<Vec3> {
        let (v, off) = self.extrusion_spread()?;
        if off > tol {
            return None;
        }
        let len = v.length();
        (len.is_finite() && len > tol).then(|| v * (1.0 / len))
    }

    /// The first translation of a net whose pairs across ([`Self::ruling_pairs`]) are each of
    /// one weight exactly, and the largest distance of any pair's Cartesian translation from
    /// the first's: every point of the surface lies within that distance of the first row's
    /// curve swept by the first translation ([`Self::extrusion_within`] reads it against its
    /// `tol`). `None` where the net is not one, or a distance is NaN.
    #[must_use]
    pub fn extrusion_spread(&self) -> Option<(Vec3, f64)> {
        let points = self.points();
        let weights = self.weights();
        let at = |(i, j): (usize, usize)| -> Option<(Vec3, f64)> {
            let w = weights.map_or(Some(1.0), |w| w.get(i, j).copied())?;
            let [x, y, z] = *points.get(i, j)?;
            Some((Vec3::new(x, y, z), w))
        };
        let mut first: Option<Vec3> = None;
        let mut most = 0.0_f64;
        for [p, q] in self.ruling_pairs()? {
            let ((a, wa), (b, wb)) = (at(p)?, at(q)?);
            if wa != wb || !wa.is_finite() || wa <= 0.0 {
                return None;
            }
            let d = b - a;
            match first {
                Some(f) => {
                    let off = (d - f).length();
                    if off.is_nan() {
                        return None;
                    }
                    most = most.max(off);
                }
                None => first = Some(d),
            }
        }
        Some((first?, most))
    }
}
