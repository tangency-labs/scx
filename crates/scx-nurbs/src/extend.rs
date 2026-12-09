// Written for solidcorex (docs/research/78-step8-idiom-prep.md §2.5, LO1). Apache-2.0.
//! A curve continued past its domain by its end pieces' own polynomials: the same curve over
//! a wider domain, with no fit.
//!
//! Past either end of its domain a curve already evaluates its end piece's polynomial
//! ([`NurbsCurve`]); [`NurbsCurve::extended`] writes that continuation as control points over
//! a domain that covers the ask. At the high end `b`, with `k` the last non-empty span:
//!
//! - the knots `U[..=k]` are kept, `b` follows `p` times as an interior knot (the joint), and
//!   the new end `e` follows `p + 1` times;
//! - the points whose knot window lies in `U[..=k]` and `b` are kept bit for bit (for end
//!   knots clamped at `b`, every point is), so the curve on its own domain evaluates as
//!   before, bit for bit;
//! - the `p` new points are the end piece's blossom `f(b, .., b, e, .., e)` (`p - j` copies
//!   of `b`, `j` of `e`, for `j = 1..=p`), evaluated by de Boor's recurrence with one
//!   argument per level, on the homogeneous points for a rational curve (a conic stays on its
//!   conic).
//!
//! The polynomial past the joint is the end piece itself, so the curve is smooth to every
//! order across it; the knot of multiplicity `p` there is the representation's, not a crease.
//! The low end is the same on the reversed curve (negation is exact).
//!
//! The new points are rounded once per de Boor level, as any evaluation is; the arguments
//! lie past the span, so each level extrapolates and the rounding grows with the length of
//! the extension against the end span's knots. [`CompatibleCurves::extended_bounded`] carries
//! a running bound of it: at a level whose coefficients are `alpha` and `1 - alpha` (computed
//! as `a` and `b`), each input coordinate's error is multiplied by at most `A = |a| + |b|`, and
//! the level adds the rounding of `alpha`, of `1 - alpha` and of the combination,
//! `gamma_12 (A + 1)` of the level's largest input coordinate, the bound itself rounded up by
//! `gamma_4` a level. The bound is in the coordinates as stored (homogeneous on a rational
//! curve, its weights counted as coordinates).
//!
//! At the pin, the Natural mode of `Surface::extended_by_distance` (`surface/extend.rs`) keeps
//! the source's net and knots bit for bit and appends spans after the end knot at
//! multiplicity `p`, as here. Its Tangent, Curvature and Ruled modes are
//! `scx_nurbs_surface::SideRows`; its distance solve is not here.

use scx_num::certified::gamma;
use scx_num::extent1d::Extent1d;

use crate::curve::split_weights;
use crate::point::{Control, Weighted};
use crate::{CompatibleCurves, KnotVector, NurbsCurve, NurbsError, Result};

/// The continuation of polygons on `knots` past the high end of the domain, to `end`.
struct Continuation<'a> {
    knots: &'a [f64],
    degree: usize,
    /// The last non-empty span: `U[span] < U[span + 1] = high`.
    span: usize,
    high: f64,
    end: f64,
}

impl<'a> Continuation<'a> {
    fn new(knots: &'a KnotVector, end: f64) -> Self {
        let high = knots.domain().max();
        let u = knots.knots();
        // `U[p] < high`, so at least `p + 1` knots lie below it and the span is at least `p`.
        let span = u.partition_point(|&k| k < high).saturating_sub(1);
        Self {
            knots: u,
            degree: knots.degree(),
            span,
            high,
            end,
        }
    }

    /// `U[..=span]`, then `high` `p` times and `end` `p + 1` times.
    fn knots(&self) -> Result<KnotVector> {
        let p = self.degree;
        let kept = self.knots.get(..=self.span).ok_or(SHORT)?;
        let knots = kept
            .iter()
            .copied()
            .chain(core::iter::repeat_n(self.high, p))
            .chain(core::iter::repeat_n(self.end, p + 1))
            .collect();
        KnotVector::new(p, knots)
    }

    /// The continued polygon (`span + 1 + p` points) and a bound on how far each of its
    /// coordinates is from the exact continuation's of a polygon whose coordinates are each
    /// within `err` of `old`'s (module docs).
    fn polygon<P: Control>(&self, old: &[P], err: f64) -> Option<(Vec<P>, f64)> {
        let (p, k) = (self.degree, self.span);
        let base = old.get(k.checked_sub(p)?..=k)?;
        let mut out = Vec::with_capacity(k + 1 + p);
        out.extend_from_slice(old.get(..=k - p)?);
        let mut args = Vec::with_capacity(p);
        let mut scratch = Vec::with_capacity(p + 1);
        let mut bound = err;
        // The points whose window `U[i+1..=i+p]` reaches past `span`: kept where the old
        // window past `span` is `high` already (clamped end knots), else the blossom.
        for i in k - p + 1..=k {
            let past = self.knots.get(k + 1..=i + p)?;
            if past.iter().all(|&t| t == self.high) {
                out.push(*old.get(i)?);
            } else {
                args.clear();
                args.extend_from_slice(self.knots.get(i + 1..=k)?);
                args.extend(core::iter::repeat_n(self.high, i + p - k));
                let (x, e) = self.blossom(base, &args, err, &mut scratch)?;
                out.push(x);
                bound = bound.max(e);
            }
        }
        for j in 1..=p {
            args.clear();
            args.extend(core::iter::repeat_n(self.high, p - j));
            args.extend(core::iter::repeat_n(self.end, j));
            let (x, e) = self.blossom(base, &args, err, &mut scratch)?;
            out.push(x);
            bound = bound.max(e);
        }
        Some((out, bound))
    }

    /// The blossom of the last span's polynomial at `args` (`p` values): de Boor's
    /// recurrence on `base = P[span-p..=span]` with argument `args[r - 1]` at level `r`; and
    /// the running bound of its coordinates' error from `err` on `base`'s (module docs).
    fn blossom<P: Control>(
        &self,
        base: &[P],
        args: &[f64],
        err: f64,
        d: &mut Vec<P>,
    ) -> Option<(P, f64)> {
        let (p, k, u) = (self.degree, self.span, self.knots);
        d.clear();
        d.extend_from_slice(base);
        let mut e = err;
        for (r, &t) in (1..=p).zip(args) {
            let size = d.get(r - 1..)?.iter().fold(0.0_f64, |m, x| m.max(x.size()));
            let mut gain = 0.0_f64;
            for j in (r..=p).rev() {
                let i = k - p + j;
                let (lo, hi) = (*u.get(i)?, *u.get(i + p + 1 - r)?);
                // `hi >= U[span + 1] > U[span] >= lo`: the span's own knots bracket it.
                let alpha = (t - lo) / (hi - lo);
                gain = gain.max(alpha.abs() + (1.0 - alpha).abs());
                let (a, b) = (*d.get(j)?, *d.get(j - 1)?);
                *d.get_mut(j)? = P::affine(alpha, 1.0 - alpha, a, b);
            }
            let grown = gain * (1.0 + gamma(4));
            e = (grown * e + gamma(12) * (grown + 1.0) * size) * (1.0 + gamma(4));
        }
        Some((*d.get(p)?, e))
    }
}

/// An index the knot vector's invariants rule out was missing.
const SHORT: NurbsError = NurbsError::Defect {
    why: "a continued polygon's index is outside the knot vector",
};

/// The weights of continued homogeneous points are positive; else the first that is not.
fn check_positive<const D: usize>(points: &[Weighted<D>], n: usize) -> Result<()> {
    match points
        .iter()
        .position(|q| q.weight.is_nan() || q.weight <= 0.0)
    {
        Some(at) => Err(NurbsError::Weight {
            index: at % n.max(1),
            weight: points.get(at).map_or(f64::NAN, |q| q.weight),
        }),
        None => Ok(()),
    }
}

/// Which ends to continue for `to` against `domain`, as the high-end targets of the curve
/// and of its reversal: `(Some(e), _)` past the high end, `(_, Some(-e))` past the low end.
fn ends(domain: Extent1d, to: Extent1d) -> (Option<f64>, Option<f64>) {
    let high = (to.max() > domain.max()).then_some(to.max());
    let low = (to.min() < domain.min()).then_some(-to.min());
    (high, low)
}

impl<const D: usize> NurbsCurve<D> {
    /// The same curve over a domain that covers `to`: each end piece continued as its own
    /// polynomial (rational: on the homogeneous points) past the end `to` reaches beyond, to
    /// `to`'s end there (module docs). An end `to` does not pass is kept as it is; a `to`
    /// inside the domain gives the curve, cloned.
    ///
    /// The curve on its own domain is unchanged, its knots and points bit for bit where the
    /// continued end's knots are clamped. Each continued end becomes an interior knot of
    /// multiplicity `p`; the curve is smooth to every order there.
    ///
    /// # Errors
    ///
    /// `Refused`: [`NurbsError::Weight`] where a continued rational curve's new weight is not
    /// positive (its denominator may vanish past the domain), naming the weight's index and
    /// value; [`NurbsError::PointNotFinite`] where a new point overflows.
    pub fn extended(&self, to: Extent1d) -> Result<Self> {
        let (high, low) = ends(self.domain(), to);
        let mut curve = match high {
            Some(e) => self.continued(e)?,
            None => self.clone(),
        };
        if let Some(e) = low {
            curve = curve.reversed().continued(e)?.reversed();
        }
        Ok(curve)
    }

    /// The curve continued past its high end to `end`.
    fn continued(&self, end: f64) -> Result<Self> {
        let plan = Continuation::new(self.knot_vector(), end);
        let knots = plan.knots()?;
        match self.weights().zip(self.weighted_points()) {
            None => Self::new(
                knots,
                plan.polygon(self.points(), 0.0).ok_or(SHORT)?.0,
                None,
            ),
            Some((w, wp)) => {
                let h: Vec<Weighted<D>> = wp
                    .iter()
                    .zip(w)
                    .map(|(&point, &weight)| Weighted { point, weight })
                    .collect();
                let (points, _) = plan.polygon(&h, 0.0).ok_or(SHORT)?;
                check_positive(&points, points.len())?;
                let (weighted, weights) = split_weights(points);
                Self::from_homogeneous(knots, weighted, weights)
            }
        }
    }
}

impl<const D: usize> CompatibleCurves<D> {
    /// Every curve continued over a domain that covers `to`: [`NurbsCurve::extended`] of
    /// each, bit for bit, with the same conditions and errors (a weight's index is within its
    /// curve).
    pub fn extended(&self, to: Extent1d) -> Result<Self> {
        Ok(self.extended_bounded(to, 0.0)?.0)
    }

    /// [`Self::extended`], and a certified bound on how far each control coordinate of the
    /// result (homogeneous on rational curves, the weights counted) is from the exact
    /// continuation's of curves whose coordinates are each within `err` of these (module
    /// docs): `err` where nothing is continued.
    ///
    /// # Errors
    ///
    /// Those of [`Self::extended`].
    pub fn extended_bounded(&self, to: Extent1d, err: f64) -> Result<(Self, f64)> {
        let (high, low) = ends(self.knot_vector().domain(), to);
        let (mut curves, mut bound) = match high {
            Some(e) => self.continued(e, err)?,
            None => (self.clone(), err),
        };
        if let Some(e) = low {
            let (c, b) = curves.reversed().continued(e, bound)?;
            (curves, bound) = (c.reversed(), b);
        }
        Ok((curves, bound))
    }

    /// Every curve continued past the high end to `end`, with the bound from `err`.
    fn continued(&self, end: f64, err: f64) -> Result<(Self, f64)> {
        let plan = Continuation::new(self.knot_vector(), end);
        let knots = plan.knots()?;
        let n = self.knot_vector().point_count();
        let m = knots.point_count();
        match self.weights().zip(self.weighted_points()) {
            None => {
                let (points, bound) = continue_each(&plan, self.points(), n, m, err)?;
                Ok((Self::new(knots, self.count(), points, None)?, bound))
            }
            Some((w, wp)) => {
                let h: Vec<Weighted<D>> = wp
                    .iter()
                    .zip(w)
                    .map(|(&point, &weight)| Weighted { point, weight })
                    .collect();
                let (points, bound) = continue_each(&plan, &h, n, m, err)?;
                check_positive(&points, m)?;
                let (weighted, weights) = split_weights(points);
                Ok((
                    Self::from_homogeneous(knots, self.count(), weighted, weights)?,
                    bound,
                ))
            }
        }
    }
}

/// The continuation of each run of `n` points, `m` points each, one after another, and the
/// largest bound.
fn continue_each<P: Control>(
    plan: &Continuation<'_>,
    polygons: &[P],
    n: usize,
    m: usize,
    err: f64,
) -> Result<(Vec<P>, f64)> {
    let mut out = Vec::with_capacity(polygons.len() / n.max(1) * m);
    let mut bound = err;
    for polygon in polygons.chunks_exact(n.max(1)) {
        let (points, b) = plan.polygon(polygon, err).ok_or(SHORT)?;
        out.extend(points);
        bound = bound.max(b);
    }
    Ok((out, bound))
}

#[cfg(test)]
mod tests {
    use scx_num::extent1d::Extent1d;

    use crate::{Approach, CompatibleCurves, KnotVector, NurbsCurve, NurbsError};

    fn ext(a: f64, b: f64) -> Extent1d {
        Extent1d::new(a, b).unwrap()
    }

    /// A cubic on clamped knots, and one whose high end knots are not clamped.
    fn cubic(clamped: bool, rational: bool) -> NurbsCurve<3> {
        let knots = if clamped {
            vec![-1.0, -1.0, -1.0, -1.0, 0.25, 0.25, 1.5, 3.0, 3.0, 3.0, 3.0]
        } else {
            vec![-1.0, -1.0, -1.0, -1.0, 0.25, 0.25, 1.5, 3.0, 3.5, 4.25, 5.0]
        };
        let points = vec![
            [0.0, 0.0, 0.0],
            [1.0, 2.0, -1.0],
            [2.0, -1.0, 0.5],
            [3.0, 0.5, 2.0],
            [4.0, 3.0, -2.0],
            [5.0, 1.0, 1.0],
            [6.0, -2.0, 0.0],
        ];
        // Weights whose denominator stays positive out to the tests' boxes: a continuation
        // where it vanishes is refused (`a_vanishing_denominator_is_refused`).
        let weights = rational.then(|| vec![1.0, 0.9, 1.1, 1.0, 1.05, 0.95, 1.0]);
        NurbsCurve::new(KnotVector::new(3, knots).unwrap(), points, weights).unwrap()
    }

    fn at(c: &NurbsCurve<3>, t: f64) -> [f64; 3] {
        c.point(t, Approach::Above).unwrap()
    }

    fn close(p: [f64; 3], q: [f64; 3], tol: f64) -> bool {
        p.iter()
            .zip(&q)
            .all(|(a, b)| (a - b).abs() <= tol * (1.0 + a.abs()))
    }

    /// The old domain bit for bit (clamped ends), the source's own end-piece continuation
    /// past it, and a joint of multiplicity `p` at each continued end.
    #[test]
    fn a_continued_curve_is_the_same_curve() {
        for rational in [false, true] {
            let c = cubic(true, rational);
            let e = c.extended(ext(-2.0, 4.5)).unwrap();
            assert_eq!(e.domain(), ext(-2.0, 4.5));
            let u = e.knots();
            assert_eq!(&u[..4], &[-2.0; 4]);
            assert_eq!(&u[4..7], &[-1.0; 3], "the low joint, multiplicity p");
            assert_eq!(&u[u.len() - 7..u.len() - 4], &[3.0; 3], "the high joint");
            assert_eq!(&e.points()[3..10], c.points(), "the old net, bit for bit");
            for i in 0..=80 {
                let t = -1.0 + 4.0 * f64::from(i) / 80.0;
                assert_eq!(at(&e, t), at(&c, t), "{rational} at {t}: bit for bit");
            }
            for i in 0..=40 {
                let t = -2.0 + f64::from(i) / 40.0;
                assert!(close(at(&e, t), at(&c, t), 1e-12), "{rational} at {t}");
                let t = 3.0 + 1.5 * f64::from(i) / 40.0;
                assert!(close(at(&e, t), at(&c, t), 1e-12), "{rational} at {t}");
            }
        }
    }

    /// End knots that are not clamped: the points whose window reaches past the end are
    /// the blossom; the curve on its domain and past it is the same.
    #[test]
    fn unclamped_end_knots_continue_the_end_piece() {
        for rational in [false, true] {
            let c = cubic(false, rational);
            assert_eq!(c.domain(), ext(-1.0, 3.0));
            let e = c.extended(ext(-1.0, 4.0)).unwrap();
            assert_eq!(e.domain(), ext(-1.0, 4.0));
            for i in 0..=100 {
                let t = -1.0 + 5.0 * f64::from(i) / 100.0;
                assert!(close(at(&e, t), at(&c, t), 1e-12), "{rational} at {t}");
            }
        }
    }

    /// A cubic polynomial written as a Bezier curve: the new points are its blossom
    /// `f(x, y, z) = a0 + a1 (x + y + z) / 3 + a2 (xy + yz + zx) / 3 + a3 xyz` at
    /// `(1, 1, e)`, `(1, e, e)`, `(e, e, e)`, by coefficient identity.
    #[test]
    fn the_new_points_are_the_polynomial_blossom() {
        let a = [
            [1.0, -2.0, 0.5],
            [3.0, 1.0, -1.0],
            [-2.0, 0.25, 4.0],
            [0.5, 1.5, -0.75],
        ];
        let f = |x: f64, y: f64, z: f64| {
            let (s1, s2, s3) = ((x + y + z) / 3.0, (x * y + y * z + z * x) / 3.0, x * y * z);
            core::array::from_fn::<f64, 3, _>(|k| {
                a[0][k] + a[1][k] * s1 + a[2][k] * s2 + a[3][k] * s3
            })
        };
        let points = vec![
            f(0.0, 0.0, 0.0),
            f(0.0, 0.0, 1.0),
            f(0.0, 1.0, 1.0),
            f(1.0, 1.0, 1.0),
        ];
        let knots = vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0];
        let c = NurbsCurve::new(KnotVector::new(3, knots).unwrap(), points, None).unwrap();
        let e = c.extended(ext(0.0, 2.5)).unwrap();
        assert_eq!(
            e.knots(),
            &[0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 2.5, 2.5, 2.5, 2.5]
        );
        assert_eq!(&e.points()[..4], c.points());
        let want = [f(1.0, 1.0, 2.5), f(1.0, 2.5, 2.5), f(2.5, 2.5, 2.5)];
        for (got, want) in e.points()[4..].iter().zip(want) {
            assert!(close(*got, want, 1e-14), "{got:?} against {want:?}");
        }
        // And the curve is the polynomial past the old end.
        for i in 0..=30 {
            let t = 1.0 + 1.5 * f64::from(i) / 30.0;
            assert!(close(at(&e, t), f(t, t, t), 1e-13), "at {t}");
        }
    }

    /// A rational quarter circle continued stays on its circle.
    #[test]
    fn a_continued_conic_stays_on_its_conic() {
        let h = core::f64::consts::FRAC_1_SQRT_2;
        let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let points = vec![[1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];
        let c = NurbsCurve::new(knots, points, Some(vec![1.0, h, 1.0])).unwrap();
        let e = c.extended(ext(-1.5, 2.0)).unwrap();
        assert!(e.weights().unwrap().iter().all(|&w| w > 0.0));
        for i in 0..=70 {
            let t = -1.5 + 3.5 * f64::from(i) / 70.0;
            let p = e.point(t, Approach::Above).unwrap();
            assert!(
                (scx_num::fmath::hypot(p[0], p[1]) - 1.0).abs() <= 1e-14,
                "at {t}: {p:?}"
            );
        }
    }

    /// A continued weight that is not positive is refused, naming it.
    #[test]
    fn a_vanishing_denominator_is_refused() {
        let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let points = vec![[0.0, 0.0], [1.0, 1.0], [2.0, 0.0]];
        let c = NurbsCurve::new(knots, points, Some(vec![1.0, 5.0, 0.1])).unwrap();
        // The blossom's weight f(1, e) = 5 (1 - e) + 0.1 e is negative at e = 3.
        let err = c.extended(ext(0.0, 3.0)).unwrap_err();
        assert!(
            matches!(err, NurbsError::Weight { index: 3, .. }),
            "{err:?}"
        );
        assert!(c.extended(ext(0.0, 1.01)).is_ok());
    }

    /// Compatible curves continue as each curve does, bit for bit; a `to` inside gives them
    /// back unchanged.
    #[test]
    fn compatible_curves_continue_one_by_one() {
        for rational in [false, true] {
            let a = cubic(false, rational);
            let b = {
                let w = a
                    .weights()
                    .map(|w| w.iter().map(|x| x * 1.5 + 0.25).collect());
                let pts = a
                    .points()
                    .iter()
                    .map(|p| [p[1], -p[0], p[2] + 1.0])
                    .collect();
                NurbsCurve::new(a.knot_vector().clone(), pts, w).unwrap()
            };
            let all = CompatibleCurves::from_curves(&[a.clone(), b.clone()]).unwrap();
            let to = ext(-1.75, 3.5);
            let got = all.extended(to).unwrap();
            let one: Vec<NurbsCurve<3>> = (0..got.count()).filter_map(|i| got.curve(i)).collect();
            assert_eq!(one, vec![a.extended(to).unwrap(), b.extended(to).unwrap()]);
            assert_eq!(all.extended(ext(0.0, 1.0)).unwrap(), all);
        }
    }
    /// The parabola `(t, t^2)` on `[0, 0.3]` (a Bezier of `(0, 0)`, `(0.15, 0)`, `(0.3,
    /// 0.09)`) continued to `1` and then back to `-2`: its new points are the blossom's
    /// closed forms, `((t1 + t2) / 2, t1 t2)`, within the running bound, which grows with
    /// the extrapolation and starts from the error given.
    #[test]
    fn the_bound_holds_the_closed_form_blossom() {
        let c = NurbsCurve::new(
            KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.3, 0.3, 0.3]).unwrap(),
            vec![[0.0, 0.0], [0.15, 0.0], [0.3, 0.09]],
            None,
        )
        .unwrap();
        let curves = CompatibleCurves::from_curves(&[c]).unwrap();
        let (x, bound) = curves.extended_bounded(ext(-2.0, 1.0), 0.0).unwrap();
        assert!(bound > 0.0 && bound < 1e-10, "{bound}");
        let blossom = |a: f64, b: f64| [f64::midpoint(a, b), a * b];
        let want = [
            blossom(-2.0, -2.0),
            blossom(-2.0, 0.0),
            blossom(0.0, 0.0),
            blossom(0.0, 0.3),
            blossom(0.3, 0.3),
            blossom(0.3, 1.0),
            blossom(1.0, 1.0),
        ];
        assert_eq!(x.points().len(), want.len());
        // the data's own decimals: within an ulp or two of the closed form
        let slack = 4.0 * f64::EPSILON;
        for (p, w) in x.points().iter().zip(want) {
            for (a, b) in p.iter().zip(w) {
                assert!((a - b).abs() <= bound + slack, "{p:?} {w:?} {bound}");
            }
        }
        let (_, from) = curves.extended_bounded(ext(-2.0, 1.0), 1e-9).unwrap();
        assert!(from >= 1e-9 && from > bound);
        let (_, none) = curves.extended_bounded(ext(0.0, 0.3), 1e-9).unwrap();
        assert_eq!(none, 1e-9);
    }

    /// An exact fraction (`i128` over a positive `i128`), for the continuation's blossom in
    /// rational arithmetic.
    #[derive(Clone, Copy)]
    struct Frac(i128, i128);

    fn gcd(a: i128, b: i128) -> i128 {
        if b == 0 { a.abs() } else { gcd(b, a % b) }
    }

    impl Frac {
        fn new(n: i128, d: i128) -> Self {
            let g = gcd(n, d).max(1) * d.signum();
            Self(n / g, d / g)
        }

        /// The exact value of a double of few bits (the tests' data are dyadic fractions).
        fn of(x: f64) -> Self {
            if x == 0.0 {
                return Self::new(0, 1);
            }
            let bits = x.to_bits();
            let exp = i32::try_from((bits >> 52) & 0x7ff).unwrap();
            let frac = i128::from(bits & ((1 << 52) - 1));
            let (mant, e) = if exp == 0 {
                (frac, -1074)
            } else {
                (frac | (1 << 52), exp - 1075)
            };
            let mant = if x < 0.0 { -mant } else { mant };
            if e >= 0 {
                Self::new(mant << e, 1)
            } else {
                Self::new(mant, 1_i128 << (-e))
            }
        }

        fn add(self, o: Self) -> Self {
            Self::new(self.0 * o.1 + o.0 * self.1, self.1 * o.1)
        }

        fn sub(self, o: Self) -> Self {
            self.add(Self(-o.0, o.1))
        }

        fn mul(self, o: Self) -> Self {
            Self::new(self.0 * o.0, self.1 * o.1)
        }

        fn div(self, o: Self) -> Self {
            Self::new(self.0 * o.1, self.1 * o.0)
        }

        /// The nearest double (the fractions here are of a few bits over small denominators).
        #[allow(clippy::cast_precision_loss)]
        fn to_f64(self) -> f64 {
            self.0 as f64 / self.1 as f64
        }
    }

    /// The blossom at `args` of the polynomial with Bezier coefficients `h` on `[lo, hi]`, in
    /// exact arithmetic: `sum_j h_j e_j(s)`, `e_j` the sum over the `j`-subsets of
    /// the arguments of the product of `s_i` over the subset and `1 - s_i` outside it,
    /// `s_i = (args_i - lo) / (hi - lo)`. No de Boor recurrence.
    fn exact_blossom(h: &[Frac], lo: f64, hi: f64, args: &[f64]) -> Frac {
        let p = args.len();
        let one = Frac::new(1, 1);
        let s: Vec<Frac> = args
            .iter()
            .map(|&t| {
                Frac::of(t)
                    .sub(Frac::of(lo))
                    .div(Frac::of(hi).sub(Frac::of(lo)))
            })
            .collect();
        let mut total = Frac::new(0, 1);
        for mask in 0..1_usize << p {
            let mut term = one;
            for (i, &si) in s.iter().enumerate() {
                term = term.mul(if mask >> i & 1 == 1 { si } else { one.sub(si) });
            }
            let j = mask.count_ones() as usize;
            total = total.add(term.mul(h[j]));
        }
        total
    }

    /// A rational Bezier piece of `degree` on `[0, 0.75]` continued past both ends: every
    /// new homogeneous point (`w P` and `w`, as stored) is the polynomial's blossom at its
    /// knot window, in exact rational arithmetic, within the running bound; the old net is
    /// kept bit for bit. The piece's length is not a power of two, so the de Boor levels
    /// round.
    #[test]
    fn a_rational_continuation_is_the_exact_blossom_within_the_bound() {
        let cases: [(usize, Vec<[f64; 2]>, Vec<f64>); 2] = [
            // a conic
            (
                2,
                vec![[1.0, 0.0], [1.0, 1.0], [0.0, 1.0]],
                vec![1.0, 0.5, 1.0],
            ),
            (
                3,
                vec![[0.0, 0.0], [0.5, 1.5], [2.0, 1.0], [3.0, -0.25]],
                vec![1.0, 0.875, 1.125, 1.0],
            ),
        ];
        for (degree, points, weights) in cases {
            let (lo, hi) = (0.0, 0.75);
            let mut knots = vec![lo; degree + 1];
            knots.extend(vec![hi; degree + 1]);
            let c = NurbsCurve::new(
                KnotVector::new(degree, knots).unwrap(),
                points,
                Some(weights),
            )
            .unwrap();
            let (wp, w) = (c.weighted_points().unwrap(), c.weights().unwrap());
            // the homogeneous coefficients of each coordinate, and of the weight
            let hom: Vec<Vec<Frac>> = (0..3)
                .map(|k| {
                    (0..=degree)
                        .map(|i| Frac::of(if k < 2 { wp[i][k] } else { w[i] }))
                        .collect()
                })
                .collect();
            for (to, err) in [
                (ext(-0.5, 1.0), 0.0),
                (ext(0.0, 1.125), 1e-9),
                (ext(-0.5, 0.75), 0.0),
            ] {
                let curves = CompatibleCurves::from_curves(core::slice::from_ref(&c)).unwrap();
                let (x, bound) = curves.extended_bounded(to, err).unwrap();
                let e = x.curve(0).unwrap();
                assert!(bound >= err && bound < 1e-6, "{degree} {to:?}: {bound}");
                let u = e.knots();
                let (ewp, ew) = (e.weighted_points().unwrap(), e.weights().unwrap());
                let mut worst = 0.0_f64;
                for i in 0..ew.len() {
                    // the knot window of point `i`
                    let args = &u[i + 1..=i + degree];
                    let got = [ewp[i][0], ewp[i][1], ew[i]];
                    for (k, g) in got.iter().enumerate() {
                        let want = exact_blossom(&hom[k], lo, hi, args).to_f64();
                        worst = worst.max((g - want).abs());
                        assert!(
                            (g - want).abs() <= bound + 4.0 * f64::EPSILON * want.abs(),
                            "{degree} {to:?} point {i} coordinate {k}: {g} against {want} (bound {bound})"
                        );
                    }
                }
                assert!(worst <= bound, "{degree} {to:?}: {worst} against {bound}");
                // the weights stay positive (a conic's denominator) over the new domain
                assert!(ew.iter().all(|&w| w > 0.0));
            }
        }
    }
}
