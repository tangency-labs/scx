// Written for solidcorex. Apache-2.0.
//! The Bernstein form of one polynomial piece of a surface, for certificates (CN3).
//!
//! A certificate bounds an expression of the surface (a distance, a normal's sign) over a
//! box of parameters from the coefficients of its Bernstein form: the products, derivatives
//! and restrictions are `scx_algo::bernstein`'s, on the forms this module gives. The pin's
//! `Bernstein`/`Bezier` extraction lived in each certificate (`certificate.rs`,
//! `surface/nurbs_invert.rs`) beside its own rounding; here the piece is exact: the surface
//! restricted to the box ([`NurbsSurface::restrict`]) is one Bezier piece, whose control
//! points are its Bernstein coefficients, so no coefficient is computed beyond the splits'.

use scx_algo::bernstein::Bernstein2;
use scx_num::extent2d::Extent2d;

use crate::{NurbsSurface, NurbsSurfaceError, ParamAxis, RestrictCause, Result};

/// The numerators and the weight of one polynomial piece of a surface over `[0, 1]^2`, the box
/// mapped to the unit square: `S(s, t) = coordinates(s, t) / weight(s, t)` for a rational
/// piece and `coordinates(s, t)` for a polynomial one.
///
/// The coordinates are the Bernstein forms of `w P` (or `P`); every operation of
/// [`Bernstein2`] (products, derivatives, sums) applies to them directly.
#[derive(Debug, Clone, PartialEq)]
pub struct BernsteinForm<const D: usize> {
    coordinates: Vec<Bernstein2>,
    weight: Option<Bernstein2>,
}

impl<const D: usize> BernsteinForm<D> {
    /// The forms of the `D` coordinates (of `w P` when rational), in order.
    #[must_use]
    pub fn coordinates(&self) -> &[Bernstein2] {
        &self.coordinates
    }

    /// The weight's form, for a rational piece.
    #[must_use]
    pub const fn weight(&self) -> Option<&Bernstein2> {
        self.weight.as_ref()
    }

    /// The degrees `(p, q)` of the piece.
    #[must_use]
    pub fn degrees(&self) -> (usize, usize) {
        self.coordinates.first().map_or((0, 0), Bernstein2::degrees)
    }

    /// The point at `(s, t)` of the unit square (de Casteljau).
    #[must_use]
    pub fn point(&self, s: f64, t: f64) -> [f64; D] {
        let w = self.weight.as_ref().map_or(1.0, |w| w.eval(s, t));
        let mut out = [0.0; D];
        for (o, c) in out.iter_mut().zip(&self.coordinates) {
            *o = c.eval(s, t) / w;
        }
        out
    }

    /// The piece over `[s0, s1] x [t0, t1]` of the unit square, reparametrised to it (the
    /// forms' [`Bernstein2::restrict`]).
    #[must_use]
    pub fn restrict(&self, s0: f64, s1: f64, t0: f64, t1: f64) -> Self {
        Self {
            coordinates: self
                .coordinates
                .iter()
                .map(|c| c.restrict(s0, s1, t0, t1))
                .collect(),
            weight: self.weight.as_ref().map(|w| w.restrict(s0, s1, t0, t1)),
        }
    }
}

const FORM: NurbsSurfaceError = NurbsSurfaceError::Defect {
    why: "a restricted piece is not a Bezier patch",
};

impl<const D: usize> NurbsSurface<D> {
    /// The Bernstein form of the surface over the box `uv`, which must lie within one span of
    /// each direction (no knot strictly inside it): the box is mapped to the unit square, so
    /// `form.point(s, t)` is `S(u0 + s (u1 - u0), v0 + t (v1 - v0))`. Exact up to the rounding
    /// of the splits at the box's ends (none for a box that is a span).
    ///
    /// # Errors
    ///
    /// [`NurbsSurfaceError::Restrict`] over [`RestrictCause::Interior`] for a knot inside the
    /// box, and over `Outside` or `Empty` as [`NurbsSurface::restrict`]; its splits' errors
    /// (an unclamped end) as they come.
    pub fn bernstein_over(&self, uv: &Extent2d) -> Result<BernsteinForm<D>> {
        self.check_box(uv)?;
        for (axis, lo, hi) in [
            (ParamAxis::U, uv.x_min(), uv.x_max()),
            (ParamAxis::V, uv.y_min(), uv.y_max()),
        ] {
            let ks = self.knots(axis);
            let next = ks.get(ks.partition_point(|&k| k <= lo));
            if let Some(&knot) = next.filter(|&&k| k < hi) {
                return Err(NurbsSurfaceError::Restrict(RestrictCause::Interior {
                    axis,
                    knot,
                }));
            }
        }
        let piece = self.restrict(uv)?;
        let (p, q) = (piece.degree(ParamAxis::U), piece.degree(ParamAxis::V));
        let net = piece.points();
        if net.nrows() != p + 1 || net.ncols() != q + 1 {
            return Err(FORM);
        }
        let form = |data: &[[f64; D]], k: usize| -> Result<Bernstein2> {
            Bernstein2::new(
                p,
                q,
                data.iter().filter_map(|x| x.get(k).copied()).collect(),
            )
            .map_err(|_| FORM)
        };
        let (numerators, weight) = match (piece.weighted_points(), piece.weights()) {
            (Some(wp), Some(w)) => (
                wp.points(),
                Some(Bernstein2::new(p, q, w.points().to_vec()).map_err(|_| FORM)?),
            ),
            _ => (net.points(), None),
        };
        let coordinates = (0..D)
            .map(|k| form(numerators, k))
            .collect::<Result<Vec<_>>>()?;
        Ok(BernsteinForm {
            coordinates,
            weight,
        })
    }

    /// The Bernstein form over every span box of the surface (a span along U by a span
    /// along V, U-major, each box with its form), as [`Self::bernstein_over`] gives each.
    /// For a surface clamped in both directions the pieces come from one refinement that
    /// raises every interior knot to the degree (a knot insertion per distinct knot along
    /// each direction, then each piece read off the refined net), so the cost is that of
    /// the refinement and not a restriction of the whole surface per box; the coefficients
    /// agree with [`Self::bernstein_over`]'s up to the rounding of the insertions. Any other
    /// surface is taken box by box.
    ///
    /// # Errors
    ///
    /// Those of [`Self::insert_knot`] and [`Self::bernstein_over`].
    pub fn bernstein_patches(&self) -> Result<Vec<(Extent2d, BernsteinForm<D>)>> {
        let spans = |kv: &scx_nurbs::KnotVector| -> Vec<(f64, f64)> {
            kv.breakpoints()
                .map(|(k, _)| k)
                .collect::<Vec<_>>()
                .windows(2)
                .filter_map(|w| match *w {
                    [a, b] if a < b => Some((a, b)),
                    _ => None,
                })
                .collect()
        };
        let (us, vs) = (
            spans(self.knot_vector(ParamAxis::U)),
            spans(self.knot_vector(ParamAxis::V)),
        );
        let boxes = us.iter().flat_map(|&(u0, u1)| {
            vs.iter()
                .filter_map(move |&(v0, v1)| Extent2d::from_bounds(u0, v0, u1, v1))
        });
        // one pass per line (`decompose_line`) needs clamped knots and no interior knot
        // past the degree; any other surface is taken box by box
        let fits = |a: ParamAxis| {
            let kv = self.knot_vector(a);
            let (lo, hi) = kv.ends();
            kv.is_clamped()
                && kv
                    .breakpoints()
                    .all(|(k, m)| k <= lo || k >= hi || m <= self.degree(a))
        };
        if !(fits(ParamAxis::U) && fits(ParamAxis::V)) {
            return boxes.map(|b| Ok((b, self.bernstein_over(&b)?))).collect();
        }
        let (p, q) = (self.degree(ParamAxis::U), self.degree(ParamAxis::V));
        // the homogeneous net, `D + 1` values a point (`w P` then `w`), row-major
        let stride = D + 1;
        let (rows, cols) = (self.points().nrows(), self.points().ncols());
        let mut net: Vec<f64> = Vec::with_capacity(rows * cols * stride);
        match (self.weighted_points(), self.weights()) {
            (Some(wp), Some(w)) => {
                for (x, &wi) in wp.points().iter().zip(w.points()) {
                    net.extend_from_slice(x);
                    net.push(wi);
                }
            }
            _ => {
                for x in self.points().points() {
                    net.extend_from_slice(x);
                    net.push(1.0);
                }
            }
        }
        // along V: each row of `cols` points
        let mut along_v = Vec::new();
        let mut cols2 = 0;
        for r in 0..rows {
            let line = net
                .get(r * cols * stride..(r + 1) * cols * stride)
                .ok_or(FORM)?;
            let d = decompose_line(self.knots(ParamAxis::V), q, line, stride).ok_or(FORM)?;
            cols2 = d.len() / stride;
            along_v.extend(d);
        }
        // along U: each column of `rows` points
        let mut column = Vec::with_capacity(rows * stride);
        let mut columns = Vec::with_capacity(cols2);
        for c in 0..cols2 {
            column.clear();
            for r in 0..rows {
                let at = (r * cols2 + c) * stride;
                column.extend_from_slice(along_v.get(at..at + stride).ok_or(FORM)?);
            }
            columns.push(decompose_line(self.knots(ParamAxis::U), p, &column, stride).ok_or(FORM)?);
        }
        let rows2 = columns.first().map_or(0, |c| c.len() / stride);
        if rows2 != us.len() * p + 1 || cols2 != vs.len() * q + 1 {
            return Err(FORM);
        }
        let rational = self.weights().is_some();
        let mut out = Vec::with_capacity(us.len() * vs.len());
        for (b, (iu, iv)) in
            boxes.zip((0..us.len()).flat_map(|iu| (0..vs.len()).map(move |iv| (iu, iv))))
        {
            // value `k` of control point `(i, j)` of the piece
            let value = |i: usize, j: usize, k: usize| -> Option<f64> {
                columns
                    .get(iv * q + j)?
                    .get((iu * p + i) * stride + k)
                    .copied()
            };
            let form = |k: usize| -> Result<Bernstein2> {
                let c = (0..=p)
                    .flat_map(|i| (0..=q).map(move |j| value(i, j, k)))
                    .collect::<Option<Vec<f64>>>()
                    .ok_or(FORM)?;
                Bernstein2::new(p, q, c).map_err(|_| FORM)
            };
            let coordinates = (0..D).map(form).collect::<Result<Vec<_>>>()?;
            let weight = if rational { Some(form(D)?) } else { None };
            out.push((
                b,
                BernsteinForm {
                    coordinates,
                    weight,
                },
            ));
        }
        Ok(out)
    }
}

/// The Bezier pieces of one clamped line of homogeneous points (`stride` values each) over
/// `knots` of degree `p`, every interior knot raised to `p` in one pass (Piegl and Tiller's
/// A5.6, `DecomposeCurve`: the knot insertions' convex combinations, piece by piece), as one
/// line of `pieces * p + 1` points, neighbouring pieces sharing their end point. `None` for
/// a line whose length does not match its knots.
fn decompose_line(knots: &[f64], p: usize, line: &[f64], stride: usize) -> Option<Vec<f64>> {
    let n = line.len() / stride;
    if p == 0 || knots.len() != n + p + 1 || line.len() != n * stride {
        return None;
    }
    let m = knots.len() - 1;
    let pt = |i: usize| line.get(i * stride..(i + 1) * stride);
    let mut piece: Vec<f64> = line.get(..(p + 1) * stride)?.to_vec();
    let mut next: Vec<f64> = vec![0.0; (p + 1) * stride];
    let mut out: Vec<f64> = Vec::with_capacity(line.len() * p);
    let mut alphas = vec![0.0; p];
    let (mut a, mut b) = (p, p + 1);
    let knot = |i: usize| knots.get(i).copied();
    while b < m {
        let i = b;
        while b < m && knot(b + 1)? == knot(b)? {
            b += 1;
        }
        let mult = b - i + 1;
        if mult < p {
            let numer = knot(b)? - knot(a)?;
            for j in (mult + 1..=p).rev() {
                *alphas.get_mut(j - mult - 1)? = numer / (knot(a + j)? - knot(a)?);
            }
            let r = p - mult;
            for j in 1..=r {
                let save = r - j;
                let s = mult + j;
                for k in (s..=p).rev() {
                    let alpha = *alphas.get(k - s)?;
                    for c in 0..stride {
                        let hi = *piece.get(k * stride + c)?;
                        let lo = *piece.get((k - 1) * stride + c)?;
                        *piece.get_mut(k * stride + c)? = alpha * hi + (1.0 - alpha) * lo;
                    }
                }
                if b < m {
                    for c in 0..stride {
                        *next.get_mut(save * stride + c)? = *piece.get(p * stride + c)?;
                    }
                }
            }
        }
        // the piece is done: keep all of it but its last point, which the next piece starts at
        out.extend_from_slice(piece.get(..p * stride)?);
        if b < m {
            for i in p.saturating_sub(mult)..=p {
                let src = pt(b - p + i)?;
                next.get_mut(i * stride..(i + 1) * stride)?
                    .copy_from_slice(src);
            }
            core::mem::swap(&mut piece, &mut next);
            a = b;
            b += 1;
        }
    }
    out.extend_from_slice(piece.get(p * stride..(p + 1) * stride)?);
    Some(out)
}

#[cfg(test)]
mod tests {
    use scx_nurbs::KnotVector;

    use crate::{Net, NurbsSurface, ParamAxis};

    /// A rational surface, quadratic along U with a double knot, cubic along V with a single
    /// and a double knot, its points and weights all distinct.
    fn mixed() -> NurbsSurface<3> {
        let u = KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.3, 0.6, 0.6, 1.0, 1.0, 1.0]).unwrap();
        let v = KnotVector::new(
            3,
            vec![0.0, 0.0, 0.0, 0.0, 0.25, 0.5, 0.5, 2.0, 2.0, 2.0, 2.0],
        )
        .unwrap();
        let (rows, cols) = (u.point_count(), v.point_count());
        #[allow(clippy::cast_precision_loss)]
        let points = (0..rows)
            .flat_map(|i| {
                (0..cols).map(move |j| {
                    let (x, y) = (i as f64, j as f64);
                    [x + 0.1 * y * y, y - 0.2 * x, 0.05 * x * x * y]
                })
            })
            .collect();
        #[allow(clippy::cast_precision_loss)]
        let weights = (0..rows)
            .flat_map(|i| (0..cols).map(move |j| 0.7 + 0.1 * ((i * 3 + j) % 5) as f64))
            .collect();
        NurbsSurface::new(
            u,
            v,
            Net::new(rows, cols, points).unwrap(),
            Some(Net::new(rows, cols, weights).unwrap()),
        )
        .unwrap()
    }

    /// `bernstein_patches` gives every span box, U-major, each with the form
    /// `bernstein_over` gives it, to rounding.
    #[test]
    fn patches_agree_with_each_box_s_form() {
        let s = mixed();
        let patches = s.bernstein_patches().unwrap();
        let spans = |a| -> Vec<(f64, f64)> {
            let k: Vec<f64> = s.knot_vector(a).breakpoints().map(|(k, _)| k).collect();
            k.windows(2).map(|w| (w[0], w[1])).collect()
        };
        let (us, vs) = (spans(ParamAxis::U), spans(ParamAxis::V));
        assert_eq!(patches.len(), us.len() * vs.len());
        for (n, (b, form)) in patches.iter().enumerate() {
            let ((u0, u1), (v0, v1)) = (us[n / vs.len()], vs[n % vs.len()]);
            assert_eq!(
                (b.x_min(), b.x_max(), b.y_min(), b.y_max()),
                (u0, u1, v0, v1)
            );
            let want = s.bernstein_over(b).unwrap();
            let pairs = form
                .coordinates()
                .iter()
                .zip(want.coordinates())
                .chain(form.weight().zip(want.weight()));
            for (got, want) in pairs {
                assert_eq!(got.degrees(), want.degrees());
                for (g, w) in got.coefficients().iter().zip(want.coefficients()) {
                    assert!((g - w).abs() <= 1e-13 * (1.0 + w.abs()), "{g} {w}");
                }
            }
        }
    }
}
