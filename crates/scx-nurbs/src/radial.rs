// Written for solidcorex. Apache-2.0.
//! A certified range of a rational Bézier piece's squared distance from an axis (PF1846).
//!
//! Over a rational piece `S = sum w_ij P_ij B_i B_j / sum w_ij B_i B_j` (a curve's when the
//! second degree is 0), the point's coordinates across the axis are `a / w` and `b / w`, with
//! `a`, `b` and `w` polynomial pieces of degrees `(p, q)` whose Bernstein coefficients are the
//! homogeneous points' own (`(w P - w o) . x`, `(w P - w o) . y`, `w`). So the squared
//! distance is `N / D`, with `N = a^2 + b^2` and `D = w^2` polynomial pieces of degrees
//! `(2p, 2q)`, whose Bernstein coefficients are sums of products of pairs (`B_i B_k =
//! C(p, i) C(p, k) / C(2p, i + k) B_(i + k)`; the common `1 / C(2p, i + k)` of a coefficient is
//! left out of both, since only their quotient is read). With every weight positive every `D`
//! coefficient is, and `N / D` is a mean of the coefficient quotients `N_k / D_k` weighted by
//! `D_k B_k / D`, so it lies between the least and the greatest of them.
//!
//! On a circle about the axis `N = r^2 D` as polynomials, so every quotient is `r^2`: the
//! range of a rational arc's piece is its radius to rounding, where the control points' box
//! reaches its apex (`r sqrt 2` on a quarter arc). Elsewhere the greatest quotient is never
//! more than the greatest control point's squared distance (each `N` term is at most its `D`
//! term times that), so the upper end is never looser than the convex hull's.
//!
//! Every step runs in outward-rounded intervals ([`Ivl`]) from the coefficients' own
//! enclosures: nothing is sampled, and no tolerance is added.

use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, Vec3};

use crate::NurbsCurve;
use crate::bezier::binomial;

/// An interval holding `((S - o) . x)^2 + ((S - o) . y)^2` over a rational Bézier piece
/// (module docs): `net` its homogeneous Bernstein coefficients `(w X, w Y, w Z, w)` enclosed,
/// `degrees` `(p, q)` (`q = 0` for a curve), index `i (q + 1) + j`; `o` a point of the axis in
/// the same coordinates, enclosed; `x`, `y` a unit basis across it, taken as given. With
/// those, the squared distance from the axis. The lower end is at least 0.
///
/// `None` where a weight is not provably positive, a value is not finite, the net is not
/// `(p + 1) (q + 1)` points, or a degree's binomials are past `2^53`.
#[must_use]
pub fn radial_sq_range(
    net: &[[Ivl; 4]],
    degrees: (usize, usize),
    o: [Ivl; 3],
    x: Vec3,
    y: Vec3,
) -> Option<Ivl> {
    let (p, q) = degrees;
    let (x, y) = (
        [x.x, x.y, x.z].map(Ivl::from),
        [y.x, y.y, y.z].map(Ivl::from),
    );
    if net.len() != (p + 1) * (q + 1) {
        return None;
    }
    // (a, b, w) of each control point.
    let mut abw = Vec::with_capacity(net.len());
    for &[hx, hy, hz, w] in net {
        if !(w.lo > 0.0 && w.hi.is_finite()) {
            return None;
        }
        let rel = [hx - w * o[0], hy - w * o[1], hz - w * o[2]];
        let dot = |d: &[Ivl; 3]| rel[0] * d[0] + rel[1] * d[1] + rel[2] * d[2];
        abw.push((dot(&x), dot(&y), w));
    }
    let bu: Vec<Ivl> = (0..=p)
        .map(|i| binomial(p, i).map(Ivl::from))
        .collect::<Option<_>>()?;
    let bv: Vec<Ivl> = (0..=q)
        .map(|j| binomial(q, j).map(Ivl::from))
        .collect::<Option<_>>()?;
    let cols = 2 * q + 1;
    let zero = Ivl::from(0.0);
    let mut num = vec![zero; (2 * p + 1) * cols];
    let mut den = vec![zero; (2 * p + 1) * cols];
    for (s, &(a1, b1, w1)) in abw.iter().enumerate() {
        let (i1, j1) = (s / (q + 1), s % (q + 1));
        for (t, &(a2, b2, w2)) in abw.iter().enumerate().skip(s) {
            let (i2, j2) = (t / (q + 1), t % (q + 1));
            let c = *bu.get(i1)? * *bu.get(i2)? * *bv.get(j1)? * *bv.get(j2)?;
            let (n, d) = if s == t {
                (sq(a1) + sq(b1), sq(w1))
            } else {
                // the pairs (s, t) and (t, s) land on one coefficient: counted twice
                let two = Ivl::from(2.0);
                ((a1 * a2 + b1 * b2) * two, w1 * w2 * two)
            };
            let k = (i1 + i2) * cols + j1 + j2;
            *num.get_mut(k)? = *num.get(k)? + c * n;
            *den.get_mut(k)? = *den.get(k)? + c * d;
        }
    }
    let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
    for (n, d) in num.iter().zip(&den) {
        if !d.is_positive() {
            return None;
        }
        let r = *n / *d;
        lo = lo.min(r.lo);
        hi = hi.max(r.hi);
    }
    let out = Ivl::new(lo.max(0.0), hi);
    out.is_finite().then_some(out)
}

/// `x^2` as an interval, at least 0.
fn sq(x: Ivl) -> Ivl {
    let m = x * x;
    if x.lo <= 0.0 && x.hi >= 0.0 {
        Ivl::new(0.0, m.hi)
    } else {
        m
    }
}

impl NurbsCurve<3> {
    /// An interval holding the squared distance of every point of the curve over `[lo, hi]`
    /// from the axis through `o` across which `x` and `y` are a unit basis (taken as given):
    /// [`radial_sq_range`] of each knot-span piece's enclosed Bernstein coefficients (the
    /// blossoms of [`NurbsCurve::piece_bounds`]), joined. Exact to rounding on a rational
    /// arc about the axis. `None` where `[lo, hi]` is not finite and ordered or a piece's
    /// range is not certified.
    #[must_use]
    pub fn radial_sq_range(&self, lo: f64, hi: f64, o: Point3, x: Vec3, y: Vec3) -> Option<Ivl> {
        if !(lo < hi && lo.is_finite() && hi.is_finite()) {
            return None;
        }
        let mut cuts = vec![lo];
        cuts.extend(
            self.knot_vector()
                .breakpoints()
                .map(|(k, _)| k)
                .filter(|&k| k > lo && k < hi),
        );
        cuts.push(hi);
        let p = self.degree();
        let mut out: Option<Ivl> = None;
        for w in cuts.windows(2) {
            let (Some(&a), Some(&b)) = (w.first(), w.get(1)) else {
                return None;
            };
            let (coef, origin) = self.piece_coefficients(a, b)?;
            let [cx, cy, cz, cw] = &coef;
            let net: Vec<[Ivl; 4]> = (0..=p)
                .map(|k| Some([*cx.get(k)?, *cy.get(k)?, *cz.get(k)?, *cw.get(k)?]))
                .collect::<Option<_>>()?;
            let rel = [o.x, o.y, o.z]
                .iter()
                .zip(origin)
                .map(|(&a, b)| Ivl::from(a) - Ivl::from(b))
                .collect::<Vec<_>>();
            let rel = [*rel.first()?, *rel.get(1)?, *rel.get(2)?];
            let r = radial_sq_range(&net, (p, 0), rel, x, y)?;
            out = Some(out.map_or(r, |s| s.hull(r)));
        }
        out
    }

    /// The Bernstein coefficients, enclosed, of `w^2 (d^2 - r^2)` and of the weight `w` over
    /// `[lo, hi]`, a piece of one knot span: `d` the distance from the axis through `o` across
    /// which `x` and `y` are a unit basis (taken as given), so the first has the sign of `d - r`
    /// everywhere. `None` where `[lo, hi]` is not such a piece or a weight is not provably
    /// positive.
    #[must_use]
    pub fn radial_gap(
        &self,
        lo: f64,
        hi: f64,
        o: Point3,
        x: Vec3,
        y: Vec3,
        r: f64,
    ) -> Option<(Vec<Ivl>, Vec<Ivl>)> {
        let ([cx, cy, cz, weight], origin) = self.piece_coefficients(lo, hi)?;
        if !weight.iter().all(|w| w.is_positive()) {
            return None;
        }
        let from = o.to_array();
        let across = |d: Vec3| -> Vec<Ivl> {
            let d = d.to_array().map(Ivl::from);
            let off = (0..3)
                .filter_map(|i| {
                    let (a, b, d) = (*from.get(i)?, *origin.get(i)?, *d.get(i)?);
                    Some((Ivl::from(a) - Ivl::from(b)) * d)
                })
                .fold(Ivl::from(0.0), |s, t| s + t);
            let parts = cx.iter().zip(&cy).zip(&cz).zip(&weight);
            parts
                .map(|(((&a, &b), &c), &w)| a * d[0] + b * d[1] + c * d[2] - w * off)
                .collect()
        };
        let (a, b, r) = (across(x), across(y), Ivl::from(r));
        let p = self.degree();
        let zero = Ivl::from(0.0);
        let mut gap = vec![zero; 2 * p + 1];
        for i in 0..=p {
            for j in i..=p {
                let c = Ivl::from(binomial(p, i)?) * Ivl::from(binomial(p, j)?)
                    / Ivl::from(binomial(2 * p, i + j)?);
                let of = |v: &[Ivl]| Some(*v.get(i)? * *v.get(j)?);
                let rw = |k: usize| Some(*weight.get(k)? * r);
                let term = of(&a)? + of(&b)? - rw(i)? * rw(j)?;
                // the pairs (i, j) and (j, i) land on one coefficient: counted twice
                let twice = if i == j { 1.0 } else { 2.0 };
                let k = gap.get_mut(i + j)?;
                *k = *k + c * term * Ivl::from(twice);
            }
        }
        Some((gap, weight))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::conic::{CircularArc, ConicDegree};

    /// A whole rational circle (each degree's form) is its radius to rounding about its own
    /// axis, over the whole curve and over a part cut inside a span; about a parallel axis
    /// off its centre the range holds the true `[d - r, d + r]`'s samples.
    #[test]
    fn a_rational_circle_is_its_radius() {
        let arc = CircularArc {
            center: [1.0, -2.0, 0.5],
            x: [0.6, 0.8, 0.0],
            y: [-0.8, 0.6, 0.0],
            radius: 0.8,
            start: 0.0,
            end: 360.0,
        };
        let o = Point3::new(1.0, -2.0, 7.0);
        for degree in [
            ConicDegree::Quadratic,
            ConicDegree::Quartic,
            ConicDegree::Quintic,
        ] {
            let c = NurbsCurve::circular_arc(&arc, 1e-9, degree).unwrap_or_else(|e| panic!("{e}"));
            let (lo, hi) = (c.domain().min(), c.domain().max());
            for (a, b) in [(lo, hi), (lo + 0.1 * (hi - lo), lo + 0.13 * (hi - lo))] {
                let r = c
                    .radial_sq_range(a, b, o, Vec3::X, Vec3::Y)
                    .unwrap_or_else(|| panic!("range"));
                assert!(r.lo <= 0.64 && 0.64 <= r.hi, "{degree:?} {r:?}");
                assert!(r.hi - r.lo < 1e-12, "{degree:?} {r:?}");
            }
            let off = Point3::new(1.5, -2.0, 0.0);
            let r = c
                .radial_sq_range(lo, hi, off, Vec3::X, Vec3::Y)
                .unwrap_or_else(|| panic!("range"));
            for i in 0..=200 {
                let t = lo + (hi - lo) * f64::from(i) / 200.0;
                let p = c
                    .point(t, crate::Approach::Above)
                    .unwrap_or_else(|e| panic!("{e}"));
                let (dx, dy) = (p[0] - off.x, p[1] - off.y);
                let d2 = dx * dx + dy * dy;
                assert!(
                    r.lo - 1e-12 <= d2 && d2 <= r.hi + 1e-12,
                    "{d2} outside {r:?}"
                );
            }
        }
    }

    /// A rational curve is its stored numerators over its weights, not its rounded control
    /// points: a stub at `x = 100000001 / 3` seen from the axis through its first control point, a
    /// rounding of that number, is off that axis by the rounding.
    #[test]
    fn the_range_holds_the_stored_numerators() {
        let q = 100_000_001.0_f64;
        let knots =
            crate::KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap_or_else(|e| panic!("{e}"));
        let c = NurbsCurve::<3>::from_homogeneous(
            knots,
            vec![[q, 0.0, 0.0], [q, 0.0, 3.0]],
            vec![3.0, 3.0],
        )
        .unwrap_or_else(|e| panic!("{e}"));
        let [x, ..] = *c.points().first().unwrap_or_else(|| panic!("a point"));
        // `q - 3 x`, exact
        let off = scx_num::eft::fma(-3.0, x, q).abs() / 3.0;
        assert!(off > 1e-9, "{off}");
        let r = c
            .radial_sq_range(0.0, 1.0, Point3::new(x, 0.0, 0.0), Vec3::X, Vec3::Y)
            .unwrap_or_else(|| panic!("range"));
        assert!(r.hi.sqrt() >= off, "{off} outside {r:?}");
        assert!(r.hi.sqrt() < 1e-7, "{r:?}");
    }

    /// The line `x = 3` over `y` in `[-4, 4]` stands `y^2` past the square of the radius 3, whose
    /// Bernstein coefficients are `16, -16, 16`; with the weight 2 at both ends, four times that.
    #[test]
    fn the_gap_from_a_radius_is_its_bernstein_form() {
        let knots =
            crate::KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap_or_else(|e| panic!("{e}"));
        let c = NurbsCurve::<3>::from_homogeneous(
            knots,
            vec![[6.0, -8.0, 2.0], [6.0, 8.0, -4.0]],
            vec![2.0, 2.0],
        )
        .unwrap_or_else(|e| panic!("{e}"));
        let (gap, weight) = c
            .radial_gap(0.0, 1.0, Point3::ORIGIN, Vec3::X, Vec3::Y, 3.0)
            .unwrap_or_else(|| panic!("a gap"));
        // Rounded outward at every step, from terms of up to 100: some 3e-12 wide, against the 2e-5
        // and more a caller asks of it (twice the radius by its tolerance).
        let near = |x: Ivl, want: f64| x.lo <= want && want <= x.hi && x.hi - x.lo < 1e-11;
        assert_eq!((gap.len(), weight.len()), (3, 2));
        for (g, want) in gap.iter().zip([64.0, -64.0, 64.0]) {
            assert!(near(*g, want), "{gap:?}");
        }
        assert!(weight.iter().all(|w| near(*w, 2.0)), "{weight:?}");
    }
}
