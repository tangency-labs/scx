// Written for solidcorex. Apache-2.0.
//! How far a net folds at a knot line where only its position is sure to run on, from one
//! polynomial along the line (row PF7255).
//!
//! With `T` the partial along the line and `A`, `B` the partials across it from below and above,
//! the normals either side are `A x T` and `B x T`, and `(A x T) x (B x T) = T (T . (A x B))` but
//! for its sign: the two normals agree where the triple product is 0. In homogeneous coordinates
//! `P = (w S, w)` the triple product is `det(P, P_t, P_a, P_b) / w^4`, since each partial of `P` is `w`
//! times the point's own and a multiple of `P`. The determinant is one polynomial along the line, of
//! degree `4 q - 1`. Where the joint is smooth it is 0, so its Bernstein coefficients are what
//! the rounding leaves of terms that cancel, over the whole span at once. An enclosure of the two normals over a
//! part of the line does not see that they turn together, and narrows only with the part.

use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_nurbs::Approach;
use scx_nurbs_surface::ParamAxis;
use scx_nurbs_surface::bezier::{Hb, Patch, patch_at};

use crate::surface::Surface;

/// A polynomial by its Bernstein coefficients, enclosed.
type Poly = Vec<Ivl>;
/// A row of homogeneous points along the line.
type Row = Vec<[Ivl; 4]>;

/// The pairs of coordinates of a two by two minor, and the pairs left with the sign of the product in
/// the expansion of a four by four determinant by its first two rows.
const MINORS: [([usize; 2], [usize; 2], bool); 6] = [
    ([0, 1], [2, 3], true),
    ([0, 2], [1, 3], false),
    ([0, 3], [1, 2], true),
    ([1, 2], [0, 3], true),
    ([1, 3], [0, 2], false),
    ([2, 3], [0, 1], true),
];

impl Surface {
    /// The most the size of `T . (A x B)` is over `part`, a part of the knot line `at` of `axis` (a line
    /// of constant `u` for [`ParamAxis::U`]) by its two ends along the other axis: `T` the partial
    /// along the line, `A` and `B` those across it from below and above, each of the piece
    /// [`crate::patch::Patch::at_from`] reads there, carried on past its ends as that is. `None` for another kind
    /// than a net and where the line is not one knot as often repeated as the degree (the net's own
    /// row of points is then the line, the same from both sides).
    #[must_use]
    pub fn joint_fold(&self, axis: ParamAxis, at: f64, part: (f64, f64)) -> Option<f64> {
        let Self::Nurbs(net) = self else {
            return None;
        };
        let other = match axis {
            ParamAxis::U => ParamAxis::V,
            ParamAxis::V => ParamAxis::U,
        };
        let n = net.formula();
        let below = net.copy_span(axis, at, Approach::Below)?;
        let above = net.copy_span(axis, at, Approach::Above)?;
        // The one piece the whole part is on: read from both its ends, as a middle may round onto
        // the line above it.
        let along = net.copy_span(other, part.0, Approach::Above)?;
        if part.0 < part.1 && net.copy_span(other, part.1, Approach::Below)? != along {
            return None;
        }
        let on_one_row = if below.turns == above.turns {
            below.span + n.degree(axis) == above.span
        } else {
            self.closes_on_one_row(axis)
        };
        if !on_one_row {
            return None;
        }
        let patch = |s: usize| match axis {
            ParamAxis::U => patch_at(n, s, along.span),
            ParamAxis::V => patch_at(n, along.span, s),
        };
        let (lower, upper) = (patch(below.span)?, patch(above.span)?);
        let across = n.degree(axis);
        // Read about a point of the line, so that the terms are of the net's own size.
        let [x, y, z, w] = *row(&lower, axis, across, [0.0; 3])?.first()?;
        let o = [x, y, z].map(|c| (c / w).mid());
        let line = row(&lower, axis, across, o)?;
        let pick = |p: Point2| match axis {
            ParamAxis::U => p.x,
            ParamAxis::V => p.y,
        };
        let rate =
            |lo: f64, hi: f64, d: usize| Ivl::from(d as f64) / (Ivl::from(hi) - Ivl::from(lo));
        let less = |a: &[[Ivl; 4]], b: &[[Ivl; 4]], by: Ivl| -> Row {
            (a.iter().zip(b))
                .map(|(&[ax, ay, az, aw], &[bx, b_y, bz, bw])| {
                    [ax - bx, ay - b_y, az - bz, aw - bw].map(|d| d * by)
                })
                .collect()
        };
        let a = less(
            &line,
            &row(&lower, axis, across.checked_sub(1)?, o)?,
            rate(pick(lower.lo), pick(lower.hi), across),
        );
        let b = less(
            &row(&upper, axis, 1, o)?,
            &line,
            rate(pick(upper.lo), pick(upper.hi), across),
        );
        let t = n.knots(other);
        let (from, to) = (*t.get(along.span)?, *t.get(along.span + 1)?);
        let q = line.len().checked_sub(1)?;
        let t = less(line.get(1..)?, &line, rate(from, to, q));
        // The part in the span's own parameter, 0 to 1 over the span.
        let own = net.turned_home(other, along.turns, Ivl::new(part.0, part.1));
        let of = |x: f64| (Ivl::from(x) - Ivl::from(from)) / (Ivl::from(to) - Ivl::from(from));
        let ends = [of(own.lo), of(own.hi)];
        let fold = over(det4([&line, &t, &a, &b]), ends);
        let w = over(line.iter().map(|p| p[3]).collect(), ends);
        let least = w.iter().map(|w| w.lo).fold(f64::INFINITY, f64::min);
        let most = fold.iter().map(|c| c.mag()).fold(0.0_f64, f64::max);
        let most = (Ivl::from(most) / Ivl::from(least).square().square()).hi;
        (least > 0.0 && most.is_finite()).then_some(most)
    }

    /// Whether one copy of a net with a period along `axis` meets the next on one row of points: its
    /// first and last rows are the same, bit for bit, and are the surface there (the knots at both ends
    /// are repeated as often as the degree). The two copies are then one curve there, with no step
    /// between them, not even a rounding.
    #[must_use]
    pub fn closes_on_one_row(&self, axis: ParamAxis) -> bool {
        let Self::Nurbs(net) = self else {
            return false;
        };
        let n = net.formula();
        let kv = n.knot_vector(axis);
        let (a, b) = kv.ends();
        let times = |at: f64| (kv.breakpoints()).any(|(k, m)| k == at && m >= kv.degree());
        let points = n.points();
        let (rows, columns) = match axis {
            ParamAxis::U => (points.nrows(), points.ncols()),
            ParamAxis::V => (points.ncols(), points.nrows()),
        };
        let Some(last) = rows.checked_sub(1) else {
            return false;
        };
        let place = |k: usize, j: usize| match axis {
            ParamAxis::U => (k, j),
            ParamAxis::V => (j, k),
        };
        let point = |k: usize, j: usize| {
            let (r, c) = place(k, j);
            let p = n.weighted_points().unwrap_or(points).get(r, c)?;
            let w = match n.weights() {
                Some(w) => *w.get(r, c)?,
                None => 1.0,
            };
            Some((*p, w))
        };
        times(a)
            && times(b)
            && (0..columns).all(|j| point(0, j).is_some_and(|p| Some(p) == point(last, j)))
    }
}

/// The Bernstein coefficients over `lo` to `hi` of the polynomial whose coefficients over 0 to 1 are `c`:
/// de Casteljau's two halves, at the one end and then at the other's place in what is left, which
/// is never short. An end may lie past 0 or 1.
fn over(mut c: Poly, [lo, hi]: [Ivl; 2]) -> Poly {
    let one = Ivl::from(1.0);
    let step = |c: &mut [Ivl], s: Ivl| {
        for i in 1..c.len() {
            if let [a, b] = c.get_mut(i - 1..=i).unwrap_or_default() {
                *a = (one - s) * *a + s * *b;
            }
        }
    };
    let cuts = if hi.mid() > 0.5 {
        [(hi, true), (lo / hi, false)]
    } else {
        [(lo, false), ((hi - lo) / (one - lo), true)]
    };
    for (s, first) in cuts {
        // The first half's coefficients are the triangle's first entries, the second's its last. Read
        // from the other end, the first half is the second.
        let s = if first { one - s } else { s };
        if first {
            c.reverse();
        }
        for left in (2..=c.len()).rev() {
            if let Some(c) = c.get_mut(..left) {
                step(c, s);
            }
        }
        if first {
            c.reverse();
        }
    }
    c
}

/// The `k`-th row of `p`'s points across `axis`, about `o`.
fn row(p: &Patch, axis: ParamAxis, k: usize, o: [f64; 3]) -> Option<Row> {
    let (du, dv) = p.degrees;
    let point = |&([x, y, z, w], [ex, ey, ez, ew]): &Hb| {
        let held = |x: f64, e: f64| Ivl::from(x) + Ivl::new(-e, e);
        let w = held(w, ew);
        let [ox, oy, oz] = o.map(|o| Ivl::from(o) * w);
        [held(x, ex) - ox, held(y, ey) - oy, held(z, ez) - oz, w]
    };
    let at = |j: usize| match axis {
        ParamAxis::U => k * (dv + 1) + j,
        ParamAxis::V => j * (dv + 1) + k,
    };
    let count = match axis {
        ParamAxis::U => dv,
        ParamAxis::V => du,
    };
    (0..=count).map(|j| p.net.get(at(j)).map(point)).collect()
}

/// The determinant of four rows of polynomials of four coordinates.
fn det4([p, t, a, b]: [&[[Ivl; 4]]; 4]) -> Poly {
    let along = |r: &[[Ivl; 4]], k: usize| -> Poly {
        (r.iter().map(|x| x.get(k).copied().unwrap_or(Ivl::whole()))).collect()
    };
    let minor = |r: &[[Ivl; 4]], s: &[[Ivl; 4]], [i, j]: [usize; 2]| {
        sum(
            &product(&along(r, i), &along(s, j)),
            &product(&along(r, j), &along(s, i)),
            false,
        )
    };
    let mut out: Option<Poly> = None;
    for (own, left, plus) in MINORS {
        let term = product(&minor(p, t, own), &minor(a, b, left));
        let from = out.unwrap_or_else(|| vec![Ivl::from(0.0); term.len()]);
        out = Some(sum(&from, &term, plus));
    }
    out.unwrap_or_default()
}

fn sum(a: &[Ivl], b: &[Ivl], plus: bool) -> Poly {
    (a.iter().zip(b))
        .map(|(x, y)| if plus { *x + *y } else { *x - *y })
        .collect()
}

/// The product of two polynomials in Bernstein form.
fn product(a: &[Ivl], b: &[Ivl]) -> Poly {
    let (m, n) = (a.len().saturating_sub(1), b.len().saturating_sub(1));
    let (of_a, of_b, of) = (choices(m), choices(n), choices(m + n));
    let mut out = vec![Ivl::from(0.0); m + n + 1];
    for (i, (x, ca)) in a.iter().zip(&of_a).enumerate() {
        for ((y, cb), o) in b.iter().zip(&of_b).zip(out.iter_mut().skip(i)) {
            *o = *o + *x * *y * *ca * *cb;
        }
    }
    out.iter().zip(of).map(|(x, c)| *x / c).collect()
}

/// The binomial coefficients of `n`, enclosed.
fn choices(n: usize) -> Poly {
    let mut row = vec![Ivl::from(1.0)];
    for _ in 0..n {
        let mut next = vec![Ivl::from(1.0)];
        next.extend(row.windows(2).map(|w| match w {
            [a, b] => *a + *b,
            _ => Ivl::from(0.0),
        }));
        next.push(Ivl::from(1.0));
        row = next;
    }
    row
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use std::sync::Arc;

    use scx_num::extent2d::Extent2d;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};

    use super::*;
    use crate::Torus;

    /// The quarter arcs of a torus net meet smoothly, near the origin and 16384 along `x` from it.
    #[test]
    fn a_torus_net_does_not_fold_where_its_arcs_meet() {
        for x in [0.0, 16384.0] {
            let at = Point3::new(x, 2.0, -3.0);
            let f = Frame::new(at, Vec3::new(0.3, -0.2, 0.9), Vec3::X).unwrap();
            let t = Torus::new(
                f,
                Length::from_mm(3.0),
                Length::from_mm(1.0),
                Sense::Forward,
            );
            let whole = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
            let s = Surface::Nurbs(Arc::new(t.unwrap().to_nurbs(&whole).unwrap()));
            for axis in [ParamAxis::U, ParamAxis::V] {
                let fold = s.joint_fold(axis, 0.5, (0.26, 0.27)).unwrap();
                // |T| |A| |B| is some 2 pi 4 * (2 pi)^2 there
                assert!(fold < 1e-6, "{axis:?} at {x}: {fold}");
            }
        }
    }

    /// `t^2 - t` over parts of its line, one of them past both ends.
    #[test]
    fn a_polynomial_is_read_over_another_part_of_its_line() {
        let f = |t: f64| t * t - t;
        for (lo, hi) in [
            (0.25, 0.5),
            (-0.5, 1.5),
            (-0.25, -0.125),
            (-0.25, 0.0),
            (1.0, 1.25),
            (0.0, 1.0),
        ] {
            let c = [0.0, -0.5, 0.0].map(Ivl::from).to_vec();
            let got = over(c, [lo, hi].map(Ivl::from));
            // the middle coefficient is where the tangents at the ends meet
            let middle = f(lo) + 0.5 * (hi - lo) * (2.0 * lo - 1.0);
            for (g, want) in got.iter().zip([f(lo), middle, f(hi)]) {
                assert!(
                    (g.mid() - want).abs() < 1e-14 && g.hi - g.lo < 1e-13,
                    "{lo} {hi}: {got:?}"
                );
            }
        }
    }

    /// Two knots a rounding apart, whose middle rounds onto the upper: the fold is the one of the
    /// piece between them, not the flat one's above (review 1279E). A part over both is on no one piece.
    #[test]
    fn a_part_is_read_on_its_own_piece() {
        let (a, b) = (1.0 + f64::EPSILON, 1.0 + 2.0 * f64::EPSILON);
        let vs = [a, b, 2.0];
        let pts = ([-1.0, 0.0, 1.0].iter())
            .flat_map(|&u| vs.map(|v| [u, v - a, if u == 1.0 && v == a { 1.0 } else { 0.0 }]))
            .collect();
        let us = KnotVector::new(1, vec![-1.0, -1.0, 0.0, 1.0, 1.0]).unwrap();
        let kv = KnotVector::new(1, vec![a, a, b, 2.0, 2.0]).unwrap();
        let net = NurbsSurface::new(us, kv, Net::new(3, 3, pts).unwrap(), None);
        let s = Surface::Nurbs(Arc::new(net.unwrap()));
        assert_eq!(0.5 * (a + b), b);
        assert!(s.joint_fold(ParamAxis::U, 0.0, (a, b)).unwrap() >= 1.0);
        assert!(s.joint_fold(ParamAxis::U, 0.0, (b, 2.0)).unwrap() < 1e-9);
        assert!(s.joint_fold(ParamAxis::U, 0.0, (a, 2.0)).is_none());
    }

    /// Two planes, `z = 0` and `z = c x`, meet along `y`: `T` is the unit along it, `A = (1, 0, 0)`
    /// and `B = (1, 0, c)`, so the triple product is `c` in size at any weight along the line.
    #[test]
    fn a_ridge_folds_vits_slope() {
        for c in [1.0, 1e-3] {
            let xs = [-1.0_f64, 0.0, 1.0];
            let pts = (xs.iter())
                .flat_map(|x| [0.0, 1.0].map(|y| [*x, y, c * x.max(0.0)]))
                .collect();
            let us = KnotVector::new(1, vec![-1.0, -1.0, 0.0, 1.0, 1.0]).unwrap();
            let vs = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            let net = NurbsSurface::new(us, vs, Net::new(3, 2, pts).unwrap(), None);
            let s = Surface::Nurbs(Arc::new(net.unwrap()));
            let fold = s.joint_fold(ParamAxis::U, 0.0, (0.2, 0.4)).unwrap();
            assert!((c..c * (1.0 + 1e-12)).contains(&fold), "{fold}");
            let past = s.joint_fold(ParamAxis::U, 0.0, (-0.1, 0.2)).unwrap();
            assert!((c..c * (1.0 + 1e-12)).contains(&past), "{past}");
            assert!(s.joint_fold(ParamAxis::V, 0.5, (0.2, 0.4)).is_none());
        }
    }
}
