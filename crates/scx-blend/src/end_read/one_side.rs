// Written for solidcorex. Apache-2.0.
//! The side of a parameter line a stretch of a pcurve lies on, proved with no tolerance: by the
//! signs of its Bernstein coefficients' differences from the line.

use scx_curve::Curve2;
use scx_num::expansion::Expansion;
use scx_num::interval::Ivl;
use scx_nurbs::{Approach, NurbsCurve};

/// The one sign of the values taken in, zeros aside; spent where two differ or one is not known.
#[derive(Debug, Clone, Copy)]
struct OneSign(i32);

impl OneSign {
    fn take(&mut self, sign: i32) -> Option<()> {
        if sign * self.0 < 0 {
            return None;
        }
        if sign != 0 {
            self.0 = sign;
        }
        Some(())
    }

    fn take_ivl(&mut self, x: Ivl) -> Option<()> {
        if x.lo > 0.0 {
            self.take(1)
        } else if x.hi < 0.0 {
            self.take(-1)
        } else {
            (x.lo == 0.0 && x.hi == 0.0).then_some(())
        }
    }
}

/// The side of the line `x[k] = line` that `curve` lies on over the whole stretch between `from`
/// and `to`: -1 below it, 1 above. It may touch the line, at its end above all, but goes past it nowhere, by
/// no rounding either. `None` where it does, where it stays on the line, and where that is not known.
///
/// Of a NURBS curve `(q / w)[k] - line` has the sign of `q[k] - line w`, a spline whose coefficients
/// are taken exactly from the stored points. Over a whole span they are read as they are; over
/// a part of one its Bezier coefficients are enclosed from them, so the error is a rounding of the
/// distances from the line and not of the parameters, and a coefficient at a knot met by the
/// full number of its span's knots is exact.
pub(super) fn one_side(
    curve: &Curve2,
    k: usize,
    line: &Expansion,
    [from, to]: [f64; 2],
) -> Option<f64> {
    let (a, b) = (from.min(to), from.max(to));
    if !(a < b && a.is_finite() && b.is_finite()) {
        return None;
    }
    let mut seen = OneSign(0);
    match curve {
        // linear in the parameter: its ends say all
        Curve2::Line(l) => {
            let (o, d) = (l.origin(), l.direction());
            let (o, d) = if k == 0 { (o.x, d.x) } else { (o.y, d.y) };
            for t in [a, b] {
                let at = Expansion::of(o).add(&Expansion::of(d).mul(&Expansion::of(t)));
                seen.take(at.sub(line).sign())?;
            }
        }
        Curve2::Nurbs(n) => spline(n, k, line, [a, b], &mut seen)?,
        _ => {
            let box_ = curve.enclose_over(a, b);
            let x = (if k == 0 { box_.x } else { box_.y }) - line.enclosure();
            if x.hi <= 0.0 {
                seen.take(-1)?;
            } else if x.lo >= 0.0 {
                seen.take(1)?;
            }
        }
    }
    (seen.0 != 0).then(|| f64::from(seen.0))
}

/// [`one_side`] of a NURBS curve over `[a, b]`.
#[allow(clippy::float_cmp)] // a knot is met at the knot itself
fn spline(
    n: &NurbsCurve<2>,
    k: usize,
    line: &Expansion,
    [a, b]: [f64; 2],
    seen: &mut OneSign,
) -> Option<()> {
    let (p, vector, over) = (n.degree(), n.knot_vector(), n.domain());
    // past its domain a rational curve's weight need not be positive
    if a < over.min() || b > over.max() {
        return None;
    }
    let coefficient = |i: usize| -> Option<Expansion> {
        match n.weighted_points().zip(n.weights()) {
            None => Some(Expansion::of(*n.points().get(i)?.get(k)?).sub(line)),
            Some((q, w)) => {
                let (q, w) = (*q.get(i)?.get(k)?, *w.get(i)?);
                (w > 0.0).then(|| Expansion::of(q).sub(&line.mul(&Expansion::of(w))))
            }
        }
    };
    let knots = vector.knots();
    let first = vector.span(a, Approach::Above).ok()?;
    let last = vector.span(b, Approach::Below).ok()?;
    // the coefficients before this one are read
    let mut read = 0;
    for s in first..=last {
        let (lo, hi) = (*knots.get(s)?, *knots.get(s + 1)?);
        if lo >= hi {
            continue;
        }
        let from = s.checked_sub(p)?;
        if a <= lo && hi <= b {
            for i in from.max(read)..=s {
                seen.take(coefficient(i)?.sign())?;
            }
            read = s + 1;
            continue;
        }
        let row: Vec<Ivl> = (from..=s)
            .map(|i| Some(coefficient(i)?.enclosure()))
            .collect::<Option<_>>()?;
        let (x, y) = (a.max(lo), b.min(hi));
        // the Bezier coefficient j of the part `[x, y]` is the blossom of p - j times x and j times y
        for j in 0..=p {
            let mut d = row.clone();
            for r in 1..=p {
                let u = if r <= p - j { x } else { y };
                for i in (r..=p).rev() {
                    let (l, h) = (*knots.get(from + i)?, *knots.get(s + 1 + i - r)?);
                    let (below, above) = (*d.get(i - 1)?, *d.get(i)?);
                    // at a knot one of the two alone counts, exactly
                    *d.get_mut(i)? = if u == l {
                        below
                    } else if u == h {
                        above
                    } else {
                        let of = |x: f64, y: f64| Ivl::from(x) - Ivl::from(y);
                        (below * of(h, u) + above * of(u, l)) / of(h, l)
                    };
                }
            }
            seen.take_ivl(*d.get(p)?)?;
        }
    }
    Some(())
}
