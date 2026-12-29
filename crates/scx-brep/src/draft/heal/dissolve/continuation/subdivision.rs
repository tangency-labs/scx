// Written for solidcorex. Apache-2.0.
//! Prove a divider by forward subdivision, without extrapolating a polynomial.
use scx_num::interval::Ivl;

type Point = [f64; 4];
type Enclosure = [Ivl; 4];

// Recover a suggestion for part of a parent Bernstein polygon. For a
// prefix split at t, L[i] = (1-t) L[i-1] + t L'[i-1], where L' starts
// at the next parent control. No error estimate from this inversion is
// used for acceptance. The suggested polygon never goes on the surface.
fn recover(points: &mut [Point], t: f64) -> Option<()> {
    for k in 1..points.len() {
        for i in (k..points.len()).rev() {
            let prev = *points.get(i - 1)?;
            for (p, q) in points.get_mut(i)?.iter_mut().zip(prev) {
                *p = (*p - (1. - t) * q) / t;
            }
        }
    }
    Some(())
}

// A single split fraction must reproduce *every* original homogeneous
// coefficient, on both sides and on every row. Positive weights bound
// both denominators. Compare the entire pieces to the same parent with
// half the error budget each so their errors cannot add past the limit.
pub(in super::super) fn proves(
    rows: &[Vec<Enclosure>],
    d: usize,
    t: f64,
    weight: f64,
    span: f64,
    zone: f64,
) -> Option<()> {
    if !(0. < t && t < 1.) || rows.is_empty() {
        return None;
    }
    let mut dp = 0_f64;
    let mut dw = 0_f64;
    let mut compare = |pred: &Enclosure, actual: &Enclosure| -> Option<()> {
        for (c, (&a, &b)) in pred.iter().zip(actual).enumerate() {
            let err = a.sub_ulp(b).mag();
            if !err.is_finite() {
                return None;
            }
            if c == 3 {
                dw = dw.max(err);
            } else {
                dp = dp.max(err);
            }
        }
        Some(())
    };
    let mut parent = Vec::with_capacity(d + 1);
    let mut net = Vec::with_capacity(d + 1);
    // Take controls from the closer end, where inversion is better conditioned.
    let cut = ((d as f64 * t).floor() as usize).min(d - 1) + 1;
    let right = d + 1 - cut;
    let f = Ivl::from(t);
    let g = Ivl::difference(1., t);
    for row in rows {
        parent.clear();
        parent.extend(row.get(..cut)?.iter().map(|p| p.map(Ivl::mid)));
        recover(&mut parent, t)?;
        parent.extend(row.iter().rev().take(right).map(|p| p.map(Ivl::mid)));
        let tail = parent.get_mut(cut..)?;
        recover(tail, 1. - t)?;
        tail.reverse();
        net.clear();
        for p in &parent {
            if !(p[3] > 0. && p.iter().all(|v| v.is_finite())) {
                return None;
            }
            net.push(p.map(Ivl::from));
        }
        for i in 0..=d {
            compare(net.first()?, row.get(i)?)?;
            compare(net.last()?, row.get(2 * d - i)?)?;
            for j in 0..net.len() - 1 {
                let b = *net.get(j + 1)?;
                for (x, y) in net.get_mut(j)?.iter_mut().zip(b) {
                    if *x != y {
                        *x = g.mul_ulp(*x).add_ulp(f.mul_ulp(y)).meet(x.hull(y))?;
                    }
                }
            }
            net.pop()?;
        }
    }
    let round = 64. * f64::EPSILON;
    let error = Ivl::from(dp) + Ivl::from(span) * Ivl::from(dw);
    (2. * dw <= round * weight
        && 2. * dp <= round * weight * span
        && (error * Ivl::from(4.)).hi
            < (Ivl::from(zone / 16.) * (Ivl::from(weight) - Ivl::from(dw))).lo)
        .then_some(())
}

// The divider itself has full multiplicity. For a neighbouring
// coupled span, read its Bernstein controls directly with the
// blossom, keeping the enclosure local to each convex combination.
fn span(t: &[f64], p: &[Enclosure]) -> Option<Vec<Enclosure>> {
    let d = p.len().checked_sub(1)?;
    let mut out = Vec::with_capacity(d + 1);
    let mut temp = Vec::with_capacity(d + 1);
    for k in 0..=d {
        temp.clear();
        temp.extend_from_slice(p);
        for j in 1..=d {
            let x = *t.get(d + usize::from(j > d - k))?;
            for i in (j..=d).rev() {
                let (a, b) = (*t.get(i)?, *t.get(i + d + 1 - j)?);
                if !(a < b && a <= x && x <= b) {
                    return None;
                }
                if x == b {
                    continue;
                }
                let prev = *temp.get(i - 1)?;
                let dest = temp.get_mut(i)?;
                if x == a {
                    *dest = prev;
                    continue;
                }
                let scale = Ivl::difference(b, a);
                let f = Ivl::difference(x, a).div_ulp(scale);
                let g = Ivl::difference(b, x).div_ulp(scale);
                for (y, z) in dest.iter_mut().zip(prev) {
                    *y = y.mul_ulp(f).add_ulp(z.mul_ulp(g)).meet(y.hull(z))?;
                }
            }
        }
        out.push(*temp.last()?);
    }
    Some(out)
}

pub(super) fn adjacent(t: &[f64], d: usize, p: &[Enclosure]) -> Option<Vec<Enclosure>> {
    let mut left = span(t, p.get(..=d)?)?;
    let right = span(t.get(d..)?, p.get(d..)?)?;
    left.extend_from_slice(right.get(1..)?);
    Some(left)
}
