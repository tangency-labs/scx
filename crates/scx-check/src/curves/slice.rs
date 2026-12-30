// Written for solidcorex. Apache-2.0.
//! Restrict a long spline using only the support of the cuts.
//! The complete span immediately before the low cut and after the
//! high cut supplies all p+1 knots and poles read by knot insertion.
//! The original end is retained when the cut is at the domain end.
//! Both splits still run in order, even on adjacent spans.
use super::{Extent1d, NurbsCurve};
use scx_nurbs::KnotVector;

pub(super) fn restrict<const D: usize>(c: &NurbsCurve<D>, over: Extent1d) -> Option<NurbsCurve<D>> {
    let (a, b) = (over.min(), over.max());
    let domain = c.domain();
    let (lo, hi) = (domain.min(), domain.max());
    let order = c.degree() + 1;
    let knots = c.knots();
    if !(a >= lo && b <= hi && a < b) || knots.len() <= 4 * order {
        return None;
    }
    let from = if a == lo {
        0
    } else {
        knots.partition_point(|&k| k < a).checked_sub(order)?
    };
    let to = if b == hi {
        knots.len()
    } else {
        knots.partition_point(|&k| k <= b).checked_add(order)?
    };
    if to - from > knots.len() / 2 {
        return None;
    }
    let range = from..to - order;
    let k = KnotVector::new(c.degree(), knots.get(from..to)?.to_vec()).ok()?;
    let local = match c.weights() {
        Some(w) => NurbsCurve::from_homogeneous(
            k,
            c.weighted_points()?.get(range.clone())?.to_vec(),
            w.get(range)?.to_vec(),
        )
        .ok()?,
        None => NurbsCurve::new(k, c.points().get(range)?.to_vec(), None).ok()?,
    };
    local.trimmed(over).ok()
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn short_windows_equal_the_two_original_splits() {
        for p in [1, 2, 3, 5, 8] {
            for repeats in [1, p] {
                for clamped in [false, true] {
                    let mut knots = Vec::new();
                    if clamped {
                        knots.extend(vec![0.; p]);
                    }
                    for j in 0..=96 {
                        let t = f64::from(j);
                        knots.extend(core::iter::repeat_n(
                            t,
                            if j == 0 || j == 96 { 1 } else { repeats },
                        ));
                    }
                    if clamped {
                        knots.extend(vec![96.; p]);
                    }
                    let k = KnotVector::new(p, knots).unwrap();
                    let n = k.point_count();
                    let points: Vec<_> = (0..n)
                        .map(|j| [j as f64 * 0.125, (j % 7) as f64 * 0.7 - 1.25, 0.125])
                        .collect();
                    let weights: Vec<_> = (0..n).map(|j| 0.3 + (j % 5) as f64).collect();
                    for c in [
                        NurbsCurve::new(k.clone(), points.clone(), None).unwrap(),
                        NurbsCurve::new(k.clone(), points.clone(), Some(weights.clone())).unwrap(),
                        NurbsCurve::from_homogeneous(k.clone(), points.clone(), weights.clone())
                            .unwrap(),
                    ] {
                        for (a, b) in [
                            (c.domain().min(), 16.),
                            (31., 32.),
                            (31.5, 32.125),
                            (80., c.domain().max()),
                        ] {
                            let span = Extent1d::new(a, b).unwrap();
                            let original = c.trimmed(span).unwrap();
                            let local = restrict(&c, span).unwrap();
                            assert_eq!(local, original);
                            assert_eq!(local.weighted_points(), original.weighted_points());
                        }
                        assert!(restrict(&c, c.domain()).is_none());
                    }
                }
            }
        }
    }
}
