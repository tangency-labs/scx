// Written for solidcorex. Apache-2.0.
//! The size homogeneous control points are given in, and how far they stand off the points they
//! stand for.

use scx_num::eft::exact_product;
use scx_num::interval::Ivl;
use scx_num::rational::scale_by_pow2;

/// The homogeneous points `(points[i], weights[i])` of a curve or a net, all multiplied by the one
/// power of two that takes the largest magnitude among coordinates and weights into `[1, 2)`: the
/// same shape, every quotient the same to the bit, and products of a few of them kept in range.
///
/// `None` where there are not as many weights as points, a weight is not positive and finite, a
/// coordinate is not finite, or a number does not scale exactly, there and back. A number tiny
/// beside the largest is no reason: what its products lose is the caller's to charge.
#[must_use]
pub fn homogeneous_near_one<const D: usize>(
    points: &[[f64; D]],
    weights: &[f64],
) -> Option<(Vec<[f64; D]>, Vec<f64>)> {
    let sound = points.len() == weights.len()
        && weights.iter().all(|&w| w > 0.0 && w.is_finite())
        && points.iter().flatten().all(|x| x.is_finite());
    let largest = points
        .iter()
        .flatten()
        .chain(weights)
        .fold(0.0_f64, |m, x| m.max(x.abs()));
    if !sound || largest == 0.0 {
        return None;
    }
    let shift = shift_near_one(largest);
    let scaled = |x: f64| {
        let y = scale_by_pow2(x, shift);
        (scale_by_pow2(y, -shift) == x).then_some(y)
    };
    let mut near = Vec::with_capacity(points.len());
    for p in points {
        let mut q = *p;
        for x in &mut q {
            *x = scaled(*x)?;
        }
        near.push(q);
    }
    Some((
        near,
        weights.iter().map(|&w| scaled(w)).collect::<Option<_>>()?,
    ))
}

/// The power of two that takes `x`, positive and finite, into `[1, 2)`.
fn shift_near_one(x: f64) -> i64 {
    // a subnormal number has no exponent of its own: read it lifted
    let lift = if x < f64::MIN_POSITIVE { 600 } else { 0 };
    let biased = (scale_by_pow2(x, lift).to_bits() >> 52) & 0x7ff;
    lift + 1023 - i64::try_from(biased).unwrap_or(0)
}

/// How far a curve or a surface made of the stored products `weighted[i]` of `points[i]` and its
/// weight lies at most, over its domain, from the polynomial one with the control points `points`
/// at the same parameters, where every weight is one number. `None` where the weights differ or
/// there are none, where the one is not above 0 and finite, which no curve has, and where there are
/// not as many products as points: what has no partner would be left out of the distance.
/// The count of the weights is not compared: one weight alone stands for every point.
///
/// The common weight `w` cancels algebraically, but the products are rounded: a point is the
/// average, by the basis, of `weighted[i] / w`, so it lies within the largest distance of one of
/// those from its `points[i]`. Exactly 0 where each product is seen to be exact (a weight of 1, or
/// a power of two that leaves every coordinate all its bits); infinite where the distance has no
/// bound: a product that is not finite, or coordinates from about 1e170 on, whose rounding has no
/// finite square.
///
/// Every step is rounded outward, at the least and the greatest weights too.
#[must_use]
pub fn one_weight_gap<const D: usize>(
    points: &[[f64; D]],
    weighted: &[[f64; D]],
    weights: &[f64],
) -> Option<f64> {
    let &first = weights.first()?;
    let sound = first > 0.0 && first.is_finite() && weighted.len() == points.len();
    if !sound || weights.iter().any(|&w| w != first) {
        return None;
    }
    // Near the ends of a double's range a reciprocal underflows or overflows: products and weight
    // are read there by the power of two that takes the weight near one.
    let shift = if (1e-100..=1e100).contains(&first) {
        0
    } else {
        shift_near_one(first)
    };
    let first = scale_by_pow2(first, shift);
    let near = |q: f64| {
        let near = scale_by_pow2(q, shift);
        if scale_by_pow2(near, -shift) == q {
            Ivl::from(near)
        } else {
            // it fell under the normal range, by less than a step there, or is not finite
            Ivl::new(near.next_down(), near.next_up())
        }
    };
    let by = Ivl::from(first);
    let apart = |q: &[f64; D], p: &[f64; D]| {
        let sum = (q.iter().zip(p)).fold(Ivl::from(0.0), |s, (&q, &p)| {
            s + (near(q) / by - Ivl::from(p)).square()
        });
        let d = sum.sqrt().hi;
        if d.is_nan() { f64::INFINITY } else { d }
    };
    let exact = |q: &[f64; D], p: &[f64; D]| {
        q.iter().zip(p).all(|(&q, &p)| {
            let q = near(q);
            q.lo == q.hi && exact_product(first, p, q.lo)
        })
    };
    let gaps = (weighted.iter().zip(points))
        .filter(|(q, p)| !exact(q, p))
        .map(|(q, p)| apart(q, p));
    Some(gaps.fold(0.0, f64::max))
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_num::expansion::Expansion;

    /// The gap of points under one weight: 0 where every product is exact, at a tiny power of two
    /// too where the coordinates have few bits; else no less than what the products lost, and
    /// hardly more.
    #[test]
    fn the_gap_of_one_weight_is_what_its_products_lost() {
        let gap = |points: &[[f64; 2]], w: f64| {
            let weighted: Vec<_> = points.iter().map(|p| p.map(|x| x * w)).collect();
            one_weight_gap(points, &weighted, &vec![w; points.len()]).unwrap()
        };
        let tiny = |k: i64| scale_by_pow2(1.0, -k);
        let few_bits = [[1.5, -6.0], [0.0, 2.0]];
        for w in [1.0, 2.0, 3.0, 0.1, tiny(1000), tiny(1060)] {
            let exact = w != 0.1;
            assert_eq!(gap(&few_bits, w) == 0.0, exact, "{w:e}");
        }
        let many_bits = [[0.1, 0.0], [0.7, -3.3]];
        for w in [1.0, 2.0, 0.5, tiny(700)] {
            assert_eq!(gap(&many_bits, w), 0.0, "{w:e}");
        }
        for w in [0.1, 0.7, 3.0, 1e300, 1e-300] {
            let g = gap(&many_bits, w);
            assert!(0.0 < g && g < 1e-14, "{w:e}: {g:e}");
        }
        // at 2^-1060 a product is a whole number of 2^-1074, 2^-14 of the weight
        let lost = |x: f64| {
            let y = scale_by_pow2(x, 14);
            scale_by_pow2(y.round_ties_even() - y, -14).abs()
        };
        let most = lost(0.1).max(scx_num::fmath::hypot(lost(0.7), lost(3.3)));
        let g = gap(&many_bits, tiny(1060));
        assert!(
            most > 1e-5 && g >= most && g < most * 1.001,
            "{g:e} {most:e}"
        );
        assert_eq!(one_weight_gap(&many_bits, &many_bits, &[1.0, 2.0]), None);
        assert_eq!(one_weight_gap(&many_bits, &many_bits, &[]), None);
        // a product or a point too few, where those that have a partner are exact
        let [one, two] = [&few_bits[..1], &few_bits[..]];
        for (points, weighted) in [(two, one), (one, two), (two, &[]), (&[], two)] {
            assert_eq!(one_weight_gap(points, weighted, &[1.0, 1.0]), None);
        }
        // a weight no curve has, at the point 0 too, where every product is 0 as well
        for w in [0.0, -0.0, -1.0, f64::INFINITY, f64::NAN] {
            for p in [[0.0, 0.0], [0.1, 5.0]] {
                let q = p.map(|x| x * w);
                assert_eq!(one_weight_gap(&[p], &[q], &[w]), None, "{w} {p:?}");
            }
        }
    }

    /// One shape at sizes from the least double to near the greatest comes out as one set of
    /// numbers, its largest, a coordinate or a weight, in `[1, 2)`.
    #[test]
    fn one_shape_of_any_size_is_one_set_of_numbers() {
        for (points, weights) in [
            (vec![[1.5, -6.0], [0.0, 2.0]], vec![1.0, 0.5]),
            (vec![[0.25, -0.5], [0.0, 1.0]], vec![3.0, 0.5]),
        ] {
            let want = homogeneous_near_one(&points, &weights).unwrap();
            let all = want.0.iter().flatten().chain(&want.1);
            let largest = all.fold(0.0_f64, |m, x| m.max(x.abs()));
            assert!((1.0..2.0).contains(&largest), "{want:?}");
            for power in [-1070, -1023, -600, 0, 52, 1020] {
                let at = |x: f64| scale_by_pow2(x, power);
                let sized: Vec<_> = points.iter().map(|p| p.map(at)).collect();
                let heavy: Vec<_> = weights.iter().map(|&w| at(w)).collect();
                let got = homogeneous_near_one(&sized, &heavy);
                assert_eq!(got.as_ref(), Some(&want), "{power}");
            }
        }
    }

    /// The gap against the exact distance, at weights from the least to the greatest a product leaves
    /// finite. `w` times the distance is the length of `q - w p`, which sums of doubles hold exactly:
    /// the gap is no less than it, and past it by no more than a few roundings of the coordinates.
    #[test]
    fn the_gap_holds_the_exact_distance_at_every_weight() {
        let exact = |x: f64| Expansion::of(x);
        let tiny = |k: i64| scale_by_pow2(1.0, -k);
        let points = [[0.1, 0.7, -3.3], [1.3, 1e-5, 0.4], [-2.9, 9.9, 1e-300]];
        for w in [
            0.7 * tiny(1040),
            tiny(1040),
            tiny(1060),
            tiny(1070),
            f64::from_bits(1),
            f64::MIN_POSITIVE,
            1e-200,
            0.9e-100,
            1.1e-100,
            0.7,
            3.0,
            0.9e100,
            1.1e100,
            1e200,
            0.7 * tiny(-1020),
            tiny(-1020),
            1.1 * tiny(-1020),
        ] {
            for p in points {
                let q = p.map(|x| x * w);
                assert!(q.iter().all(|x| x.is_finite()), "{w:e}");
                let gap = one_weight_gap(&[p], &[q], &[w]).unwrap();
                // (w distance)^2, and (w g)^2 for a g
                let square = (q.iter().zip(&p)).fold(Expansion::default(), |s, (&q, &p)| {
                    let d = exact(q).sub(&exact(w).mul(&exact(p)));
                    s.add(&d.mul(&d))
                });
                let of = |g: f64| {
                    let g = exact(g).mul(&exact(w));
                    g.mul(&g)
                };
                assert!(of(gap).sub(&square).sign() >= 0, "{w:e} {p:?}: {gap:e}");
                let less = gap * (1.0 - 1e-12) - 1e-14;
                assert!(
                    less <= 0.0 || of(less).sub(&square).sign() <= 0,
                    "{w:e} {p:?}: {gap:e}"
                );
            }
        }
        // coordinates far past any part: bounded as long as the square of a rounding is finite
        let far = |x: f64| one_weight_gap(&[[x]], &[[x * 0.7]], &[0.7]).unwrap();
        assert!(far(1e160) < 1e146, "{:e}", far(1e160));
        assert_eq!(far(1e175), f64::INFINITY);
        // a product past the largest double has no distance
        let p = [0.1, 20.0];
        let q = p.map(|x| x * tiny(-1020));
        assert_eq!(q[1], f64::INFINITY);
        assert_eq!(
            one_weight_gap(&[p], &[q], &[tiny(-1020)]),
            Some(f64::INFINITY)
        );
    }

    /// A tiny coordinate beside large ones is kept; one that would lose bits is not scaled.
    #[test]
    fn what_does_not_scale_exactly_is_refused() {
        let (points, weights) = homogeneous_near_one(&[[1e-200, 100.0]], &[1.0]).unwrap();
        assert_eq!(points[0][0] / weights[0], 1e-200);
        assert_eq!(homogeneous_near_one(&[[5e-324, 100.0]], &[1.0]), None);
        for weight in [0.0, -1.0, f64::INFINITY, f64::NAN] {
            assert_eq!(homogeneous_near_one(&[[1.0]], &[weight]), None);
        }
        assert_eq!(homogeneous_near_one(&[[f64::NAN]], &[1.0]), None);
        assert_eq!(homogeneous_near_one(&[[1.0]], &[]), None);
        assert_eq!(homogeneous_near_one::<3>(&[], &[]), None);
    }
}
