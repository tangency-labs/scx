// Written for solidcorex. Apache-2.0.
//! The size homogeneous control points are given in.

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
    // a subnormal number has no exponent of its own: read it lifted
    let lift = if largest < f64::MIN_POSITIVE { 600 } else { 0 };
    let biased = i64::try_from(scale_by_pow2(largest, lift).to_bits() >> 52).ok()?;
    let shift = lift + 1023 - biased;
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

#[cfg(test)]
mod tests {
    use super::*;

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
