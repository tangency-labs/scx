// Written for solidcorex. Apache-2.0.
//! In-place de Casteljau subdivision of Bézier control polygons and Bernstein
//! coefficient lists.
//!
//! Lives in `scx-num` (layer 0) so `scx-profile`, `scx-nurbs`, `scx-curve`,
//! `scx-nurbs-surface`, `scx-paths`, `scx-offset`, `scx-sheetmetal`, and other
//! crates share one two-allocation implementation while keeping each caller's
//! exact blending formula and rounding order.

/// Splits a Bézier control polygon (or Bernstein coefficient list) into its
/// lower and upper pieces by de Casteljau's algorithm, combining adjacent
/// entries with `blend(left, right)`.
///
/// Passing a midpoint closure (such as `|a, b| (*a + *b) * 0.5`) halves the
/// span; passing `|a, b| *a * (1.0 - t) + *b * t` splits at parameter `t`.
/// Each caller supplies its own `blend` so rounding order and interval
/// arithmetic are preserved bit for bit.
///
/// Allocates only the two returned vectors (`[lower, upper]`). Returns two
/// empty vectors when `control` is empty.
#[inline]
#[must_use]
pub fn split_by<T: Clone>(control: &[T], mut blend: impl FnMut(&T, &T) -> T) -> [Vec<T>; 2] {
    // Each pass leaves its first entry in place for `lower`; the remaining
    // slice holds the next de Casteljau row, updated in place by carrying the
    // previous un-overwritten entry into the next blend.
    let mut lower = control.to_vec();
    let mut upper = Vec::with_capacity(control.len());
    let mut row = lower.as_mut_slice();
    while let Some((first, rest)) = row.split_first_mut() {
        let mut prev = first.clone();
        for cell in rest.iter_mut() {
            let blended = blend(&prev, cell);
            prev = core::mem::replace(cell, blended);
        }
        upper.push(prev);
        row = rest;
    }
    upper.reverse();
    [lower, upper]
}

#[cfg(test)]
mod tests {
    use super::split_by;
    use crate::interval::Ivl;

    /// Naive reference implementation allocating a fresh vector per level.
    fn naive_split_by<T: Copy>(points: &[T], blend: impl Fn(T, T) -> T) -> [Vec<T>; 2] {
        let mut row = points.to_vec();
        let (mut left, mut right) = (Vec::new(), Vec::new());
        while let (Some(&a), Some(&b)) = (row.first(), row.last()) {
            left.push(a);
            right.push(b);
            row = row
                .iter()
                .zip(row.iter().skip(1))
                .map(|(&a, &b)| blend(a, b))
                .collect();
        }
        right.reverse();
        [left, right]
    }

    #[test]
    fn empty_returns_two_empty_halves() {
        let [lo, hi]: [Vec<f64>; 2] = split_by(&[], |&a, &b| (a + b) * 0.5);
        assert!(lo.is_empty());
        assert!(hi.is_empty());
    }

    #[test]
    fn degree_zero_duplicates_single_control() {
        let [lo, hi] = split_by(&[42.5_f64], |&a, &b| (a + b) * 0.5);
        assert_eq!(lo, vec![42.5]);
        assert_eq!(hi, vec![42.5]);
    }

    #[test]
    fn degree_one_to_three_exact_midpoint() {
        // Degree 1: [0, 4] -> [0, 2] and [2, 4]
        let [lo, hi] = split_by(&[0.0_f64, 4.0], |&a, &b| (a + b) * 0.5);
        assert_eq!(lo, vec![0.0, 2.0]);
        assert_eq!(hi, vec![2.0, 4.0]);

        // Degree 2: [0, 2, 0] -> [0, 1, 1] and [1, 1, 0]
        let [lo, hi] = split_by(&[0.0_f64, 2.0, 0.0], |&a, &b| (a + b) * 0.5);
        assert_eq!(lo, vec![0.0, 1.0, 1.0]);
        assert_eq!(hi, vec![1.0, 1.0, 0.0]);

        // Degree 3: [0, 0, 0, 8] (t^3 * 8) -> [0, 0, 0, 1] and [1, 2, 4, 8]
        let [lo, hi] = split_by(&[0.0_f64, 0.0, 0.0, 8.0], |&a, &b| (a + b) * 0.5);
        assert_eq!(lo, vec![0.0, 0.0, 0.0, 1.0]);
        assert_eq!(hi, vec![1.0, 2.0, 4.0, 8.0]);
    }

    #[test]
    fn arbitrary_parameter_split_shares_evaluation_point() {
        let ctrl = [1.0_f64, -2.5, 4.25, 0.75, 3.0];
        let t = 0.3_f64;
        let [lo, hi] = split_by(&ctrl, |&a, &b| (1.0 - t) * a + t * b);
        assert_eq!(lo.len(), ctrl.len());
        assert_eq!(hi.len(), ctrl.len());
        assert_eq!(lo.first(), ctrl.first());
        assert_eq!(hi.last(), ctrl.last());
        assert_eq!(
            lo.last().map(|x| x.to_bits()),
            hi.first().map(|x| x.to_bits())
        );

        let [ref_lo, ref_hi] = naive_split_by(&ctrl, |a, b| (1.0 - t) * a + t * b);
        assert_eq!(
            lo.iter().map(|x| x.to_bits()).collect::<Vec<_>>(),
            ref_lo.iter().map(|x| x.to_bits()).collect::<Vec<_>>()
        );
        assert_eq!(
            hi.iter().map(|x| x.to_bits()).collect::<Vec<_>>(),
            ref_hi.iter().map(|x| x.to_bits()).collect::<Vec<_>>()
        );
    }

    #[test]
    fn bit_identical_to_naive_on_intervals() {
        let ctrl = [
            Ivl::new(-1.3, -1.1),
            Ivl::new(0.2, 0.7),
            Ivl::new(2.1, 2.9),
            Ivl::new(-0.4, 0.8),
        ];
        let [lo, hi] = split_by(&ctrl, |&a, &b| a.add_ulp(b).mul_ulp(Ivl::from(0.5)));
        let [ref_lo, ref_hi] = naive_split_by(&ctrl, |a, b| a.add_ulp(b).mul_ulp(Ivl::from(0.5)));
        for (a, b) in lo.iter().zip(&ref_lo).chain(hi.iter().zip(&ref_hi)) {
            assert_eq!(a.lo.to_bits(), b.lo.to_bits());
            assert_eq!(a.hi.to_bits(), b.hi.to_bits());
        }
    }

    #[test]
    fn works_with_non_copy_clone_type() {
        let ctrl = vec!["a".to_owned(), "b".to_owned(), "c".to_owned()];
        let [lo, hi] = split_by(&ctrl, |a, b| format!("({a}+{b})"));
        assert_eq!(lo, vec!["a", "(a+b)", "((a+b)+(b+c))"]);
        assert_eq!(hi, vec!["((a+b)+(b+c))", "(b+c)", "c"]);
    }
}
