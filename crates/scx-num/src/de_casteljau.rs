// Written for solidcorex. Apache-2.0.
//! In-place de Casteljau subdivision of Bézier control polygons and Bernstein
//! coefficient lists.
//!
//! Lives in `scx-num`, below every crate that cuts a span, so that they can share one
//! implementation of two allocations while each keeps its own blending formula and
//! rounding order. [`split_by`] gives both pieces of one cut, [`part_by`] the piece
//! between two parameters, and [`point_by`] the one point of a cut, without allocating.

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
    // perf: each entry is copied before the blend; swapping the blend in with `mem::replace`
    // costs intervals about 5% more instructions than the loop this replaced.
    let mut lower = control.to_vec();
    let mut upper = Vec::with_capacity(control.len());
    let mut row = lower.as_mut_slice();
    while let Some((first, rest)) = row.split_first_mut() {
        let mut prev = first.clone();
        for cell in rest.iter_mut() {
            let next = cell.clone();
            *cell = blend(&prev, &next);
            prev = next;
        }
        upper.push(prev);
        row = rest;
    }
    upper.reverse();
    [lower, upper]
}

/// The part of a Bézier control polygon (or Bernstein coefficient list) over `[from, to]` of its
/// `[0, 1]`, on a `[0, 1]` of its own: as many entries as `control`.
///
/// Two cuts by [`split_by`], the near end first: at `from`, whose upper piece is kept, and of that
/// at the share `(to - from) / (1 - from)`, whose lower piece is kept. `blend(left, right, t)` is
/// the caller's step from one entry to the next at `t`, as `|a, b, t| *a * (1.0 - t) + *b * t`, so
/// each keeps its own rounding. Cutting at the far end first gives the same part, rounded otherwise.
///
/// - **An end of the curve is not cut:** a `from` of 0 and a `to` of 1 leave that end's entries as
///   they are, and `[0, 1]` gives `control` back.
/// - **An empty range** (`from` equal to `to`) is the curve's point there, once for each entry, as
///   the cut at `from` gives it.
/// - **Nothing is clipped.** Past 0 and 1 the curve runs on, as [`split_by`] has it, and a `to`
///   below `from` gives the part the other way round. A caller that wants the range held to the
///   curve clamps it.
/// - **From the curve's end,** a `from` of 1, there is no share left to cut at: the last entry, once
///   for each, whatever `to` is, also for `[1, 0]`. Reverse `control` for the whole curve backwards.
/// - **A NaN** is no end: it goes to `blend` as any other parameter.
///
/// Empty when `control` is empty.
#[inline]
#[must_use]
pub fn part_by<T: Clone>(
    control: &[T],
    [from, to]: [f64; 2],
    mut blend: impl FnMut(&T, &T, f64) -> T,
) -> Vec<T> {
    // The one point `entry` is, for a part without a length. A blend at 0 or 1 need not give its
    // entry back: `a + t * (b - a)` loses it where the two are far apart.
    let point = |entry: Option<&T>| entry.map_or_else(Vec::new, |p| vec![p.clone(); control.len()]);
    if from == 1.0 {
        return point(control.last());
    }
    let past = if from == 0.0 {
        control.to_vec()
    } else {
        let [_, past] = split_by(control, |a, b| blend(a, b, from));
        past
    };
    if to == 1.0 {
        return past;
    }
    if from == to {
        return point(past.first());
    }
    let share = (to - from) / (1.0 - from);
    let [part, _] = split_by(&past, |a, b| blend(a, b, share));
    part
}

/// The point where [`split_by`] cuts the control polygon (or coefficient list) `row` with the same
/// `blend`, with the same bits: the last entry of its lower piece. `row` is worked in and holds no
/// polygon afterwards, so a caller copies its entries to a place of its own, on the stack where
/// their number has a bound. `None` when `row` is empty.
///
/// An end of the curve is not told apart: a blend at 0 or 1 need not give its entry back, as
/// [`part_by`] says, so a caller that wants the end itself takes it from the polygon.
#[inline]
#[must_use]
pub fn point_by<T>(row: &mut [T], mut blend: impl FnMut(&T, &T) -> T) -> Option<&T> {
    for left in (2..=row.len()).rev() {
        let mut cells = row.iter_mut().take(left);
        let mut a = cells.next()?;
        for b in cells {
            *a = blend(a, b);
            a = b;
        }
    }
    row.first()
}

#[cfg(test)]
mod tests {
    use super::{part_by, point_by, split_by};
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

    /// The point alone is the cut's, to the bit, for any count of entries and past the ends too.
    #[test]
    fn a_point_has_the_bits_of_the_cut() {
        let control = [1.2, -2.1, 3.8e3, -0.3, 7.1e-5, 1e16, -1.0, 0.1, 0.7, -5.5];
        for count in 1..=control.len() {
            for t in [0.0, 1e-9, 0.1, 1.0 / 3.0, 0.5, 0.9, 1.0, -0.7, 1.3] {
                let blend = |a: &f64, b: &f64| a + t * (b - a);
                let [lower, _] = split_by(&control[..count], blend);
                let mut row = control;
                let point = point_by(&mut row[..count], blend).copied();
                let bits = |x: Option<f64>| x.map(f64::to_bits);
                assert_eq!(bits(point), bits(lower.last().copied()), "{count} at {t}");
            }
        }
        assert_eq!(point_by(&mut [], |a: &f64, _| *a), None);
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

    /// The step most callers take.
    const MIX: fn(&f64, &f64, f64) -> f64 = |a, b, t| *a * (1.0 - t) + *b * t;

    /// The bits, so that `-0` is not `0`.
    fn bits(c: &[f64]) -> Vec<u64> {
        c.iter().map(|x| x.to_bits()).collect()
    }

    #[test]
    fn a_part_is_the_curve_between_its_parameters() {
        // `t^2` over [1/4, 1/2], and `t` itself: every number here is exact.
        assert_eq!(
            part_by(&[0.0, 0.0, 1.0], [0.25, 0.5], MIX),
            [0.0625, 0.125, 0.25]
        );
        // Past the ends the curve runs on, and a range that falls is the part turned round.
        assert_eq!(
            part_by(&[0.0, 0.0, 1.0], [-1.0, 3.0], MIX),
            [1.0, -3.0, 9.0]
        );
        assert_eq!(part_by(&[0.0, 0.0, 1.0], [2.0, 3.0], MIX), [4.0, 6.0, 9.0]);
        assert_eq!(
            part_by(&[0.0, 0.0, 1.0], [0.5, 0.25], MIX),
            [0.25, 0.125, 0.0625]
        );
    }

    #[test]
    fn a_part_is_cut_at_its_near_end_first() {
        let ctrl = [0.1, -2.5, 4.3, 0.7, 3.1];
        let at = |t: f64| move |a: &f64, b: &f64| MIX(a, b, t);
        let (from, to) = (0.3, 0.7);
        let [_, past] = split_by(&ctrl, at(from));
        let [near_first, _] = split_by(&past, at((to - from) / (1.0 - from)));
        let [before, _] = split_by(&ctrl, at(to));
        let [_, far_first] = split_by(&before, at(from / to));
        let part = part_by(&ctrl, [from, to], MIX);
        assert_eq!(bits(&part), bits(&near_first));
        assert_ne!(bits(&part), bits(&far_first));
    }

    #[test]
    fn a_part_from_an_end_of_the_curve_keeps_that_end() {
        // By this step the point at 1 is not the last entry to the bit, so a cut there would show.
        let step = |a: &f64, b: &f64, t: f64| a + t * (b - a);
        let ctrl = [-0.0, 0.7, 0.1, -3.3, 0.3];
        let [_, cut_at_1] = split_by(&ctrl, |a, b| step(a, b, 1.0));
        assert_ne!(bits(&cut_at_1), bits(&[0.3; 5]));
        for from in [0.0, -0.0] {
            assert_eq!(bits(&part_by(&ctrl, [from, 1.0], step)), bits(&ctrl));
        }
        for t in [1e-300, 0.3, 0.5, 1.0 - f64::EPSILON] {
            let [before, after] = split_by(&ctrl, |a, b| step(a, b, t));
            assert_eq!(bits(&part_by(&ctrl, [0.0, t], step)), bits(&before), "{t}");
            assert_eq!(bits(&part_by(&ctrl, [t, 1.0], step)), bits(&after), "{t}");
        }
    }

    #[test]
    fn a_part_of_no_length_is_a_point() {
        let ctrl = [1.0, 2.0, -3.0, 5.0];
        for t in [0.0, 0.3, 0.5, 1.0] {
            let [before, _] = split_by(&ctrl, |a, b| MIX(a, b, t));
            assert_eq!(part_by(&ctrl, [t, t], MIX), [before[3]; 4], "{t}");
        }
        // At the curve's end there is no share left to cut at.
        for to in [0.5, 2.0, f64::NAN] {
            assert_eq!(part_by(&ctrl, [1.0, to], MIX), [5.0; 4], "{to}");
        }
    }

    /// By this step a blend at 1 loses the second entry of two far apart, and one at 0 is no number
    /// where their difference is past the largest double. A part without a length takes neither.
    #[test]
    fn a_part_of_no_length_is_not_blended_at_an_end() {
        let step = |a: &f64, b: &f64, t: f64| a + t * (b - a);
        assert_eq!(step(&1e16, &1.0, 1.0), 0.0);
        for to in [0.5, 1.0, 2.0] {
            assert_eq!(part_by(&[1e16, 1.0], [1.0, to], step), [1.0; 2], "{to}");
        }
        assert!(step(&-1e308, &1e308, 0.0).is_nan());
        assert_eq!(part_by(&[-1e308, 1e308], [0.0; 2], step), [-1e308; 2]);
    }

    #[test]
    fn a_part_by_a_nan_says_so_and_of_nothing_is_nothing() {
        for range in [[f64::NAN, 1.0], [f64::NAN, 0.5], [0.0, f64::NAN]] {
            let part = part_by(&[1.0, 2.0, 4.0], range, MIX);
            assert!(part.iter().any(|x| x.is_nan()), "{range:?}: {part:?}");
        }
        for range in [[0.0, 1.0], [0.2, 0.6], [1.0, 1.0]] {
            assert!(part_by(&[], range, MIX).is_empty());
            assert_eq!(part_by(&[2.5], range, MIX), [2.5]);
        }
    }

    #[test]
    fn a_part_takes_any_control_point() {
        let ctrl = ["a", "b"].map(str::to_owned);
        let part = part_by(&ctrl, [0.5, 0.75], |a, b, t| format!("({a}{t}{b})"));
        assert_eq!(part, ["(a0.5b)", "((a0.5b)0.5b)"]);
    }
}
