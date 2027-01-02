// Written for solidcorex. Apache-2.0.
//! `NurbsCurve::embed` (the pin's `spline_space::embed`): a curve written in a space that
//! contains its own is the same curve, and a space that does not contain it is refused.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::unwrap_used,
    clippy::float_cmp
)]

use scx_nurbs::{Approach, KnotVector, NurbsCurve, NurbsError};

fn kv(degree: usize, knots: &[f64]) -> KnotVector {
    KnotVector::new(degree, knots.to_vec()).unwrap()
}

fn close(a: &NurbsCurve<4>, b: &NurbsCurve<4>, at: &[f64], tol: f64) {
    for &t in at {
        let (p, q) = (
            a.point(t, Approach::Above).unwrap(),
            b.point(t, Approach::Above).unwrap(),
        );
        for (x, y) in p.iter().zip(q) {
            assert!((x - y).abs() < tol, "{t}: {p:?} {q:?}");
        }
    }
}

/// Ported from the pin (`embedding_preserves_homogeneous_values_and_direct_difference_factors`):
/// a homogeneous line written as a cubic with breaks at 0.125 and 0.5 has the same values, and
/// cannot be written back. The pin's second half (a split near a line's end takes the factor
/// `(b - x) / (b - a)`, not `1 - alpha`) is not ported: `embed` inserts by
/// `NurbsCurve::insert_knot`, which follows the pin's own knot insertion (`1 - alpha`).
#[test]
fn embedding_preserves_homogeneous_values() {
    let line = NurbsCurve::<4>::new(
        kv(1, &[0., 0., 1., 1.]),
        vec![[2., 3., 4., 1.], [5., -2., 8., 2.]],
        None,
    )
    .unwrap();
    let to = kv(3, &[0., 0., 0., 0., 0.125, 0.5, 1., 1., 1., 1.]);
    let cubic = line.embed(&to).unwrap();
    assert_eq!(cubic.knots(), to.knots());
    close(&line, &cubic, &[0., 0.01, 0.125, 0.5, 0.99, 1.], 1e-12);
    assert_eq!(
        cubic.embed(line.knot_vector()),
        Err(NurbsError::NotContained)
    );
}

/// The pin's second half of `embedding_preserves_homogeneous_values_and_direct_difference_factors`
/// (a split a few ulps from a line's end takes the factor `(b - x) / (b - a)`, not
/// `1 - alpha`), as a test of the curve against its closed form. The line over `[-1, 2]` from
/// `(1, 0, 0)` to `(2, 0, 0)` with weights 1e12 and 1, split `k` ulps before its far end: at
/// `t = 2 - k eps` the line is at `s = 1 - beta`, `beta = k eps / 3`, so its point is
/// `(beta 1e12 + 2 (1 - beta)) / (beta 1e12 + 1 - beta)`, 1.999926 for one ulp: the weight of the
/// heavy end still holds `beta 1e12` of the point. With `1 - alpha` for the
/// second factor the insertion lost that small factor (the inserted weight was 1 where it is
/// 1.000074, and the point 2 where it is 1.999926), so the embedded curve was off the line by
/// 7.4e-5 at the split, 7 times the zone, though only on a stretch a few ulps wide (PF1828).
#[test]
fn a_split_a_few_ulps_from_a_heavy_line_s_end_stays_on_the_line() {
    let line = NurbsCurve::<3>::new(
        kv(1, &[-1., -1., 2., 2.]),
        vec![[1., 0., 0.], [2., 0., 0.]],
        Some(vec![1e12, 1.]),
    )
    .unwrap();
    for ulps in [1.0, 2.0, 100.0, 1e6] {
        let tiny = 2.0 - ulps * f64::EPSILON;
        let target = kv(1, &[-1., -1., tiny, 2., 2.]);
        let split = line.embed(&target).unwrap();
        assert_eq!(split.knots(), target.knots());
        let beta = ulps * f64::EPSILON / 3.0;
        let w = beta * 1e12 + (1.0 - beta);
        let want = (beta * 1e12 + 2.0 * (1.0 - beta)) / w;
        let got = split.point(tiny, Approach::Above).unwrap();
        assert!(
            (got[0] - want).abs() <= 1e-9 && got[1] == 0.0 && got[2] == 0.0,
            "{ulps} ulps: the embedded curve is at {got:?}, the line at {want}"
        );
    }
}

/// The same line through the public direct-factor entry points the guide-curve restriction
/// uses (`trimmed_direct`, `insert_knot_direct`, the pin's `insert_guide_knot`): a trim and an
/// insertion a few ulps from the light end keep the cut's point on the line at the closed form
/// above (PF1828).
#[test]
fn a_direct_trim_or_insertion_a_few_ulps_from_a_heavy_line_s_end_stays_on_the_line() {
    let line = NurbsCurve::<3>::new(
        kv(1, &[-1., -1., 2., 2.]),
        vec![[1., 0., 0.], [2., 0., 0.]],
        Some(vec![1e12, 1.]),
    )
    .unwrap();
    for ulps in [1.0, 2.0, 100.0, 1e6] {
        let tiny = 2.0 - ulps * f64::EPSILON;
        let beta = ulps * f64::EPSILON / 3.0;
        let want = (beta * 1e12 + 2.0 * (1.0 - beta)) / (beta * 1e12 + (1.0 - beta));
        let trimmed = line
            .trimmed_direct(scx_num::extent1d::Extent1d::new(-1.0, tiny).unwrap())
            .unwrap();
        let inserted = line.insert_knot_direct(tiny, 1).unwrap();
        for (what, got) in [
            ("trim", trimmed.point(tiny, Approach::Below).unwrap()),
            ("insertion", inserted.point(tiny, Approach::Above).unwrap()),
        ] {
            assert!(
                (got[0] - want).abs() <= 1e-9 && got[1] == 0.0 && got[2] == 0.0,
                "{ulps} ulps: the {what} is at {got:?}, the line at {want}"
            );
        }
    }
}

/// Beyond the pin, which raised one Bezier span only: a cubic of two spans written as a
/// quintic with another knot is the same curve, rational weights kept; a target lacking the
/// raised inner knot's multiplicity, of lower degree or another domain is refused.
#[test]
fn a_curve_of_several_spans_is_raised_and_refined_in_one_pass() {
    let c = NurbsCurve::<3>::new(
        kv(3, &[0., 0., 0., 0., 0.4, 1., 1., 1., 1.]),
        vec![
            [0., 0., 0.],
            [1., 2., 0.],
            [2., -1., 1.],
            [3., 1., 0.],
            [4., 0.5, 2.],
        ],
        Some(vec![1., 0.8, 1.3, 0.9, 1.]),
    )
    .unwrap();
    let to = kv(
        5,
        &[
            0., 0., 0., 0., 0., 0., 0.4, 0.4, 0.4, 0.7, 1., 1., 1., 1., 1., 1.,
        ],
    );
    let e = c.embed(&to).unwrap();
    assert_eq!(e.knots(), to.knots());
    for i in 0..=20 {
        let t = f64::from(i) / 20.0;
        let (p, q) = (
            c.point(t, Approach::Above).unwrap(),
            e.point(t, Approach::Above).unwrap(),
        );
        for (x, y) in p.iter().zip(q) {
            assert!((x - y).abs() < 1e-12, "{t}: {p:?} {q:?}");
        }
    }
    let short = kv(
        5,
        &[
            0., 0., 0., 0., 0., 0., 0.4, 0.4, 0.7, 1., 1., 1., 1., 1., 1.,
        ],
    );
    assert_eq!(c.embed(&short), Err(NurbsError::NotContained));
    let lower = kv(2, &[0., 0., 0., 0.4, 1., 1., 1.]);
    assert_eq!(c.embed(&lower), Err(NurbsError::NotContained));
    let other = kv(3, &[0., 0., 0., 0., 0.4, 2., 2., 2., 2.]);
    assert_eq!(c.embed(&other), Err(NurbsError::NotContained));
}

/// A short row on the knots of a long one: all its missing knots are inserted in one pass, to the
/// bit the points that inserting them one after another gives, and each is paid before it is made.
#[test]
fn a_short_curve_on_many_knots_is_paid_knot_by_knot() {
    let bits = |c: &NurbsCurve<2>| -> Vec<u64> {
        let all = c
            .points()
            .iter()
            .chain(c.weighted_points().unwrap_or_default());
        all.flatten().map(|x| x.to_bits()).collect()
    };
    for weights in [None, Some(vec![1.0, 0.7, 2.0])] {
        let row = NurbsCurve::<2>::new(
            kv(2, &[0., 0., 0., 1., 1., 1.]),
            vec![[0., 0.], [0.5, 0.], [1., 1.]],
            weights,
        )
        .unwrap();
        let used = [64_u32, 256].map(|n| {
            let inner = (1..n).flat_map(|i| [f64::from(i) / f64::from(n); 3]);
            let knots: Vec<f64> = [0.0; 4].into_iter().chain(inner).chain([1.0; 4]).collect();
            let to = kv(3, &knots);
            let mut asked = Vec::new();
            let on = row.embed_paid(&to, &mut |k| {
                asked.push(k);
                Ok::<_, ()>(())
            });
            let on = on.unwrap().unwrap();
            let mut one = row.elevate(1).unwrap();
            for i in 1..n {
                one = one
                    .insert_knot_direct(f64::from(i) / f64::from(n), 3)
                    .unwrap();
            }
            assert_eq!(bits(&on), bits(&one), "{n}");
            assert_eq!(on, one);
            assert_eq!(row.embed(&to).unwrap(), on);
            // the curve's and the target's numbers, then a degree and one for each knot
            assert_eq!(asked[0], 6 + 3 + knots.len());
            assert_eq!(asked[1..], vec![4; n as usize - 1]);
            for end in [0, 1, asked.len() / 2, asked.len() - 1] {
                let mut left = end;
                let ended = row.embed_paid(&to, &mut |_| {
                    left = left.checked_sub(1).ok_or(end)?;
                    Ok(())
                });
                assert_eq!(ended, Err(end));
            }
            asked.iter().sum::<usize>()
        });
        assert!(used[1] < 4 * used[0] + 20, "{used:?}");
    }
}
