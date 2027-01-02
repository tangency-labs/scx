// Written for solidcorex. Apache-2.0.
//! Pascal's triangle of binomial coefficients `C(n, k)` in `f64`, and the product of two
//! polynomials in Bernstein form, which is read from it ([`bernstein_product`]).
//!
//! Lives in `scx-num` (layer 0) so `scx-nurbs`, `scx-algo`, and every geometry crate above them
//! share one cached table without heap-allocating private Pascal rows per call.
//!
//! Exact for `n <= 56`; past that each entry is the rounded sum of its two parents up to row
//! [`MAX_ROW`] (`C(1024, 512)` is about `4.5e306`, finite in `f64`).

use std::sync::OnceLock;

/// The largest row in the common cached table (`2 * 128`).
pub const COMMON_MAX_ROW: usize = 256;

/// The largest row in the wide cached table (`2 * 512`). Its middle binomial is finite in `f64`,
/// as every row's is up to 1029.
pub const MAX_ROW: usize = 1024;

/// The first rows of Pascal's triangle (`n <= 9`), zero past `k = n`.
// perf: rational surface partials (`n <= 6`) and analytic/torus Bernstein polynomials (`n <= 9`)
// ask for small rows in hot loops; reading them inline avoids a `OnceLock` check per lookup.
static LOW: [[f64; 10]; 10] = [
    [1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
    [1.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
    [1.0, 2.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
    [1.0, 3.0, 3.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
    [1.0, 4.0, 6.0, 4.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0],
    [1.0, 5.0, 10.0, 10.0, 5.0, 1.0, 0.0, 0.0, 0.0, 0.0],
    [1.0, 6.0, 15.0, 20.0, 15.0, 6.0, 1.0, 0.0, 0.0, 0.0],
    [1.0, 7.0, 21.0, 35.0, 35.0, 21.0, 7.0, 1.0, 0.0, 0.0],
    [1.0, 8.0, 28.0, 56.0, 70.0, 56.0, 28.0, 8.0, 1.0, 0.0],
    [1.0, 9.0, 36.0, 84.0, 126.0, 126.0, 84.0, 36.0, 9.0, 1.0],
];

/// Pascal's triangle from row `from`, generating `count` rows, each from the one before.
fn pascal_rows(from: &[f64], count: usize) -> Vec<Vec<f64>> {
    let mut rows: Vec<Vec<f64>> = Vec::with_capacity(count);
    let mut row = from.to_vec();
    for _ in 0..count {
        let next: Vec<f64> = core::iter::once(1.0)
            .chain(row.windows(2).map(|w| match *w {
                [a, b] => a + b,
                _ => 0.0,
            }))
            .chain(core::iter::once(1.0))
            .collect();
        rows.push(row);
        row = next;
    }
    rows
}

/// Pascal's triangle up to row [`COMMON_MAX_ROW`], built once.
fn pascal() -> &'static [Vec<f64>] {
    static ROWS: OnceLock<Vec<Vec<f64>>> = OnceLock::new();
    ROWS.get_or_init(|| pascal_rows(&[1.0], COMMON_MAX_ROW + 1))
}

/// Rows past [`COMMON_MAX_ROW`] up to [`MAX_ROW`], built once on the first wide lookup (the
/// common table stays small when no wide polynomial is formed).
fn pascal_wide() -> &'static [Vec<f64>] {
    static ROWS: OnceLock<Vec<Vec<f64>>> = OnceLock::new();
    ROWS.get_or_init(|| {
        let last = pascal().last().map_or(&[1.0][..], Vec::as_slice);
        let mut rows = pascal_rows(last, MAX_ROW - COMMON_MAX_ROW + 1);
        // The first row is the common table's last.
        rows.remove(0);
        rows
    })
}

/// `C(n, k)` as `f64`, for `n <= MAX_ROW`: exact for `n <= 56`, past it Pascal's sums, each
/// rounded (an enclosure that takes it as exact needs `n <= 56`). Zero for `k > n` or
/// `n > MAX_ROW`, so a quotient by it is no number there.
#[inline]
#[must_use]
pub fn binomial(n: usize, k: usize) -> f64 {
    match LOW.get(n) {
        Some(row) => row.get(k).copied().unwrap_or(0.0),
        None => tabled(n, k),
    }
}

/// [`binomial`] from the lazily initialized tables.
fn tabled(n: usize, k: usize) -> f64 {
    let common = pascal();
    let row = match common.get(n) {
        Some(row) => Some(row),
        None => pascal_wide().get(n - common.len()),
    };
    row.and_then(|r| r.get(k)).copied().unwrap_or(0.0)
}

/// Row `n` of Pascal's triangle, `C(n, k)` for `k = 0..=n`, matching [`binomial`]: read once
/// by a loop over the row rather than looked up per term. Empty past [`MAX_ROW`].
// perf: a low row is read without the table, which a process that asks for no other never builds
// (190,000 instructions).
#[inline]
#[must_use]
pub fn binomials(n: usize) -> &'static [f64] {
    match LOW.get(n).and_then(|row| row.get(..=n)) {
        Some(row) => row,
        None => tabled_row(n),
    }
}

/// [`binomials`] from the lazily initialized tables.
fn tabled_row(n: usize) -> &'static [f64] {
    let common = pascal();
    match common.get(n) {
        Some(row) => row,
        None => pascal_wide()
            .get(n - common.len())
            .map_or(&[][..], Vec::as_slice),
    }
}

/// The Bernstein coefficients of the product of the polynomials whose coefficients are `a` (degree
/// `p`, one less than their number) and `b` (degree `q`): degree `p + q`, each term
/// `C(p, i) C(q, j) / C(p + q, i + j) a_i b_j` added into the coefficient `i + j` (Farouki and
/// Rajan, "Algorithms for polynomials in Bernstein form", CAGD 5, 1988).
///
/// A term is worked from left to right as it stands here, and the terms are added from the least
/// `i` up. The binomials and the products of two of them are exact up to `p + q = 56`, so there a
/// coefficient is off by no more than `gamma(min(p, q) + 3)` of the sum of its terms' sizes, as long
/// as no step of a term overflows or falls below the least normal number. Past 56 the
/// binomials are rounded too, and past [`MAX_ROW`] every coefficient is NaN.
///
/// Empty where `a` or `b` is: no coefficients are no polynomial. A coefficient that comes to zero
/// is `0`, never `-0`.
#[inline]
#[must_use]
pub fn bernstein_product(a: &[f64], b: &[f64]) -> Vec<f64> {
    let (Some(p), Some(q)) = (a.len().checked_sub(1), b.len().checked_sub(1)) else {
        return Vec::new();
    };
    // perf: each row is looked up once, not once a term.
    let (of_a, of_b, of_both) = (binomials(p), binomials(q), binomials(p + q));
    if of_both.is_empty() {
        return vec![f64::NAN; p + q + 1];
    }
    let mut out = vec![0.0; p + q + 1];
    for (i, (x, ci)) in a.iter().zip(of_a).enumerate() {
        let sums = out.iter_mut().zip(of_both).skip(i);
        for ((sum, ck), (y, cj)) in sums.zip(b.iter().zip(of_b)) {
            *sum += ci * cj / ck * x * y;
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn exact_through_row_56_and_matches_rows() {
        let mut exact: Vec<u128> = vec![1];
        for n in 0..=56 {
            let row = binomials(n);
            assert_eq!(row.len(), n + 1, "row {n}");
            assert_eq!(row[0], 1.0);
            assert_eq!(row[n], 1.0);
            for (k, &expected) in exact.iter().enumerate() {
                assert!(expected <= (1_u128 << 53) || n > 55);
                let as_f64 = expected as f64;
                assert_eq!(binomial(n, k), as_f64, "C({n}, {k})");
                assert_eq!(row[k], as_f64, "row {n}[{k}]");
                assert_eq!(binomial(n, n - k), as_f64, "symmetry C({n}, {k})");
            }
            assert_eq!(binomial(n, n + 1), 0.0, "k > n for row {n}");
            if n <= 52 {
                let sum: f64 = row.iter().sum();
                assert_eq!(sum, (1_u64 << n) as f64, "row sum 2^{n}");
            }
            let mut next = Vec::with_capacity(exact.len() + 1);
            next.push(1);
            for w in exact.windows(2) {
                next.push(w[0] + w[1]);
            }
            next.push(1);
            exact = next;
        }
    }

    #[test]
    fn low_common_wide_and_out_of_range_agree() {
        // Check across the LOW/common boundary (9/10), common/wide boundary (256/257), and MAX_ROW.
        for n in [0, 6, 9, 10, 56, COMMON_MAX_ROW, COMMON_MAX_ROW + 1, MAX_ROW] {
            let row = binomials(n);
            assert_eq!(row.len(), n + 1, "row {n}");
            assert_eq!(row[0], 1.0);
            assert_eq!(row[n], 1.0);
            assert_eq!(binomial(n, 0), 1.0);
            assert_eq!(binomial(n, n), 1.0);
            assert_eq!(binomial(n, 1), n as f64);
            assert_eq!(binomial(n, n / 2), row[n / 2]);
            assert!(row[n / 2].is_finite(), "C({n}, {}) must be finite", n / 2);
            assert_eq!(binomial(n, n + 1), 0.0);
        }
        // Recurrence across the common -> wide boundary.
        let prev = binomials(COMMON_MAX_ROW);
        let next = binomials(COMMON_MAX_ROW + 1);
        for k in 1..=COMMON_MAX_ROW {
            assert_eq!(next[k], prev[k - 1] + prev[k]);
        }
        // Past MAX_ROW: zero and empty slice.
        assert_eq!(binomial(MAX_ROW + 1, 0), 0.0);
        assert_eq!(binomial(MAX_ROW + 1, 1), 0.0);
        assert_eq!(binomial(MAX_ROW + 1, 3), 0.0);
        assert!(binomials(MAX_ROW + 1).is_empty());
        assert!(binomials(usize::MAX).is_empty());

        // Row 57 is the first row containing an entry that no double represents exactly.
        let whole = |n: u128, k: u128| (0..k).fold(1_u128, |c, i| c * (n - i) / (i + 1));
        let past = whole(57, 25);
        assert_ne!(binomial(57, 25) as u128, past);
        assert_ne!(past as f64 as u128, past);

        // Wide rows agree with the multiplicative formula to rounding and obey Pascal's sum.
        let product =
            |n: usize, k: usize| (1..=k).fold(1.0_f64, |d, i| d * ((n + i - k) as f64 / i as f64));
        for n in [COMMON_MAX_ROW, COMMON_MAX_ROW + 1, 600, MAX_ROW] {
            for k in [0, 1, 7, n / 3, n / 2, n] {
                let (b, r) = (binomial(n, k), product(n, k));
                assert!(
                    b.is_finite() && ((b - r) / r).abs() < 1.0e-12,
                    "C({n}, {k}): {b} vs {r}"
                );
                if n < MAX_ROW {
                    assert_eq!(binomial(n, k) + binomial(n, k + 1), binomial(n + 1, k + 1));
                }
            }
        }
    }

    /// Whole numbers from -`most` to `most`, the same ones on every run.
    fn whole_numbers(count: usize, most: i64, seed: &mut u64) -> Vec<i64> {
        (0..count)
            .map(|_| {
                *seed = seed
                    .wrapping_mul(6_364_136_223_846_793_005)
                    .wrapping_add(1_442_695_040_888_963_407);
                (*seed >> 33) as i64 % (2 * most + 1) - most
            })
            .collect()
    }

    fn doubles(v: &[i64]) -> Vec<f64> {
        v.iter().map(|&x| x as f64).collect()
    }

    fn bits(v: &[f64]) -> Vec<u64> {
        v.iter().map(|x| x.to_bits()).collect()
    }

    #[test]
    fn a_product_is_the_polynomials_product_within_its_rounding() {
        const SCALE: f64 = (1_u64 << 40) as f64;
        // (1 + t) (3 (1 - t)^2 + 2 t (1 - t) + 5 t^2)
        let r = bernstein_product(&[1.0, 2.0], &[3.0, 1.0, 5.0]);
        assert_eq!(r.len(), 4);
        for (x, y) in r.iter().zip([3.0, 8.0 / 3.0, 3.0, 10.0]) {
            assert!((x - y).abs() <= 1e-15, "{r:?}");
        }
        // Against the exact coefficient: a whole number over `C(p + q, k)`.
        let mut seed = 1;
        for p in 0..=14 {
            for q in 0..=14 {
                let a = whole_numbers(p + 1, 1 << 16, &mut seed);
                let b = whole_numbers(q + 1, 1 << 16, &mut seed);
                let r = bernstein_product(&doubles(&a), &doubles(&b));
                assert_eq!(r.len(), p + q + 1);
                let (mut over, mut sizes) = (vec![0_i128; p + q + 1], vec![0_i128; p + q + 1]);
                for (i, &x) in a.iter().enumerate() {
                    for (j, &y) in b.iter().enumerate() {
                        let ways = (binomial(p, i) * binomial(q, j)) as i128;
                        let term = ways * i128::from(x) * i128::from(y);
                        over[i + j] += term;
                        sizes[i + j] += term.abs();
                    }
                }
                let bound = crate::certified::gamma(p.min(q) + 3);
                for (k, x) in r.iter().enumerate() {
                    let c = binomial(p + q, k);
                    let off = (x * SCALE) as i128 * c as i128 - over[k] * SCALE as i128;
                    // the last term is what the scaled coefficient lost as a whole number
                    let most = bound * sizes[k] as f64 * SCALE * (1.0 + 1e-9) + c;
                    assert!(
                        off.unsigned_abs() as f64 <= most,
                        "{p} {q} {k}: {off} {most}"
                    );
                }
            }
        }
    }

    #[test]
    fn a_product_is_worked_in_the_order_it_says() {
        let mut seed = 2;
        // Across the low rows, the common table and the wide one.
        for (p, q) in [
            (0, 0),
            (1, 1),
            (3, 2),
            (5, 4),
            (5, 5),
            (9, 9),
            (31, 31),
            (200, 90),
        ] {
            let mut a = doubles(&whole_numbers(p + 1, 1 << 30, &mut seed));
            let mut b = doubles(&whole_numbers(q + 1, 1 << 30, &mut seed));
            for x in &mut a {
                *x /= 3.0;
            }
            for x in &mut b {
                *x /= 7.0;
            }
            let mut want = vec![0.0; p + q + 1];
            for i in 0..=p {
                for j in 0..=q {
                    want[i + j] +=
                        binomial(p, i) * binomial(q, j) / binomial(p + q, i + j) * a[i] * b[j];
                }
            }
            assert_eq!(bits(&bernstein_product(&a, &b)), bits(&want), "{p} {q}");
        }
    }

    #[test]
    fn a_product_of_nothing_of_zeros_and_of_no_numbers() {
        assert!(bernstein_product(&[], &[1.0, 2.0]).is_empty());
        assert!(bernstein_product(&[1.0, 2.0], &[]).is_empty());
        assert!(bernstein_product(&[], &[]).is_empty());
        // A constant keeps the other's coefficients.
        assert_eq!(
            bernstein_product(&[2.0], &[1.0, 0.1, -3.0]),
            [2.0, 0.2, -6.0]
        );
        // No -0, whatever the zeros' signs.
        let zeros = bernstein_product(&[-0.0, 0.0, -0.0], &[1.0, -1.0]);
        assert_eq!(bits(&zeros), [0; 4]);
        // What is no number, or has no end, stays in the coefficients it is a part of.
        let r = bernstein_product(&[1.0, f64::NAN], &[1.0, 1.0]);
        assert!(r[0] == 1.0 && r[1].is_nan() && r[2].is_nan());
        let r = bernstein_product(&[1.0, f64::INFINITY], &[1.0, -1.0]);
        assert!(r[0] == 1.0 && r[1] == f64::INFINITY && r[2] == f64::NEG_INFINITY);
    }

    #[test]
    fn a_product_past_the_table_is_no_number() {
        let (half, one) = (vec![1.0; MAX_ROW / 2 + 1], [1.0, 1.0]);
        let widest = bernstein_product(&half, &half);
        assert_eq!(widest.len(), MAX_ROW + 1);
        assert!(widest.iter().all(|x| (x - 1.0).abs() < 1e-9));
        let past = bernstein_product(&widest, &one);
        assert_eq!(past.len(), MAX_ROW + 2);
        assert!(past.iter().all(|x| x.is_nan()));
    }
}
