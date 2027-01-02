// Written for solidcorex. Apache-2.0.
//! `scx-algo`: `polynomial.rs`.
//!
//! The pools give random and edge coefficients; `poly_from_roots` adds every polynomial
//! built from a small set of real roots (with repeats, so double and triple roots), with
//! a complex pair, with the constant term moved by about each threshold, and with the
//! leading coefficient at zero or near it, so each branch of the three solvers runs (the
//! grazing discriminant, the triple root, three real roots, the resolvent's `u` or `v`
//! below zero, the duplicate removal).
//!
//! Every result is judged against the truth alone, with no pin (80 QK11): the cubic and
//! quartic against their contract and the exact real roots ([`poly_meets_contract`]), the
//! quadratic (and each solver's fall-back to it) against its documented closed form
//! ([`quadratic_closed_form`]), to the bit.

use crate::harness::Law;
use crate::holds;
use scx_testkit::Rat;

const R: &[f64] = &[-3.0, -2.0, -1.0, -0.5, 0.0, 1e-9, 0.5, 1.0, 2.0, 3.0];
const NUDGE: &[f64] = &[0.0, 1e-13, -1e-13, 1e-10, -1e-10, 1e-7, -1e-7];
const LEAD: &[f64] = &[1.0, -2.0, 1e-13, 0.0];

/// Coefficients (ascending) of `lead * prod (x - r)`.
fn from_roots(roots: &[f64], lead: f64) -> Vec<f64> {
    let mut c = vec![lead];
    for &r in roots {
        let mut n = vec![0.0; c.len() + 1];
        for (i, &a) in c.iter().enumerate() {
            if let Some(s) = n.get_mut(i + 1) {
                *s += a;
            }
            if let Some(s) = n.get_mut(i) {
                *s -= r * a;
            }
        }
        c = n;
    }
    c
}

/// Every multiset of `k` roots from `R`.
fn multisets(k: usize) -> Vec<Vec<f64>> {
    fn go(k: usize, from: usize, cur: &mut Vec<f64>, out: &mut Vec<Vec<f64>>) {
        if cur.len() == k {
            out.push(cur.clone());
            return;
        }
        for i in from..R.len() {
            if let Some(&r) = R.get(i) {
                cur.push(r);
                go(k, i, cur, out);
                cur.pop();
            }
        }
    }
    let mut out = Vec::new();
    go(k, 0, &mut Vec::new(), &mut out);
    out
}

/// The structured cases of degree `deg` (ascending coefficients, `deg + 1` of them).
pub(crate) fn cases(deg: usize) -> Vec<Vec<f64>> {
    let mut out = Vec::new();
    for lead in LEAD {
        for roots in multisets(deg) {
            for nudge in NUDGE {
                let mut c = from_roots(&roots, *lead);
                if let Some(c0) = c.first_mut() {
                    *c0 += nudge;
                }
                out.push(c);
            }
        }
        // a complex pair `x^2 + 1` times real roots
        if deg >= 2 {
            for roots in multisets(deg - 2) {
                let real = from_roots(&roots, *lead);
                let mut c = vec![0.0; deg + 1];
                for (i, &a) in real.iter().enumerate() {
                    if let Some(s) = c.get_mut(i) {
                        *s += a;
                    }
                    if let Some(s) = c.get_mut(i + 2) {
                        *s += a;
                    }
                }
                out.push(c);
            }
        }
    }
    out
}

pub(crate) fn arr<const N: usize>(c: &[f64]) -> [f64; N] {
    let mut a = [0.0; N];
    for (s, &v) in a.iter_mut().zip(c) {
        *s = v;
    }
    a
}

/// The contract's `η` (module docs of `scx_algo::polynomial`): `2^-90`.
const POLY_ETA: f64 = 8.077935669463161e-28;

/// `Σ |c_i| |x|^i`.
fn poly_size(c: &[f64], x: f64) -> f64 {
    c.iter().rev().fold(0.0, |s, a| s * x.abs() + a.abs())
}

/// The distinct real roots of `c` (every coefficient finite, not all zero) as exact
/// rationals with their multiplicities, ascending, each to within `2^-116` of the least
/// nonzero root's magnitude (from Cauchy's lower bound), never coarser than needed to tell
/// doubles apart there. A zero root is exactly zero.
///
/// The result depends on `c` alone, and the sweep asks for the same `c` at every tolerance and
/// from several tests, so the results are kept by the coefficients' bits (a pure function, so
/// nothing but the time changes).
fn exact_real_roots(c: &[f64]) -> std::sync::Arc<(scx_testkit::poly::Poly, Vec<(Rat, u32)>)> {
    use std::collections::HashMap;
    use std::sync::{Arc, Mutex, OnceLock};
    type Roots = Arc<(scx_testkit::poly::Poly, Vec<(Rat, u32)>)>;
    static CACHE: OnceLock<Mutex<HashMap<Vec<u64>, Roots>>> = OnceLock::new();
    let key: Vec<u64> = c.iter().map(|x| x.to_bits()).collect();
    let cache = CACHE.get_or_init(Default::default);
    if let Some(hit) = cache.lock().ok().and_then(|m| m.get(&key).cloned()) {
        return hit;
    }
    let fresh = Arc::new(exact_real_roots_uncached(c));
    if let Ok(mut m) = cache.lock() {
        m.insert(key, fresh.clone());
    }
    fresh
}

fn exact_real_roots_uncached(c: &[f64]) -> (scx_testkit::poly::Poly, Vec<(Rat, u32)>) {
    let rc: Vec<Rat> = c.iter().filter_map(|&x| Rat::from_f64(x)).collect();
    let p = scx_testkit::poly::Poly::new(rc);
    let zeros = c.iter().take_while(|&&v| v == 0.0).count();
    let rest = c.get(zeros..).unwrap_or(&[]);
    let mut roots = Vec::new();
    if let Some((&low, high)) = rest.split_first() {
        // every nonzero root has `|r| >= |c_k| / (|c_k| + max_{i>k} |c_i|)`
        let top = high.iter().fold(0.0f64, |m, v| m.max(v.abs()));
        let bound = low.abs() / (low.abs() + top);
        let e = if bound > 0.0 && bound.is_finite() {
            (scx_num::fmath::log2(bound).floor() as i64 - 116).max(-1200)
        } else {
            -1200
        };
        let q =
            scx_testkit::poly::Poly::new(rest.iter().filter_map(|&x| Rat::from_f64(x)).collect());
        roots = q
            .real_roots(&Rat::one().scale(e))
            .into_iter()
            .map(|r| (r.at.mid(), r.multiplicity))
            .collect();
    }
    if zeros > 0 {
        let at = roots.partition_point(|(r, _)| *r < Rat::zero());
        roots.insert(at, (Rat::zero(), zeros as u32));
    }
    (p, roots)
}

/// Twice the contract's bound at the true root `r` (half an ulp plus the pseudo-zero radius
/// `min_k (k! η S(r) / |p^(k)(r)|)^(1/k)`), doubled so that half the least subnormal's
/// spacing is not rounded away.
fn poly_root_bound(p: &scx_testkit::poly::Poly, c: &[f64], r: &Rat) -> f64 {
    let x = r.to_f64();
    let s = poly_size(c, x);
    let (mut d, mut fact, mut best) = (p.clone(), 1.0, f64::INFINITY);
    for k in 1..c.len() {
        d = d.derivative();
        fact *= k as f64;
        let v = d.eval(r).to_f64().abs();
        if v > 0.0 {
            let y = fact * POLY_ETA * s / v;
            let root = match k {
                1 => y,
                2 => y.sqrt(),
                3 => scx_num::fmath::cbrt(y),
                _ => y.sqrt().sqrt(),
            };
            best = best.min(root);
        }
    }
    (x.abs().next_up() - x.abs()) + 2.0 * best
}

/// The roots `got` of the polynomial `c` (lowest coefficient first) against the contract of
/// `scx_algo::polynomial` and the exact truth: ascending and distinct; each true real root
/// in the double range with a returned root within half an ulp plus its pseudo-zero radius
/// (a cluster may be reported once); each returned root that near a true root, or a point where the exact
/// `|p|` is within `η S`. No roots for a coefficient that is not finite; anything for the
/// zero polynomial (every number is a root).
fn poly_meets_contract(c: &[f64], got: &[f64]) -> Result<(), String> {
    if !c.iter().all(|v| v.is_finite()) {
        return if got.is_empty() {
            Ok(())
        } else {
            Err(format!("{got:?} for a coefficient not finite"))
        };
    }
    if c.iter().all(|&v| v == 0.0) {
        return Ok(());
    }
    if got
        .windows(2)
        .any(|w| w[0].partial_cmp(&w[1]) != Some(core::cmp::Ordering::Less))
        || got.len() + 1 > c.len()
    {
        return Err(format!("{got:?}: not distinct and ascending"));
    }
    let exact = exact_real_roots(c);
    let (p, truth) = (&exact.0, &exact.1);
    // twice the distance, as the bound
    let dist = |x: f64, r: &Rat| {
        Rat::from_f64(x).map_or(f64::INFINITY, |rx| (&rx - r).abs().scale(1).to_f64())
    };
    // a root past the double range has no double to be returned
    for (r, m) in truth.iter().filter(|(r, _)| r.to_f64().is_finite()) {
        let b = poly_root_bound(p, c, r);
        let near = got
            .iter()
            .map(|&x| dist(x, r))
            .fold(f64::INFINITY, f64::min);
        if !matches!(
            near.partial_cmp(&b),
            Some(core::cmp::Ordering::Less | core::cmp::Ordering::Equal)
        ) {
            return Err(format!(
                "true root {:e} (multiplicity {m}) has none within {:.3e} (nearest {:.3e})",
                r.to_f64(),
                0.5 * b,
                0.5 * near
            ));
        }
    }
    for &x in got {
        let Some(rx) = Rat::from_f64(x) else {
            return Err(format!("returned {x}"));
        };
        let near = truth
            .iter()
            .any(|(r, _)| dist(x, r) <= poly_root_bound(p, c, r));
        if !(near || p.eval(&rx).abs().to_f64() <= POLY_ETA * poly_size(c, x)) {
            return Err(format!("returned {x:e} is no root"));
        }
    }
    Ok(())
}

/// The polynomial the cubic solver solves: the cubic, or the quadratic below it when the
/// leading coefficient is below the tolerance (or zero). Decided as the solver decides.
fn cubic_used(c: &[f64; 4], tol: f64) -> &[f64] {
    if c[3].abs() < tol || c[3] == 0.0 {
        &c[..3]
    } else {
        c
    }
}

/// The polynomial the quartic solver solves: the quartic, or what the cubic solver solves
/// when the leading coefficient is below the tolerance (or zero). Decided as the solvers
/// decide, so a NaN tolerance keeps the quartic.
fn quartic_used(c: &[f64; 5], tol: f64) -> &[f64] {
    let below = |v: f64| v.abs() < tol || v == 0.0;
    match c {
        [.., c3, c4] if below(*c4) && below(*c3) => &c[..3],
        [.., c4] if below(*c4) => &c[..4],
        _ => c,
    }
}

/// `solve_quadratic`'s documented closed form (Graphics Gems I; the module docs of
/// `scx_algo::polynomial`): with `c = [C, B, A]`, no roots when one of them is not finite, or
/// when `|A|` and `|B|` are below `tol` or exactly zero; `-C / B` when only `|A|` is; `0` and
/// `-B / A` (or `0` alone when `|B|` is below `tol`) when `|C|` is; else, with `p = B / 2A`,
/// `q = C / A` and `d = p^2 - q`, the one grazing root `-p` when `|d|` is below `tol` (or `d`
/// is negative and `|d|` below `EFF_ZERO_SQRT`), none when `d` is negative, and `sqrt(d) -
/// p`, `-sqrt(d) - p` otherwise. Each step is one IEEE operation, so the roots are exact to
/// the bit. (The pin's quadratic is this same form, which the comparison with it checked, but
/// for an `A` or `B` of exactly zero at a `tol` of zero or NaN, where the pin divides by it
/// (bug:quadratic-without-a-square-answers-nan), and for coefficients that are not finite,
/// which it computes with.)
pub(crate) fn quadratic_closed_form(c: &[f64; 3], tol: f64) -> Vec<f64> {
    let [c0, c1, c2] = *c;
    if !c.iter().all(|v| v.is_finite()) {
        return vec![];
    }
    let none = |v: f64| v.abs() < tol || v == 0.0;
    if none(c2) {
        return if none(c1) { vec![] } else { vec![-c0 / c1] };
    }
    if c0.abs() < tol {
        return if c1.abs() < tol {
            vec![0.0]
        } else {
            vec![0.0, -c1 / c2]
        };
    }
    let p = c1 / (2.0 * c2);
    let q = c0 / c2;
    let d = p * p - q;
    if d.abs() < tol || (d < 0.0 && d.abs() < scx_num::math::EFF_ZERO_SQRT) {
        vec![-p]
    } else if d < 0.0 {
        vec![]
    } else {
        let s = scx_num::vector3d::sqrt(d);
        vec![s - p, -s - p]
    }
}

/// The roots `got` of the polynomial `used` (what a solver solves at its tolerance, from
/// [`cubic_used`] or [`quartic_used`]): a quadratic's must be its closed form to the bit; a
/// cubic's or quartic's must meet the contract ([`poly_meets_contract`]). The verdicts
/// are kept by the polynomial's and the roots' bits (the check is a pure function of them,
/// and the tolerance sweep repeats each polynomial at every tolerance).
fn poly_holds(used: &[f64], got: &[f64], tol: f64) -> Result<(), String> {
    use std::collections::HashMap;
    use std::sync::{Mutex, OnceLock};
    if let [c0, c1, c2] = *used {
        let want = quadratic_closed_form(&[c0, c1, c2], tol);
        let same = got.len() == want.len()
            && got
                .iter()
                .zip(&want)
                .all(|(x, w)| x.to_bits() == w.to_bits());
        return if same {
            Ok(())
        } else {
            Err(format!("{got:?}, the closed form {want:?}"))
        };
    }
    type Key = (Vec<u64>, Vec<u64>);
    static SEEN: OnceLock<Mutex<HashMap<Key, Result<(), String>>>> = OnceLock::new();
    let key = (
        used.iter().map(|x| x.to_bits()).collect(),
        got.iter().map(|x| x.to_bits()).collect(),
    );
    let seen = SEEN.get_or_init(Default::default);
    if let Some(v) = seen.lock().ok().and_then(|m| m.get(&key).cloned()) {
        return v;
    }
    let v = poly_meets_contract(used, got);
    if let Ok(mut m) = seen.lock() {
        m.insert(key, v.clone());
    }
    v
}

/// `solve_quadratic` is its closed form.
fn quadratic_law() -> Law<([f64; 3], f64), Vec<f64>> {
    Law::new("the closed form", |(c, tol), got| poly_holds(c, got, *tol))
}

/// `solve_cubic`: the contract on the exact roots, or the quadratic's closed form below
/// the tolerance (research 71).
fn cubic_law() -> Law<([f64; 4], f64), Vec<f64>> {
    Law::new("the contract on the exact roots", |(c, tol), got| {
        poly_holds(cubic_used(c, *tol), got, *tol)
    })
}

/// `solve_quartic`: as [`cubic_law`], on the quartic, the cubic or the quadratic the
/// tolerance leaves.
fn quartic_law() -> Law<([f64; 4], f64, f64), Vec<f64>> {
    Law::new(
        "the contract on the exact roots",
        |([a, b, d, f], e, tol), got| {
            let c = [*a, *b, *d, *f, *e];
            poly_holds(quartic_used(&c, *tol), got, *tol)
        },
    )
}

/// Every structured polynomial at one tolerance, each by its solver's law.
fn from_roots_law() -> Law<(f64,), Vec<Vec<f64>>> {
    Law::new("each solver's law", |(tol,), got| {
        let mut got = got.iter();
        let mut next = || got.next().ok_or("fewer results than cases");
        for c in cases(2) {
            poly_holds(&c, next()?, *tol).map_err(|e| format!("quadratic {c:?}: {e}"))?;
        }
        for c in cases(3) {
            let k = arr::<4>(&c);
            poly_holds(cubic_used(&k, *tol), next()?, *tol)
                .map_err(|e| format!("cubic {c:?}: {e}"))?;
        }
        for c in cases(4) {
            let k = arr::<5>(&c);
            poly_holds(quartic_used(&k, *tol), next()?, *tol)
                .map_err(|e| format!("quartic {c:?}: {e}"))?;
        }
        if got.next().is_some() {
            return Err("more results than cases".to_owned());
        }
        Ok(())
    })
}

/// `Roots::new()` holds no roots and is the default.
fn roots_type_law() -> Law<(), (Vec<f64>, usize, bool, bool)> {
    Law::new("no roots, the default", |(), got| {
        if *got == (vec![], 0, true, true) {
            Ok(())
        } else {
            Err(format!("{got:?}"))
        }
    })
}

holds!(poly_quadratic, quadratic_law, |c: [f64; 3], tol: f64| {
    m::polynomial::solve_quadratic(&c, tol).to_vec()
});
holds!(poly_cubic, cubic_law, |c: [f64; 4], tol: f64| {
    m::polynomial::solve_cubic(&c, tol).to_vec()
});
holds!(
    poly_quartic,
    quartic_law,
    |c: [f64; 4], e: f64, tol: f64| {
        let [a, b, d, f] = c;
        m::polynomial::solve_quartic(&[a, b, d, f, e], tol).to_vec()
    }
);
holds!(poly_roots_type, roots_type_law, || {
    let r = m::polynomial::Roots::new();
    let d = m::polynomial::Roots::default();
    (
        r.as_slice().to_vec(),
        r.len(),
        r == d,
        format!("{r:?}") == format!("{d:?}"),
    )
});
/// `poly_from_roots` is eight tests, each on every eighth tolerance of the one pool
/// (seeded as the whole test was), so the shards judge exactly the inputs the whole test
/// did, in parallel.
macro_rules! poly_from_roots_shard {
    ($name:ident, $i:expr) => {
        holds!(
            $name,
            from_roots_law,
            shard = ($i, 8, "poly_from_roots"),
            |tol: f64| {
                let mut out: Vec<Vec<f64>> = Vec::new();
                for c in cases(2) {
                    out.push(m::polynomial::solve_quadratic(&arr::<3>(&c), tol).to_vec());
                }
                for c in cases(3) {
                    out.push(m::polynomial::solve_cubic(&arr::<4>(&c), tol).to_vec());
                }
                for c in cases(4) {
                    out.push(m::polynomial::solve_quartic(&arr::<5>(&c), tol).to_vec());
                }
                out
            }
        );
    };
}
poly_from_roots_shard!(poly_from_roots_0, 0);
poly_from_roots_shard!(poly_from_roots_1, 1);
poly_from_roots_shard!(poly_from_roots_2, 2);
poly_from_roots_shard!(poly_from_roots_3, 3);
poly_from_roots_shard!(poly_from_roots_4, 4);
poly_from_roots_shard!(poly_from_roots_5, 5);
poly_from_roots_shard!(poly_from_roots_6, 6);
poly_from_roots_shard!(poly_from_roots_7, 7);
