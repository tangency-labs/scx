// Written for solidcorex. Apache-2.0.
//! The Bernstein form against the one that works its factors out at every term and copies the
//! forms at every step, kept here as it was: the same bits, and the same refusals.

use super::*;
use crate::Net;
use scx_base::hash::Rng;
use scx_nurbs::KnotVector;

/// [`power_to_bernstein`] with its factors worked out at every term.
fn form_by_terms(
    hm: &[Ivl],
    lanes: usize,
    e: usize,
    (p, q): (usize, usize),
    (hu, hv): (f64, f64),
) -> Option<Bounded> {
    let at = |i: usize, j: usize| hm.get((i * (q + 1) + j) * lanes + e).copied().unwrap_or(IZ);
    let scale = |h: f64, n: usize| -> Vec<Ivl> {
        // h^i / i!, i <= n.
        let mut out = Vec::with_capacity(n + 1);
        let mut x = Ivl::from(1.0);
        for i in 0..=n {
            if i > 0 {
                x = x * Ivl::from(h) / Ivl::from(i as f64);
            }
            out.push(x);
        }
        out
    };
    let (su, sv) = (scale(hu, p), scale(hv, q));
    let mut rows = vec![IZ; (p + 1) * (q + 1)];
    for j in 0..=q {
        for k in 0..=p {
            let mut b = IZ;
            for i in 0..=k {
                let f = Ivl::from(binomial(k, i)) / Ivl::from(binomial(p, i));
                b = b + f * su.get(i).copied().unwrap_or(IZ) * at(i, j);
            }
            *rows.get_mut(k * (q + 1) + j)? = b;
        }
    }
    let mut mids = Vec::with_capacity((p + 1) * (q + 1));
    let mut err = 0.0_f64;
    for k in 0..=p {
        for l in 0..=q {
            let mut b = IZ;
            for j in 0..=l {
                let f = Ivl::from(binomial(l, j)) / Ivl::from(binomial(q, j));
                b = b + f
                    * sv.get(j).copied().unwrap_or(IZ)
                    * rows.get(k * (q + 1) + j).copied()?;
            }
            if !b.is_finite() {
                return None;
            }
            let m = b.mid();
            err = err.max(round_up(b.hi - m)).max(round_up(m - b.lo));
            mids.push(m);
        }
    }
    let f = Bernstein2::new(p, q, mids).ok()?;
    Some(Bounded { f, err })
}

/// [`partials`] with a copy of the forms at every step.
fn partials_by_copies<const D: usize, const N: usize>(
    coords: &[Bounded],
    weight: Option<&Bounded>,
    (hu, hv): (f64, f64),
) -> Option<SurfaceJet<[Ivl; D], N>> {
    let idx = |a: usize, b: usize| a * (N + 1) + b;
    let mut ps: Vec<Option<Vec<Bounded>>> = vec![None; (N + 1) * (N + 1)];
    *ps.get_mut(0)? = Some(coords.to_vec());
    let step = |prev: &[Bounded], along_u: bool, k: usize| -> Option<Vec<Bounded>> {
        let d = |x: &Bounded| if along_u { x.deriv_u() } else { x.deriv_v() };
        match weight {
            None => Some(prev.iter().map(d).collect()),
            Some(w) => {
                let dw = d(w);
                prev.iter()
                    .map(|x| {
                        let a = d(x).mul(w).ok()?;
                        let b = dw.mul(x).ok()?.scale(k as f64);
                        a.sub(&b).ok()
                    })
                    .collect()
            }
        }
    };
    for a in 0..=N {
        if a > 0 {
            let prev = ps.get(idx(a - 1, 0))?.clone()?;
            *ps.get_mut(idx(a, 0))? = Some(step(&prev, true, a)?);
        }
        for b in 1..=N - a {
            let prev = ps.get(idx(a, b - 1))?.clone()?;
            *ps.get_mut(idx(a, b))? = Some(step(&prev, false, a + b)?);
        }
    }
    let powers: Vec<Bounded> = match weight {
        None => Vec::new(),
        Some(w) => {
            let mut out = vec![w.clone()];
            for _ in 1..=N {
                out.push(out.last()?.mul(w).ok()?);
            }
            out
        }
    };
    let mut out: SurfaceJet<[Ivl; D], N> = SurfaceJet::from_fn(|_, _| [IZ; D]);
    for a in 0..=N {
        for b in 0..=N - a {
            let pab = ps.get(idx(a, b))?.as_ref()?;
            let mut back = Ivl::from(1.0);
            for _ in 0..a {
                back = back / Ivl::from(hu);
            }
            for _ in 0..b {
                back = back / Ivl::from(hv);
            }
            let mut entry = [IZ; D];
            for (slot, x) in entry.iter_mut().zip(pab) {
                let range = match powers.get(a + b) {
                    None => coefficient_hull(x)?,
                    Some(wk) => {
                        let raised = if a + b > 0 {
                            let ones = Bernstein2::new(a, b, vec![1.0; (a + 1) * (b + 1)]).ok()?;
                            x.mul(&Bounded::exact(ones)).ok()?
                        } else {
                            x.clone()
                        };
                        ratio_hull(&raised, wk)?
                    }
                };
                *slot = range * back;
                if !slot.is_finite() {
                    return None;
                }
            }
            *out.get_mut(a, b)? = entry;
        }
    }
    Some(out)
}

/// [`NurbsSurface::bernstein_partials_by`] on [`form_by_terms`] and [`partials_by_copies`].
fn jet_by_terms<const N: usize>(
    s: &NurbsSurface<3>,
    span: [usize; 2],
    [u, v]: [Ivl; 2],
    m: Option<&[[f64; 3]; 3]>,
) -> Option<SurfaceJet<[Ivl; 3], N>> {
    let (hu, hv) = (round_up(u.hi - u.lo), round_up(v.hi - v.lo));
    if !(hu > 0.0 && hv > 0.0 && hu.is_finite() && hv.is_finite()) {
        return None;
    }
    let (p, q) = (s.degree(ParamAxis::U), s.degree(ParamAxis::V));
    let lay = Layout::new(p, q, 3);
    let (mut bases, mut hm) = (vec![IZ; lay.bases()], vec![IZ; lay.hm]);
    s.homogeneous::<N>(
        span,
        [u.lo, v.lo],
        [false, false],
        About::Origin,
        lay,
        &mut bases,
        &mut hm,
        true,
    );
    let forms: Vec<Bounded> = (0..if s.weights().is_some() { 4 } else { 3 })
        .map(|e| form_by_terms(&hm, 4, e, (p, q), (hu, hv)))
        .collect::<Option<_>>()?;
    let (coords, weight) = forms.split_at(3);
    let Some(m) = m else {
        return partials_by_copies(coords, weight.first(), (hu, hv));
    };
    let mapped = m
        .iter()
        .map(|row| {
            let mut terms = row.iter().zip(coords);
            let (&x, first) = terms.next()?;
            terms.try_fold(first.scale(x), |acc, (&x, c)| acc.plus_scaled(c, x).ok())
        })
        .collect::<Option<Vec<Bounded>>>()?;
    partials_by_copies(&mapped, weight.first(), (hu, hv))
}

/// Every bit of a form.
fn form_bits(x: &Bounded) -> Vec<u64> {
    let (p, q) = x.f.degrees();
    let mut out = vec![p as u64, q as u64, x.err.to_bits()];
    out.extend(x.f.coefficients().iter().map(|c| c.to_bits()));
    out
}

/// Every bit of every partial, `a + b <= N`.
fn jet_bits<const N: usize>(j: &SurfaceJet<[Ivl; 3], N>) -> Vec<u64> {
    let mut out = Vec::new();
    for a in 0..=N {
        for b in 0..=N - a {
            for x in j.get(a, b).unwrap() {
                out.extend([x.lo.to_bits(), x.hi.to_bits()]);
            }
        }
    }
    out
}

/// What the homogeneous partials at a corner are made of.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Made {
    Ordinary,
    /// Zeros of both signs, alone and as an interval's ends, among ordinary ones.
    Zeros,
    /// Below the normal range, or near it.
    Tiny,
    /// Near the largest double: a sum may pass it.
    Huge,
    /// Ordinary ones and one that is no number, has no end, or is the whole line.
    Broken,
}

fn corner(made: Made, n: usize, rng: &mut Rng) -> Vec<Ivl> {
    let mut out: Vec<Ivl> = (0..n)
        .map(|_| {
            let (x, wide) = (
                5.0 * rng.next_signed_unit(),
                rng.next_u64().is_multiple_of(2),
            );
            let y = if wide { x + 1e-3 * rng.next_f64() } else { x };
            match (made, rng.next_u64() % 6) {
                (Made::Zeros, 0) => Ivl::from(0.0),
                (Made::Zeros, 1) => Ivl::from(-0.0),
                (Made::Zeros, 2) => Ivl::new(-0.0, 0.0),
                (Made::Zeros, 3) => Ivl::new(-0.0, x.abs()),
                (Made::Zeros, 4) => Ivl::new(-x.abs(), 0.0),
                (Made::Tiny, 0) => Ivl::new(x * 1e-310, y * 1e-310),
                (Made::Tiny, _) => Ivl::new(x * 1e-300, y * 1e-300),
                (Made::Huge, 0) => Ivl::new(x * 3e307, y * 3e307),
                (Made::Huge, _) => Ivl::new(x * 1e300, y * 1e300),
                _ => Ivl::new(x, y),
            }
        })
        .collect();
    if made == Made::Broken {
        let bad = [
            Ivl::from(f64::NAN),
            Ivl::from(f64::INFINITY),
            Ivl::new(f64::NEG_INFINITY, 0.0),
            Ivl::whole(),
        ];
        out[rng.next_u64() as usize % n] = bad[rng.next_u64() as usize % bad.len()];
    }
    out
}

/// A lane's form is the same bits with the factors worked out once, whatever the sums' room held
/// before, and refused for the same lanes.
#[test]
fn a_form_from_factors_worked_out_once_is_the_same_bits() {
    let degrees = [
        (1, 1),
        (1, 4),
        (2, 2),
        (3, 3),
        (5, 2),
        (9, 10),
        (31, 1),
        (31, 31),
    ];
    let steps = [
        (1.0, 1.0),
        (0.352, 0.1),
        (1e-12, 3.0),
        (1e-200, 7.0),
        (f64::from_bits(1), 1e150),
        (1e300, 1e-300),
    ];
    let mut rng = Rng::new(0x5eed_0402);
    for made in [
        Made::Ordinary,
        Made::Zeros,
        Made::Tiny,
        Made::Huge,
        Made::Broken,
    ] {
        let mut seen = [0_usize; 2];
        for (p, q) in degrees {
            for (hu, hv) in steps {
                let hm = corner(made, (p + 1) * (q + 1) * 4, &mut rng);
                let (fu, fv) = (power_factors(hu, p), power_factors(hv, q));
                let mut rows = vec![Ivl::from(f64::NAN); (p + 1) * (q + 1)];
                for e in 0..4 {
                    let now = power_to_bernstein(&hm, 4, e, (p, q), [&fu, &fv], &mut rows);
                    let want = form_by_terms(&hm, 4, e, (p, q), (hu, hv));
                    assert_eq!(
                        now.as_ref().map(form_bits),
                        want.as_ref().map(form_bits),
                        "{made:?}, degrees {p} {q}, steps {hu:e} {hv:e}, lane {e}"
                    );
                    seen[usize::from(now.is_none())] += 1;
                }
            }
        }
        assert!(seen[0] > 0, "{made:?}: every form refused");
        if matches!(made, Made::Huge | Made::Broken) {
            assert!(seen[1] > 0, "{made:?}: no form refused");
        }
    }
}

/// The weights of a net.
#[derive(Debug, Clone, Copy)]
enum Weights {
    Polynomial,
    Even,
    /// The first a hair above 0, so that over a box at that corner they are not proved positive.
    OneSmall,
}

/// A net of degrees `(p, q)` over the unit square with one knot inside each way, its points
/// within `size` of the origin, some of their coordinates a zero of either sign.
fn net((p, q): (usize, usize), size: f64, weights: Weights, rng: &mut Rng) -> NurbsSurface<3> {
    let knots = |n: usize| {
        let mut k = vec![0.0; n + 1];
        k.push(0.4);
        k.extend(vec![1.0; n + 1]);
        KnotVector::new(n, k).unwrap()
    };
    let (rows, cols) = (p + 2, q + 2);
    let points = (0..rows * cols)
        .map(|_| {
            core::array::from_fn(|_| match rng.next_u64() % 8 {
                0 => 0.0,
                1 => -0.0,
                _ => size * rng.next_signed_unit(),
            })
        })
        .collect();
    let mut w: Vec<f64> = (0..rows * cols).map(|_| 0.5 + rng.next_f64()).collect();
    if matches!(weights, Weights::OneSmall) {
        w[0] = 1e-18;
    }
    let w = (!matches!(weights, Weights::Polynomial)).then(|| Net::new(rows, cols, w).unwrap());
    NurbsSurface::new(knots(p), knots(q), Net::new(rows, cols, points).unwrap(), w).unwrap()
}

/// Every partial to order `N` of `s` over `uv`, as it is and mapped, against
/// [`jet_by_terms`]; how many were served and how many refused are added to `seen`.
fn same_jets<const N: usize>(
    s: &NurbsSurface<3>,
    span: [usize; 2],
    uv: [Ivl; 2],
    seen: &mut [usize; 2],
) {
    let maps = [
        None,
        Some([[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]),
        Some([[0.6, -0.8, -0.0], [0.48, 0.36, 0.8], [-0.64, -0.48, 0.6]]),
        Some([[1e200, 0.0, 0.0], [0.0, 1e-200, 0.0], [0.0, 0.0, -1.0]]),
    ];
    for m in &maps {
        let now = match m {
            None => s.bernstein_partials::<N>(span, uv),
            Some(m) => s.partials_over_piece_mapped::<N>(span, uv, m),
        };
        let want = jet_by_terms::<N>(s, span, uv, m.as_ref());
        assert_eq!(
            now.as_ref().map(jet_bits),
            want.as_ref().map(jet_bits),
            "order {N}, span {span:?}, {uv:?}, {m:?}, {s:?}"
        );
        seen[usize::from(now.is_none())] += 1;
    }
}

/// The partials are the same bits without the copies, and refused over the same boxes: nets with
/// weights and without, near 0 and near the largest double, over a whole piece, a part, a sliver,
/// and a box of no width.
#[test]
fn partials_without_copies_are_the_same_bits() {
    let mut rng = Rng::new(0x5eed_1402);
    for weights in [Weights::Polynomial, Weights::Even, Weights::OneSmall] {
        for size in [5.0, 1e-300, 1e150, 1e300] {
            let mut seen = [0, 0];
            for (p, q) in [(1, 1), (1, 3), (2, 2), (3, 3), (4, 2)] {
                let s = net((p, q), size, weights, &mut rng);
                let first = Ivl::new(0.0, 0.4);
                let boxes = [
                    ([p, q], [first, first]),
                    ([p, q + 1], [Ivl::new(0.0, 0.1), Ivl::new(0.5, 0.9)]),
                    ([p + 1, q], [Ivl::new(0.7, 0.7 + 1e-12), first]),
                    ([p, q], [Ivl::new(0.0, 1e-300), Ivl::new(0.1, 0.2)]),
                    ([p, q], [Ivl::from(0.2), first]),
                ];
                for (span, uv) in boxes {
                    same_jets::<0>(&s, span, uv, &mut seen);
                    same_jets::<1>(&s, span, uv, &mut seen);
                    same_jets::<2>(&s, span, uv, &mut seen);
                }
            }
            assert!(
                seen[0] > 0 && seen[1] > 0,
                "{weights:?}, {size:e}: {seen:?}"
            );
        }
    }
}

/// So are those of the highest degrees, and of an order that takes the weight's power past the
/// degrees a form may have: refused.
#[test]
fn partials_of_high_degrees_without_copies_are_the_same_bits() {
    let mut rng = Rng::new(0x5eed_2402);
    let part = [Ivl::new(0.1, 0.3), Ivl::new(0.0, 0.4)];
    for weights in [Weights::Polynomial, Weights::Even] {
        let mut seen = [0, 0];
        let s = net((31, 31), 5.0, weights, &mut rng);
        same_jets::<1>(&s, [31, 31], part, &mut seen);
        let s = net((31, 1), 5.0, weights, &mut rng);
        same_jets::<2>(&s, [31, 1], part, &mut seen);
        assert!(seen[0] > 0, "{weights:?}: {seen:?}");
        let mut past = [0, 0];
        same_jets::<4>(&s, [31, 1], part, &mut past);
        if matches!(weights, Weights::Even) {
            assert_eq!(past[0], 0, "{past:?}");
        }
    }
}
