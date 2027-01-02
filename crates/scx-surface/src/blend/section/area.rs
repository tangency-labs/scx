// Written for solidcorex. Apache-2.0.
//! The equal-area weight: the root `w` of `I(w) = T(u)`, with `I` the exact integral of
//! [`area_integrand`] over `[0, 1]` and `T` the circle's [`target`] at the half angle `u`
//! between the ball's radii (61 §4.4; research 80 §2.5).
//!
//! # The integral, certified
//!
//! The integrand is a rational function of `t`, analytic on `[0, 1]`: its poles are the
//! roots of `1 - w + w t` and `1 - w t` (real, off `[0, 1]` by [`pole_gap`]) and of
//! `(1 - t)^(n+1) + t^(n+1)` (complex, `0.16` or more off the line). [`certified`] cuts
//! `[0, 1]` into halved panels and sums Gauss-Legendre's 8-point rule on each in [`Ivl`],
//! with the rule's nodes and weights as pairs of doubles within `1e-28` and `1e-26` of the exact ones
//! (a test checks each by a sign change of `P_8` and the weight formula), and the terms'
//! ends summed with their rounding errors kept. The rule's error on a
//! panel is at most `(64/15) M rho^-16 / (rho^2 - 1)` times the panel's half width, where
//! `M` bounds `|f|` on the panel's Bernstein ellipse of parameter `rho` (Trefethen, "Is
//! Gauss quadrature better than Clenshaw-Curtis?", SIAM Review 2008, Theorem 4.5); `M`
//! comes from one evaluation of the integrand's numerator and denominator over a complex
//! box holding the ellipse ([`CBox`]). A panel whose box meets a pole, or whose bound is
//! above its share of the tolerance for every `rho` tried, is halved. The sum, with each
//! panel's bound added as `[-e, e]`, encloses `I(w)`.
//!
//! # The seed
//!
//! Newton's iterates need no bound, only a good value, so they take [`seed`]: the same
//! rule in `f64` on panels graded towards the real poles, each panel at most half its
//! distance to them, with `I'` from a series in `w`. A seed's error only costs the proof a
//! wider bracket; it never reaches the answer.
//!
//! The pin sums the integrand by Simpson's rule on 2048 intervals and solves the sum by
//! bisection: its weight is the root of the sum, not of the integral. Here the root is of
//! the integral itself (truth over pin), so a weight may differ from the pin's in its last
//! digits (the tests bound by how much).
//!
//! # The solve
//!
//! `I` falls strictly as `w` rises, and is continuous for `w < 1` (no pole reaches
//! `[0, 1]`). The fall is proved, not sampled (research 80, "BL3 as built"): with
//! `v = 1 - w > 0`, `p = t u` in `[0, 1/4]` and `q = v + (1 - v)^2 p`, the integrand is
//! `p^(n+1) / D^2` times `g = v^2 ((n+2) q + p (1 - v^2)) / q^2`, and
//! `dg/dv = v P / q^3` with `P` a cubic in `v` whose coefficients are all `>= 0` for
//! `p <= 1/4` (the `v^2` one strictly, its discriminant in `p` being `8 (n+2) (1-n) < 0`).
//! So the integrand falls in `w` at every point, `I' < 0`, and a root is unique. A
//! bracket `[lo, hi]` with `I(lo) > T > I(hi)` is grown below `-1` as the pin's, and
//! Newton's steps on the seed stay inside it (a step out bisects). The last iterate `w` is
//! proved by two certified integrals: `I(w - d) > T > I(w + d)` puts the root in
//! `[w - d, w + d]` (`d` is a few times the enclosure's width over the seed's slope; each
//! failure widens it four times), and the weight is `w` with that enclosure (R16). There
//! is no table: a weight is solved afresh per (order, half angle), and the caller's
//! [`super::SectionMemo`] keeps the answers of one call, a hit the same bits as a fresh
//! solve (R15).

// `!(x > 0.0)` is the test that refutes a NaN too.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use core::ops::{Add, Mul, Sub};

use scx_num::eft::two_sum;
use scx_num::interval::Ivl;
use scx_num::ring::Ring;

use super::absorbed::Absorbed;
use super::tay::{Tay, area_integrand, area_parts, target_over};

/// The rule's error allowed, relative to the target, spread over `[0, 1]` by width.
const RELATIVE_TOLERANCE: f64 = 1.0e-14;
/// About how wide, relative to itself, the interval arithmetic leaves the integrand's
/// values (some forty operations, each rounded out): about `2e-14`.
const EVALUATION_WIDTH: f64 = 3.0e-14;
/// The panels a certified integral starts as.
const START_PANELS: u32 = 8;
/// The panels the series' integral starts as: its coefficients are smooth, and the ellipse
/// bound on a wide panel is what splits it.
const SERIES_START_PANELS: u32 = 16;
/// The most panels one integral may take (certified or seed).
const MAX_PANELS: usize = 4096;
/// The narrowest panel a certified integral halves.
const NARROWEST_PANEL: f64 = 1.0e-9;
/// The widest seed panel.
const WIDEST_PANEL: f64 = 1.0 / 16.0;
/// The ellipse parameters tried on a panel, widest first (powers of two, so exact).
const RHOS: [f64; 4] = [32.0, 16.0, 8.0, 4.0];
/// Gauss-Legendre's 8-point rule on `[-1, 1]`: its positive nodes, each as the unevaluated
/// sum of two doubles.
pub(crate) const GAUSS_NODES: [(f64, f64); 4] = [
    (0.183_434_642_495_649_8, -2.896_768_206_985_904_6e-18),
    (0.525_532_409_916_329, -4.999_907_577_775_897e-18),
    (0.796_666_477_413_626_7, 1.162_571_982_974_972_4e-17),
    (0.960_289_856_497_536_3, -5.548_850_679_084_28e-17),
];
/// The weights of [`GAUSS_NODES`], as they are.
pub(crate) const GAUSS_WEIGHTS: [(f64, f64); 4] = [
    (0.362_683_783_378_362, -7.247_673_235_210_18e-18),
    (0.313_706_645_877_887_27, 1.826_860_043_779_111e-17),
    (0.222_381_034_453_374_48, -1.150_730_142_922_728_3e-17),
    (0.101_228_536_290_376_26, 4.863_742_266_463_526e-19),
];
/// How far a node of the rule may lie from the exact one (the tests prove each inside).
pub(crate) const NODE_SLACK: f64 = 1.0e-28;
/// How far a weight of the rule may lie from the exact one (the tests prove each inside).
pub(crate) const WEIGHT_SLACK: f64 = 1.0e-26;
/// The bracket is not grown below this (the pin's limit).
const LOWEST: f64 = -1000.0;
/// The top of the bracket: `I` vanishes as `w` rises to 1.
const HIGHEST: f64 = 1.0 - 1.0e-9;
/// Newton's steps at most.
const NEWTON_STEPS: usize = 100;
/// The proof's widenings of its bracket at most.
const PROOF_TRIES: usize = 6;

/// An interval holding the exact node or weight the pair `(hi, lo)` stands for.
fn rule_interval((hi, lo): (f64, f64), slack: f64) -> Ivl {
    Ivl::from(hi) + Ivl::from(lo) + Ivl::new(-slack, slack)
}

/// A sum of doubles kept with its rounding errors: `s` plus every error `two_sum` gave,
/// enclosed in `e`, is the exact sum.
struct Sum {
    s: f64,
    e: Ivl,
}

impl Sum {
    fn new() -> Self {
        Self {
            s: 0.0,
            e: Ivl::from(0.0),
        }
    }
    fn add(&mut self, x: f64) {
        let (s, r) = two_sum(self.s, x);
        self.s = s;
        self.e = self.e + Ivl::from(r);
    }
    fn get(&self) -> Ivl {
        Ivl::from(self.s) + self.e
    }
}

/// A box of complex numbers, `re + i im` for every `re` and `im` in the two intervals:
/// the integrand's parts evaluated on one bound them over the box.
#[derive(Debug, Clone, Copy)]
pub(crate) struct CBox {
    re: Ivl,
    im: Ivl,
}

impl CBox {
    /// The real interval `x`.
    fn real(x: f64) -> Self {
        Self {
            re: Ivl::from(x),
            im: Ivl::from(0.0),
        }
    }

    /// A bound under `|z|` over the box: its distance from 0 is at least the larger of
    /// the parts' least magnitudes.
    fn least(self) -> f64 {
        self.re.mig().max(self.im.mig())
    }

    /// A bound over `|z|` over the box, rounded up.
    fn most(self) -> f64 {
        (Ivl::from(self.re.mag()) + Ivl::from(self.im.mag())).hi
    }
}

impl Add for CBox {
    type Output = Self;
    fn add(self, b: Self) -> Self {
        Self {
            re: self.re + b.re,
            im: self.im + b.im,
        }
    }
}

impl Sub for CBox {
    type Output = Self;
    fn sub(self, b: Self) -> Self {
        Self {
            re: self.re - b.re,
            im: self.im - b.im,
        }
    }
}

impl Mul for CBox {
    type Output = Self;
    fn mul(self, b: Self) -> Self {
        Self {
            re: self.re * b.re - self.im * b.im,
            im: self.re * b.im + self.im * b.re,
        }
    }
}

/// The bound on the rule's error on the panel about `mid` of half width `half` (module
/// docs), for the first of [`RHOS`] whose ellipse misses the poles and whose bound is at
/// most `budget`; `None` when none is.
fn rule_error(n: usize, w: f64, mid: f64, half: f64, budget: f64) -> Option<f64> {
    let one = Ivl::from(1.0);
    let h = Ivl::from(half);
    for rho in RHOS {
        let r = Ivl::from(rho);
        // the ellipse's semi-axes, (rho + 1/rho)/2 and (rho - 1/rho)/2 of the half width
        let along = ((r + one / r) * Ivl::from(0.5) * h).hi;
        let across = ((r - one / r) * Ivl::from(0.5) * h).hi;
        let t = CBox {
            re: Ivl::from(mid) + Ivl::new(-along, along),
            im: Ivl::new(-across, across),
        };
        let u = CBox::real(1.0) - t;
        let (num, den) = area_parts(n, t, u, CBox::real(w), CBox::real);
        let near = den.least();
        if near <= 0.0 || !near.is_finite() {
            continue;
        }
        let big_m = Ivl::from(num.most()) / (Ivl::from(near) * Ivl::from(near));
        let r2 = r * r;
        let r4 = r2 * r2;
        let r8 = r4 * r4;
        let r16 = r8 * r8;
        let bound = Ivl::from(64.0) / Ivl::from(15.0) * big_m * h / ((r2 - one) * r16);
        if bound.hi.is_finite() && bound.hi <= budget {
            return Some(bound.hi);
        }
    }
    None
}

/// The integral of the order-`n` integrand over `[0, 1]` at `w`, enclosed to an absolute
/// tolerance of about `tol` (module docs), and the panels it took; `None` where a pole is on
/// `[0, 1]`, past [`MAX_PANELS`], or where a value is not finite.
pub(crate) fn certified(n: usize, w: f64, tol: f64) -> Option<(Ivl, usize)> {
    pole_gap(w)?;
    let rule: [(Ivl, Ivl); 4] =
        core::array::from_fn(|i| match (GAUSS_NODES.get(i), GAUSS_WEIGHTS.get(i)) {
            (Some(&x), Some(&g)) => (rule_interval(x, NODE_SLACK), rule_interval(g, WEIGHT_SLACK)),
            _ => (Ivl::whole(), Ivl::whole()),
        });
    let wi = Ivl::from(w);
    // the lower and upper ends of every term, summed apart (the sum's own roundings would
    // otherwise widen it by an ulp of the sum per term)
    let (mut low, mut high) = (Sum::new(), Sum::new());
    let mut panels = 0_usize;
    let k = f64::from(START_PANELS);
    let mut todo: Vec<(f64, f64)> = (0..START_PANELS)
        .rev()
        .map(|i| (f64::from(i) / k, f64::from(i + 1) / k))
        .collect();
    while let Some((a, b)) = todo.pop() {
        panels += 1;
        if panels > MAX_PANELS {
            return None;
        }
        // the panels are dyadic, so their middles and half widths are exact
        let (mid, half) = (0.5 * (a + b), 0.5 * (b - a));
        let Some(e) = rule_error(n, w, mid, half, tol * (b - a)) else {
            if b - a < NARROWEST_PANEL {
                return None;
            }
            todo.push((mid, b));
            todo.push((a, mid));
            continue;
        };
        // t and 1 - t apart, each from its exact end (1 - mid is dyadic too)
        let (m, rest, h) = (Ivl::from(mid), Ivl::from(1.0 - mid), Ivl::from(half));
        low.add(-e);
        high.add(e);
        for (x, g) in rule {
            let hx = h * x;
            for (t, u) in [(m - hx, rest + hx), (m + hx, rest - hx)] {
                let (num, den) = area_parts(n, t, u, wi, Ivl::from);
                let term = g * h * (num / (den * den));
                if !term.is_finite() {
                    return None;
                }
                low.add(term.lo);
                high.add(term.hi);
            }
        }
    }
    let sum = Ivl::new(low.get().lo, high.get().hi);
    sum.is_finite().then_some((sum, panels))
}

/// The Taylor coefficients `I^(m)(w) / m!` for `m < K`, enclosing them for every `w` of `w0`,
/// with the absolute error of each coefficient's rule about `tol` per unit width; `None`
/// where a pole is within reach of the disc the bound is taken on, past [`MAX_PANELS`], or
/// where a value is not finite.
///
/// The rule is `certified`'s (Gauss-Legendre, 8 points, on dyadic panels) applied to the
/// coefficient functions `c_m(t) = g_m(t)`, the coefficients of the integrand's series in
/// `w` about `w0`, found at the nodes by the series ring. The rule's error for `c_m` is the
/// same ellipse bound with `M` over the ellipse and, in `w`, over the disc of radius `rho`
/// about `w0`: Cauchy gives `|c_m| <= M / rho^m`, and for `rho <= 1` and `m < K` that is at
/// most `M / rho^(K-1)`.
pub(crate) fn derivatives<const K: usize>(n: usize, w0: Ivl, tol: f64) -> Option<Tay<Ivl, K>> {
    let gap = pole_gap(w0.lo)?.min(pole_gap(w0.hi)?);
    // the disc stays a quarter of the way to the nearest pole, and inside the unit disc
    let rho = (0.25 * gap).min(0.5);
    if !(rho > 0.0) {
        return None;
    }
    // a power of two at or below, so exact
    let rho = f64::from_bits(rho.to_bits() & 0xFFF0_0000_0000_0000);
    let rho_k = (0..K - 1).fold(Ivl::from(1.0), |p, _| p * Ivl::from(rho));
    let disc = Ivl::new(-rho, rho);
    let wbox = CBox {
        re: w0 + disc,
        im: disc,
    };
    let rule: [(Ivl, Ivl); 4] =
        core::array::from_fn(|i| match (GAUSS_NODES.get(i), GAUSS_WEIGHTS.get(i)) {
            (Some(&x), Some(&g)) => (rule_interval(x, NODE_SLACK), rule_interval(g, WEIGHT_SLACK)),
            _ => (Ivl::whole(), Ivl::whole()),
        });
    let mut low: [Sum; K] = core::array::from_fn(|_| Sum::new());
    let mut high: [Sum; K] = core::array::from_fn(|_| Sum::new());
    let mut panels = 0_usize;
    let k0 = f64::from(SERIES_START_PANELS);
    let mut todo: Vec<(f64, f64)> = (0..SERIES_START_PANELS)
        .rev()
        .map(|i| (f64::from(i) / k0, f64::from(i + 1) / k0))
        .collect();
    while let Some((a, b)) = todo.pop() {
        panels += 1;
        if panels > MAX_PANELS {
            return None;
        }
        let (mid, half) = (0.5 * (a + b), 0.5 * (b - a));
        let Some(e) = series_rule_error(n, wbox, rho_k, mid, half, tol * (b - a)) else {
            if b - a < NARROWEST_PANEL {
                return None;
            }
            todo.push((mid, b));
            todo.push((a, mid));
            continue;
        };
        let (m, rest, h) = (Ivl::from(mid), Ivl::from(1.0 - mid), Ivl::from(half));
        for (lo, hi) in low.iter_mut().zip(high.iter_mut()) {
            lo.add(-e);
            hi.add(e);
        }
        for (x, g) in rule {
            let hx = h * x;
            for (t, u) in [(m - hx, rest + hx), (m + hx, rest - hx)] {
                let quick: [Option<Ivl>; K] =
                    in_series(n, [t, u, w0], Absorbed::Value).map(Absorbed::known);
                let f: [Ivl; K] = if quick.iter().all(Option::is_some) {
                    quick.map(Option::unwrap_or_default)
                } else {
                    in_series(n, [t, u, w0], |x| x)
                };
                for ((lo, hi), f) in low.iter_mut().zip(high.iter_mut()).zip(f) {
                    let term = g * h * f;
                    if !term.is_finite() {
                        return None;
                    }
                    lo.add(term.lo);
                    hi.add(term.hi);
                }
            }
        }
    }
    let mut out = Tay::<Ivl, K>::zero();
    for (k, (lo, hi)) in low.iter().zip(&high).enumerate() {
        let v = Ivl::new(lo.get().lo, hi.get().hi);
        if !v.is_finite() {
            return None;
        }
        out.set(k, v);
    }
    Some(out)
}

/// The integrand at `t`, `u = 1 - t` and `w0 + w` as a series in `w`, in the ring `S` that `of`
/// takes an interval into.
fn in_series<S: Ring, const K: usize>(
    n: usize,
    [t, u, w0]: [Ivl; 3],
    of: impl Fn(Ivl) -> S,
) -> [S; K] {
    let (num, den) = area_parts(
        n,
        Tay::<S, K>::constant(of(t)),
        Tay::constant(of(u)),
        Tay::of_terms(of(w0), S::lift(1.0)),
        <Tay<S, K> as Ring>::lift,
    );
    (num / (den * den)).c
}

/// [`rule_error`] for the series coefficients of [`derivatives`]: the integrand's bound on
/// the ellipse about `mid` with `w` over `wbox` (the disc about `w0`), over `rho^(K-1)`.
fn series_rule_error(
    n: usize,
    wbox: CBox,
    rho_k: Ivl,
    mid: f64,
    half: f64,
    budget: f64,
) -> Option<f64> {
    let one = Ivl::from(1.0);
    let h = Ivl::from(half);
    for rho in RHOS {
        let r = Ivl::from(rho);
        let along = ((r + one / r) * Ivl::from(0.5) * h).hi;
        let across = ((r - one / r) * Ivl::from(0.5) * h).hi;
        let t = CBox {
            re: Ivl::from(mid) + Ivl::new(-along, along),
            im: Ivl::new(-across, across),
        };
        let u = CBox::real(1.0) - t;
        let (num, den) = area_parts(n, t, u, wbox, CBox::real);
        let near = den.least();
        if near <= 0.0 || !near.is_finite() {
            continue;
        }
        let big_m = Ivl::from(num.most()) / (Ivl::from(near) * Ivl::from(near)) / rho_k;
        let r2 = r * r;
        let r4 = r2 * r2;
        let r8 = r4 * r4;
        let r16 = r8 * r8;
        let bound = Ivl::from(64.0) / Ivl::from(15.0) * big_m * h / ((r2 - one) * r16);
        if bound.hi.is_finite() && bound.hi <= budget {
            return Some(bound.hi);
        }
    }
    None
}

/// How far the real poles of the integrand at `w` lie off `[0, 1]`: the roots of
/// `1 - w t` and `1 - w + w t` are `1/w` and `1 - 1/w`. Infinite at `w = 0`, `None` when a
/// pole is on `[0, 1]` or `w` is not finite.
pub(crate) fn pole_gap(w: f64) -> Option<f64> {
    if !w.is_finite() {
        return None;
    }
    if w == 0.0 {
        return Some(f64::INFINITY);
    }
    let off = |r: f64| {
        if r < 0.0 {
            -r
        } else if r > 1.0 {
            r - 1.0
        } else {
            0.0
        }
    };
    let gap = off(1.0 / w).min(off(1.0 - 1.0 / w));
    (gap > 0.0).then_some(gap)
}

/// `I(w)` and `I'(w)` by the seed rule (module docs): a value for Newton, not a bound.
/// `None` when a pole is on `[0, 1]`, past [`MAX_PANELS`], or where a value is not finite.
pub(crate) fn seed(n: usize, w: f64) -> Option<(f64, f64)> {
    let gap = pole_gap(w)?;
    let wt = Tay::<f64, 2>::of_terms(w, 1.0);
    let mut sum = Tay::<f64, 2>::zero();
    let mut panels = 0_usize;
    // from each end to the middle, each panel at most half its distance to the poles
    for from_one in [false, true] {
        let mut a = 0.0_f64;
        while a < 0.5 {
            panels += 1;
            if panels > MAX_PANELS {
                return None;
            }
            let h = (0.5 * (a + gap)).min(WIDEST_PANEL).min(0.5 - a);
            let (mid, half) = (a + 0.5 * h, 0.5 * h);
            for (&(x, _), (g, _)) in GAUSS_NODES.iter().zip(GAUSS_WEIGHTS) {
                for s in [mid - half * x, mid + half * x] {
                    let t = if from_one { 1.0 - s } else { s };
                    let f = area_integrand(n, Tay::constant(t), wt);
                    sum = sum + f * Tay::constant(g * half);
                }
            }
            a += h;
        }
    }
    let (i, di) = (sum.at(0), sum.at(1));
    (i.is_finite() && di.is_finite()).then_some((i, di))
}

/// The equal-area weight of order `n` at half angle `u`: its value and the interval proved
/// to hold the exact root, with the seed and certified integrals it took.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Weight {
    pub(crate) w: f64,
    pub(crate) proved: Ivl,
    /// Seed integrals (each `I` and `I'`).
    pub(crate) seeds: usize,
    /// Certified integrals (the proof's).
    pub(crate) integrals: usize,
}

/// Why the equal-area weight is not given.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum WeightFailure {
    /// The half angle is not inside `(0, pi/2)`.
    NoWedge,
    /// No bracket above [`LOWEST`], an integral past its cells, or the proof failed.
    Undecided,
}

/// [`Weight`] of order `n` (2 to 4) at half angle `u` (module docs).
pub(crate) fn equal_area_weight(n: usize, u: f64) -> Result<Weight, WeightFailure> {
    equal_area_weight_over(n, Ivl::from(u))
}

/// [`equal_area_weight`] for every half angle of `u` at once: the proof's `target` is the
/// circle's integral enclosed over `u`, so `proved` holds the root at each of its points
/// (`I` falls strictly, so `I(lo) > T > I(hi)` at the ends puts each root between). A point
/// `u` is [`equal_area_weight`]; `w` is the root at the interval's middle target.
pub(crate) fn equal_area_weight_over(n: usize, u: Ivl) -> Result<Weight, WeightFailure> {
    if !(u.lo > 0.0 && u.hi < core::f64::consts::FRAC_PI_2) {
        return Err(WeightFailure::NoWedge);
    }
    let target = target_over(u);
    if !(target.lo.is_finite() && target.hi.is_finite() && target.lo > 0.0) {
        return Err(WeightFailure::Undecided);
    }
    let t = target.mid();
    let tol = RELATIVE_TOLERANCE * t;
    let mut seeds = 0_usize;
    // I - T and I' at w, by the seed rule
    let mut at = |w: f64| -> Result<(f64, f64), WeightFailure> {
        seeds += 1;
        let (i, di) = seed(n, w).ok_or(WeightFailure::Undecided)?;
        Ok((i - t, di))
    };
    // the bracket, grown below -1 as the pin's
    let (mut lo, mut hi) = (-1.0_f64, HIGHEST);
    let (mut flo, _) = at(lo)?;
    while flo < 0.0 {
        hi = lo;
        lo = 2.0 * lo - 1.0;
        if lo < LOWEST {
            return Err(WeightFailure::Undecided);
        }
        flo = at(lo)?.0;
    }
    // safeguarded Newton from the bracket's middle
    let mut w = 0.5 * (lo + hi);
    let mut settled = false;
    let mut slope_seen = f64::NAN;
    for _ in 0..NEWTON_STEPS {
        let (f, df) = at(w)?;
        slope_seen = df;
        if f == 0.0 {
            settled = true;
            break;
        }
        if f > 0.0 {
            lo = w;
        } else {
            hi = w;
        }
        let step = f / df;
        let mut next = w - step;
        let inside = next > lo && next < hi && step.is_finite();
        if !inside {
            next = 0.5 * (lo + hi);
        }
        let moved = (next - w).abs();
        w = next;
        if moved <= 4.0 * f64::EPSILON * w.abs().max(1.0e-300)
            || hi - lo <= 4.0 * f64::EPSILON * w.abs()
        {
            settled = true;
            break;
        }
    }
    if !settled {
        return Err(WeightFailure::Undecided);
    }
    // the proof: I(w - d) > T > I(w + d), with d a few times the enclosure's width (the
    // rule's error and the arithmetic's) over the seed's slope, wider each try
    let spread = 0.5 * (target.hi - target.lo);
    let mut d = (4.0 * (tol + EVALUATION_WIDTH * t + spread) / slope_seen.abs())
        .max(16.0 * f64::EPSILON * w.abs().max(f64::MIN_POSITIVE));
    let mut integrals = 0_usize;
    for _ in 0..PROOF_TRIES {
        if !d.is_finite() {
            break;
        }
        let (lo, hi) = (w - d, w + d);
        integrals += 1;
        let (below, _) = certified(n, lo, tol).ok_or(WeightFailure::Undecided)?;
        if (below - target).lo > 0.0 {
            integrals += 1;
            let (above, _) = certified(n, hi, tol).ok_or(WeightFailure::Undecided)?;
            if (above - target).hi < 0.0 {
                // I is continuous on [lo, hi] and crosses T there; it falls strictly (module
                // docs), so once
                return Ok(Weight {
                    w,
                    proved: Ivl::new(lo, hi),
                    seeds,
                    integrals,
                });
            }
        }
        d *= 4.0;
    }
    Err(WeightFailure::Undecided)
}
