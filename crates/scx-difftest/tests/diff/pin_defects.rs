// Written for solidcorex. Apache-2.0.
//! The inputs on which the pinned solidcore is known to be wrong, one [`PinDefect`] per test.
//! On those inputs the pin is not compared; scx's result must pass the entry's check against
//! the true value instead. Each entry gives what its check needs: the inputs, why the pin
//! differs there, and the truth. What a user sees, the figures and the history are in the
//! catalogue, `docs/12-solidcore-bugs.md`, under the entry's `bug:` slug.

use crate::harness::{Applies, PinDefect};
use scx_num::certified::Verdict;
use std::f64::consts::PI;

type M = [[f64; 4]; 4];

/// `Affine::is_regular` on a linear part whose largest entry is of `f64::MAX`'s scale
/// (its correctly rounded `log2` is 1024), at a positive finite `ratio`.
///
/// The pin scales the matrix by `f64::powi(2, -floor(log2(big)))`: `log2` of `f64::MAX` is
/// `1024 - 1.6e-16`, which rounds to 1024, and `powi(2, -1024)` computes `1 / 2^1024 =
/// 1 / inf = 0`. The scaled matrix is zero and the pin answers `Undecided`. scx reads the
/// exponent from the bits (1023) and scales by the subnormal `2^-1023`.
///
/// The true value, for the pool's matrices (the identity but one off-diagonal entry `x`,
/// `|x|` at least `2^1023`): the linear part's singular values are 1 and those of
/// `[[1, x], [0, 1]]`, whose product is 1 and the larger of which exceeds `|x|`. Its
/// conditioning is below `1 / x^2 <= 2^-2046`, under every positive double, so the true
/// answer is `No` at every positive `ratio`. The pin answers `Undecided`. scx answers `No`
/// from `ratio` 1e-160 up (156 inputs), and `Undecided`, which is sound, below: it proves
/// `No` from the rows' lengths with an absolute margin of 1e-320 on their squares, which
/// decides once `ratio^2 * 4` (the largest scaled row's square is about 4, the smallest
/// underflows) passes `2e-320`. Below 1e-160 what it measures is inside that margin, so
/// `Undecided` is the honest answer there, not a miss: the check accepts it only there, and
/// `Yes` nowhere. The pin's `Undecided` is the same answer below 1e-160, so no defect shows
/// there; the check still holds scx to it.
/// `bug:non-finite-input-answered`.
pub fn tr_is_regular() -> PinDefect<(M, f64), Verdict> {
    PinDefect {
        reason: "the pin's scale powi(2, -1024) is 0",
        applies: Applies::Inputs(|(t, ratio)| {
            let t = &crate::facade::affine_part(*t);
            let finite = t.iter().flatten().all(|x| x.is_finite());
            let big = linear(t).fold(0.0_f64, |b, v| b.max(v.abs()));
            finite && ratio.is_finite() && *ratio > 0.0 && scx_num::fmath::log2(big) == 1024.0
        }),
        check: |(t, ratio), v| {
            // the identity but one off-diagonal entry: the only shape with a true value here
            let off: Vec<(usize, usize)> = (0..3)
                .flat_map(|i| (0..3).map(move |j| (i, j)))
                .filter(|&(i, j)| t[i][j] != if i == j { 1.0 } else { 0.0 })
                .collect();
            match off.as_slice() {
                [(i, j)] if i != j => match v {
                    Verdict::No => Ok(()),
                    Verdict::Undecided if *ratio < 1e-160 => Ok(()),
                    _ => Err(format!("the true answer is No; scx says {v:?}")),
                },
                _ => Err("no true value known for this matrix: extend the check".to_owned()),
            }
        },
    }
}

/// `outer * inner` (the pin: `inner.concat(&outer)`) where the outer map's translation is not
/// finite.
///
/// The pin's `smgu_4x4Mult` sums all four products into each entry, so each entry of the
/// linear part takes `0 * outer translation`: NaN for a translation infinite or NaN. The linear
/// part of a composition is the product of the linear parts, which no translation enters; scx
/// sums only those three products. The true value is that product: the check computes each
/// entry from the inputs, in the pin's order without the fourth term, and the translation with
/// it, and asks for scx's entries to be those bits (NaN where the product itself is NaN).
/// `bug:non-finite-input-answered`.
pub fn tr_concat() -> PinDefect<(M, M), scx_num::math::Affine> {
    PinDefect {
        reason: "the pin's linear part takes 0 * a translation not finite",
        applies: Applies::Disagreeing,
        check: |(inner, outer), r| {
            let (a, b) = (
                crate::facade::affine_part(*inner),
                crate::facade::affine_part(*outer),
            );
            let got: M = (*r).into();
            for i in 0..4 {
                for j in 0..3 {
                    let mut want = a[i][0] * b[0][j] + a[i][1] * b[1][j] + a[i][2] * b[2][j];
                    if i == 3 {
                        want += b[3][j];
                    }
                    let g = got[i][j];
                    if !(g == want || (g.is_nan() && want.is_nan())) {
                        return Err(format!("entry [{i}][{j}] is {g}, the product's {want}"));
                    }
                }
            }
            Ok(())
        },
    }
}

/// `Affine::axis_lengths` where a finite axis image's sum of squares overflows, or is below
/// the normal range, where a square that underflowed counts: the pin's root is infinite, 0 or
/// short of digits. The truth is `hypot` twice, each within an ulp. An image not finite has a
/// length not finite on both sides. `bug:axis-lengths-leave-the-range`.
pub fn tr_row_lengths() -> PinDefect<(M,), [f64; 3]> {
    PinDefect {
        reason: "the pin's squares leave the range",
        applies: Applies::Inputs(|(t,)| {
            t.iter().take(3).any(|r| {
                let [x, y, z, _] = *r;
                let squares = x * x + y * y + z * z;
                let finite = [x, y, z].iter().all(|x| x.is_finite());
                finite
                    && [x, y, z] != [0.0; 3]
                    && (squares.is_infinite() || squares < f64::MIN_POSITIVE)
            })
        }),
        check: |(t,), lengths| {
            for (r, &got) in t.iter().zip(lengths) {
                let [x, y, z, _] = *r;
                let want = scx_num::fmath::hypot(scx_num::fmath::hypot(x, y), z);
                let good = if [x, y, z].iter().all(|x| x.is_finite()) {
                    got == want
                        || (want.is_finite()
                            && (got - want).abs() <= 4.0 * f64::EPSILON * want + 5e-324)
                } else {
                    !got.is_finite()
                };
                if !good {
                    return Err(format!("the length of {r:?} is {want:e}, not {got:e}"));
                }
            }
            Ok(())
        },
    }
}

/// `Affine::inverse`, by its definition: with the rows `a`, `b`, `c` of the linear part each
/// over its largest entry, the columns `b x c`, `c x a` and `a x b` over the determinant, each
/// over that entry again, and the translation carried back by them. `None` is right for an
/// entry not finite, no determinant, and where one of these numbers is not finite.
/// `bug:utilities-overflow-silently`.
pub fn tr_inverse() -> PinDefect<(M,), Option<scx_num::math::Affine>> {
    PinDefect {
        reason: "the pin's determinant, or its inverse, leaves the range of a double",
        applies: Applies::Disagreeing,
        check: |(t,), r| {
            let t = &crate::facade::affine_part(*t);
            let row = |i: usize| [t[i][0], t[i][1], t[i][2]];
            let sizes = [0, 1, 2].map(|i| biggest(&row(i)));
            let known = t.iter().all(|r| finite(r)) && sizes.iter().all(|s| *s > 0.0);
            let [a, b, c] = [0, 1, 2].map(|i| row(i).map(|x| x / sizes[i]));
            let cofactors = [cross3(b, c), cross3(c, a), cross3(a, b)];
            let det = dot3(a, cofactors[0]);
            // the inverse's columns, then for each `i` the products its translation sums
            let columns = [0, 1, 2].map(|j| cofactors[j].map(|x| x / det / sizes[j]));
            let shift = columns.map(|v| [0, 1, 2].map(|j| -t[3][j] * v[j]));
            let fits = columns.iter().chain(&shift).all(|v| finite(v));
            match r {
                None if !known || det.abs() < 1e-15 || !fits => Ok(()),
                None => Err(format!("the inverse has the columns {columns:?}")),
                Some(_) if !known => Err("an inverse of a map without one".to_owned()),
                // before the comparison: any finite answer is within an infinite tolerance
                Some(_) if !fits => Err(format!("an inverse past the range: {columns:?}")),
                Some(m) => {
                    let got: M = (*m).into();
                    for i in 0..3 {
                        for j in 0..3 {
                            let (g, want) = (got[i][j], columns[j][i]);
                            if past(g - want, 1e-12 * biggest(&columns[j])) {
                                return Err(format!("entry [{i}][{j}] is {g:e}, not {want:e}"));
                            }
                        }
                        let want: f64 = shift[i].iter().sum();
                        if past(got[3][i] - want, 1e-12 * biggest(&shift[i])) {
                            return Err(format!("shift {i} is {:e}, not {want:e}", got[3][i]));
                        }
                    }
                    Ok(())
                }
            }
        },
    }
}

/// The linear part's nine entries.
fn linear(t: &M) -> impl Iterator<Item = f64> + '_ {
    t.iter().take(3).flat_map(|r| r.iter().take(3).copied())
}

type P = [f64; 2];
type Circle = Option<([f64; 2], f64, f64)>;

/// `three_point_circle_2d(s, e, t)` where the pin's plain-`f64` evaluation is ill-conditioned:
/// the forward error bound of its every step ([`PinError`], each rounding a relative `2^-53`
/// plus an absolute `2^-1074`, through the pin's own formulas), on the centre, the radius or
/// the sweep, passes a quarter of `Tol::DEFAULT`, or a decision it takes (the area against
/// `1e-12`, the chord and the radius against `1e-9`, the long or short arc) is within its
/// bound of the other side, or a step overflows; and where the pin refuses by one of those
/// floors (scx refuses only points on one line or coincident, decided by `orient2d`, so a
/// triple a hair off a line has its huge, valid circle).
///
/// The pin computes `t - s` and `e - s` (exact to a rounding each), then the centre
/// `s + (perp numerators) / d` in `f64`: the numerators and `d` cancel when the points are
/// nearly on one line or of very different sizes (`1e20` beside unit or subnormal points),
/// with a condition number up to `1e30` on the pool. The radius is the distance from that
/// centre, and the sweep `2 asin(chord / 2r)` multiplies the radius's error by
/// `1 / sqrt(1 - q^2)` as `q` nears 1. Its squares of differences overflow from about
/// `1e154`, where the circle is finite and the pin answers `None`.
///
/// The true value is computed in the check, exactly in integers ([`scx_testkit::exact`]): the
/// area and the decisions exactly, the centre `t + N / (2 a x b)` and the radius
/// `|s - centre|` from exact numerators each rounded once (within `2^-51`; whether each is
/// finite decided exactly, against `2^1024 - 2^970`), and the sweep as
/// `atan2` of the exact cross and dot products of `s - centre` and `e - centre` with the long
/// or short arc by the exact side of the chord `t` and the centre are on: a different route
/// from scx's (the inscribed angle at `t`, in expansions with unbounded exponents). scx must
/// match it within `Tol::DEFAULT`, on every input.
///
/// `bug:small-arcs-lose-accuracy`.
pub fn three_point_circle_2d() -> PinDefect<(P, P, P), Circle> {
    PinDefect {
        reason: "the pin's f64 circumcentre and asin sweep are ill-conditioned here",
        applies: Applies::Inputs(|&(s, e, t)| pin_ill_conditioned(s, e, t)),
        check: |&(s, e, t), got| {
            let want = true_circle(s, e, t);
            let tol = crate::harness::Tol::DEFAULT;
            let agree = match (want, *got) {
                (None, None) => true,
                (Some((wc, wr, ws)), Some((gc, gr, gs))) => {
                    tol.floats_agree(wc[0], gc[0])
                        && tol.floats_agree(wc[1], gc[1])
                        && tol.floats_agree(wr, gr)
                        && tol.floats_agree(ws, gs)
                }
                _ => false,
            };
            if agree {
                Ok(())
            } else {
                Err(format!("true circle {want:?}, scx {got:?}"))
            }
        },
    }
}

/// A double the pin computed and a bound on its distance from the true value of the step.
#[derive(Clone, Copy, Debug)]
struct PinError {
    v: f64,
    e: f64,
}

/// `2^-53`, the relative rounding error, and `2^-1074`, the absolute one in the subnormals.
const U: f64 = 1.1102230246251565e-16;
const ETA: f64 = 4.9406564584124654e-324;

impl PinError {
    fn exact(v: f64) -> Self {
        PinError { v, e: 0.0 }
    }

    /// `v`, rounded once from a value within `e` of the truth.
    fn rounded(v: f64, e: f64) -> Self {
        let e = if v.is_finite() {
            e + U * v.abs() + ETA
        } else {
            f64::INFINITY
        };
        PinError { v, e }
    }

    fn add(self, o: Self) -> Self {
        Self::rounded(self.v + o.v, self.e + o.e)
    }

    fn sub(self, o: Self) -> Self {
        Self::rounded(self.v - o.v, self.e + o.e)
    }

    fn mul(self, o: Self) -> Self {
        Self::rounded(
            self.v * o.v,
            self.v.abs() * o.e + o.v.abs() * self.e + self.e * o.e,
        )
    }

    fn div(self, o: Self) -> Self {
        let q = self.v / o.v;
        let room = o.v.abs() - o.e;
        if room > 0.0 {
            Self::rounded(q, (self.e + q.abs() * o.e) / room)
        } else {
            PinError {
                v: q,
                e: f64::INFINITY,
            }
        }
    }

    fn hypot(x: Self, y: Self) -> Self {
        Self::rounded(scx_num::fmath::hypot(x.v, y.v), x.e + y.e)
    }

    /// Whether the true value may be on the other side of `at` (or on it).
    fn straddles(self, at: f64) -> bool {
        (self.v - at).abs() <= self.e + 8.0 * U * self.v.abs()
    }

    /// Whether the bound passes a quarter of `Tol::DEFAULT` on this value.
    fn loose(self) -> bool {
        let tol = crate::harness::Tol::DEFAULT;
        self.e.is_nan() || self.e > 0.25 * tol.abs.max(tol.rel * self.v.abs())
    }
}

/// Whether the pin's evaluation (its steps, one by one, as `scx_num::math` had them before
/// it was made exact) cannot be trusted to `Tol::DEFAULT / 4` on these points.
fn pin_ill_conditioned(s: P, e: P, t: P) -> bool {
    type E = PinError;
    if !s.iter().chain(&e).chain(&t).all(|v| v.is_finite()) {
        return false;
    }
    let [sx, sy] = s.map(E::exact);
    let [ex, ey] = e.map(E::exact);
    let [tx, ty] = t.map(E::exact);
    // circumcentre_2d(s, t, e)
    let (abx, aby) = (tx.sub(sx), ty.sub(sy));
    let (acx, acy) = (ex.sub(sx), ey.sub(sy));
    let ab2 = abx.mul(abx).add(aby.mul(aby));
    let ac2 = acx.mul(acx).add(acy.mul(acy));
    let d = E::exact(2.0).mul(abx.mul(acy).sub(aby.mul(acx)));
    if !d.v.is_finite() {
        return true;
    }
    let abs_d = E {
        v: d.v.abs(),
        e: d.e,
    };
    if d.v.abs() < 1e-12 && !abs_d.straddles(1e-12) {
        // the pin refuses by its floor: a circle exists unless the points are on one line
        return true;
    }
    let cx = sx.add(acy.mul(ab2).sub(aby.mul(ac2)).div(d));
    let cy = sy.add(abx.mul(ac2).sub(acx.mul(ab2)).div(d));
    if !(cx.v.is_finite() && cy.v.is_finite()) || d.straddles(1e-12) || d.straddles(-1e-12) {
        return true;
    }
    // three_point_circle_2d
    let r = E::hypot(cx.sub(sx), cy.sub(sy));
    let (chx, chy) = (ex.sub(sx), ey.sub(sy));
    let len = E::hypot(chx, chy);
    if !(r.v.is_finite() && len.v.is_finite()) {
        return true;
    }
    if len.straddles(1e-9) || r.straddles(1e-9) {
        return true;
    }
    if len.v <= 1e-9 || r.v <= 1e-9 {
        // the pin refuses by its floors: the circle exists
        return true;
    }
    let (nx, ny) = (E::exact(0.0).sub(chy.div(len)), chx.div(len));
    let half = E::exact(0.5);
    let (mx, my) = (sx.add(ex).mul(half), sy.add(ey).mul(half));
    let side_t = nx.mul(tx.sub(mx)).add(ny.mul(ty.sub(my)));
    let side_c = nx.mul(cx.sub(mx)).add(ny.mul(cy.sub(my)));
    if side_t.straddles(0.0) || side_c.straddles(0.0) {
        return true;
    }
    let q = len.div(E::exact(2.0).mul(r));
    let asin = |x: f64| scx_num::fmath::asin(x.clamp(-1.0, 1.0));
    let mv = 2.0 * asin(q.v);
    let me = 2.0 * (asin(q.v + q.e) - asin(q.v)).max(asin(q.v) - asin(q.v - q.e));
    let minor = E::rounded(mv, me);
    let long = side_t.v * side_c.v > 0.0;
    // TAU itself is 2.4e-16 from 2 pi
    let sweep = if long {
        E::rounded(core::f64::consts::TAU - minor.v, minor.e + 2.5e-16)
    } else {
        minor
    };
    cx.loose() || cy.loose() || r.loose() || sweep.loose()
}

/// The true `three_point_circle_2d(s, e, t)`, in exact integers, each result rounded once
/// (within `2^-51`): see [`three_point_circle_2d`].
fn true_circle(s: P, e: P, t: P) -> Circle {
    use core::cmp::Ordering::Less;
    use scx_testkit::exact::{Int, ldexp, ratio, sqrt_ratio};
    if !s.iter().chain(&e).chain(&t).all(|v| v.is_finite()) {
        return None;
    }
    let ([sx, sy, ex, ey, tx, ty], u) = Int::of_doubles([s[0], s[1], e[0], e[1], t[0], t[1]]);
    let (ax, ay) = (sx.sub(&tx), sy.sub(&ty));
    let (bx, by) = (ex.sub(&tx), ey.sub(&ty));
    let (cx, cy) = (ex.sub(&sx), ey.sub(&sy));
    let cross = ax.mul(&by).sub(&ay.mul(&bx));
    let d = cross.add(&cross);
    // on one line (or two points equal), exactly
    if d.signum() == 0 {
        return None;
    }
    let sq = |x: &Int, y: &Int| x.mul(x).add(&y.mul(y));
    let (a2, b2) = (sq(&ax, &ay), sq(&bx, &by));
    // A result is finite when below 2^1024 - 2^970 (halfway past the largest double), in
    // units of 2^w: decided exactly, as the rounding near it is not.
    let ([max, half], w) = Int::of_doubles([f64::MAX, ldexp(1.0, 970)]);
    let top = max.add(&half);
    let top2 = top.mul(&top);
    let clamp = |x: f64| x.clamp(-f64::MAX, f64::MAX);
    // the centre's offset from t is N / d
    let nx = by.mul(&a2).sub(&ay.mul(&b2));
    let ny = ax.mul(&b2).sub(&bx.mul(&a2));
    // s - centre = (a d - N) / d, e - centre = (b d - N) / d
    let (px, py) = (ax.mul(&d).sub(&nx), ay.mul(&d).sub(&ny));
    let (qx, qy) = (bx.mul(&d).sub(&nx), by.mul(&d).sub(&ny));
    // the radius finite
    let p2 = sq(&px, &py);
    if p2.cmp_scaled(2 * u, &top2.mul(&d.mul(&d)), 2 * w) != Less {
        return None;
    }
    let r = clamp(sqrt_ratio(&p2, &d.mul(&d), 2 * u));
    let (cnx, cny) = (tx.mul(&d).add(&nx), ty.mul(&d).add(&ny));
    let centre = [clamp(ratio(&cnx, &d, u)), clamp(ratio(&cny, &d, u))];
    if [&cnx, &cny]
        .iter()
        .any(|c| c.cmp_scaled(u, &top.mul(&d), w) != Less)
    {
        return None;
    }
    // p x q = d (d cross + (b - a) x N), exactly; p . q from rounded parts (no cancellation
    // that matters: its error moves the angle by a relative 2^-51).
    let bma = (bx.sub(&ax), by.sub(&ay));
    let pxq = d.mul(&d.mul(&cross).add(&bma.0.mul(&ny).sub(&bma.1.mul(&nx))));
    let f = |x: &Int| x.approx();
    let ((mpx, kpx), (mpy, kpy), (mqx, kqx), (mqy, kqy)) = (f(&px), f(&py), f(&qx), f(&qy));
    let top = [kpx, kpy, kqx, kqy].into_iter().max().unwrap_or(0);
    let g = |m: f64, k: i64| ldexp(m, k - top);
    let dot = g(mpx, kpx) * g(mqx, kqx) + g(mpy, kpy) * g(mqy, kqy);
    let (mc, kc) = pxq.approx();
    let crs = ldexp(mc.abs(), kc - 2 * top);
    let minor = scx_num::fmath::atan2(crs, dot);
    // long when t and the centre are on one side of the chord: n = (-cy, cx),
    // side_t ~ n . (2t - s - e), side_c ~ n . (2 N + (2t - s - e) d) / d
    let w = (tx.add(&tx).sub(&sx).sub(&ex), ty.add(&ty).sub(&sy).sub(&ey));
    let side = |x: &Int, y: &Int| cy.neg().mul(x).add(&cx.mul(y));
    let side_t = side(&w.0, &w.1).signum();
    let side_c = side(
        &nx.add(&nx).add(&w.0.mul(&d)),
        &ny.add(&ny).add(&w.1.mul(&d)),
    )
    .signum()
        * d.signum();
    let sweep = if side_t * side_c > 0 {
        core::f64::consts::TAU - minor
    } else {
        minor
    };
    Some((centre, r, sweep))
}

type V = [f64; 3];

/// `x² + y² + z²` as the pin sums it.
fn square3(a: &V) -> f64 {
    a[0] * a[0] + a[1] * a[1] + a[2] * a[2]
}

/// The direction of `a` (finite, not zero), computed with no overflow: `a` over its largest
/// component's size, then over that one's length. Within a few units of the last place of the
/// true unit vector.
fn direction<const N: usize>(a: [f64; N]) -> [f64; N] {
    let s = a.iter().fold(0.0_f64, |m, c| m.max(c.abs()));
    let w = a.map(|c| c / s);
    let n = w.iter().map(|c| c * c).sum::<f64>().sqrt();
    w.map(|c| c / n)
}

/// Whether `u` is the direction of `a` to a few units of the last place.
fn along<const N: usize>(u: [f64; N], a: [f64; N]) -> Result<(), String> {
    let want = direction(a);
    if u.iter()
        .zip(want)
        .all(|(x, w)| (x - w).abs() <= 8.0 * f64::EPSILON)
    {
        Ok(())
    } else {
        Err(format!("{u:?} is not the direction {want:?}"))
    }
}

/// `Vec3::normalized` (the pin's `unitize`) of a vector whose squared length is not finite.
///
/// The pin divides by the root of the squared length: for a component not finite that is NaN
/// and it answers `Ok` of a NaN vector; for finite components whose square overflows it divides
/// by infinity and answers `Ok` of a zero vector (or NaN), neither a unit vector. scx answers
/// `None` for a component not finite (no direction), and scales an overflowing vector by its
/// largest component first, so a finite vector has its direction. The check: `None` exactly
/// for the vectors with a component not finite, otherwise the true direction.
/// `bug:unit-of-extreme-vector`.
pub fn v3_normalized() -> PinDefect<(V,), Option<scx_num::vector3d::UnitVec3>> {
    PinDefect {
        reason: "the pin's unit of an overflowing or non-finite vector is not a unit vector",
        applies: Applies::Inputs(|(a,)| !square3(a).is_finite()),
        check: |(a,), r| match r {
            None if a.iter().any(|c| !c.is_finite()) => Ok(()),
            None => Err("a finite vector has a direction".to_owned()),
            Some(u) if a.iter().all(|c| c.is_finite()) => along(u.to_array(), *a),
            Some(u) => Err(format!("a vector not finite has no direction, not {u:?}")),
        },
    }
}

/// `Vec2::normalized` (the pin's `unitize`): as [`v3_normalized`], in the plane.
/// `bug:unit-of-extreme-vector`.
pub fn v2_normalized() -> PinDefect<([f64; 2],), Option<scx_num::vector2d::UnitVec2>> {
    PinDefect {
        reason: "the pin's unit of an overflowing or non-finite vector is not a unit vector",
        applies: Applies::Inputs(|(a,)| !(a[0] * a[0] + a[1] * a[1]).is_finite()),
        check: |(a,), r| match r {
            None if a.iter().any(|c| !c.is_finite()) => Ok(()),
            None => Err("a finite vector has a direction".to_owned()),
            Some(u) if a.iter().all(|c| c.is_finite()) => along(u.to_array(), *a),
            Some(u) => Err(format!("a vector not finite has no direction, not {u:?}")),
        },
    }
}

/// `make_unit_ortho_vectors(a, y_ref)`.
///
/// The pin unitizes as [`v3_normalized`] describes: an overflowing `a` becomes a zero vector,
/// so no axis crosses it and the pin fails (`NoPerpendicular`); a NaN `a` gives a NaN frame;
/// it crosses `a` with `y_ref` as given, so a `y_ref` too long overflows to a `z` whose unit
/// is zero or NaN, which the pin answers, and one too short passes for parallel. scx: an
/// error exactly when `a` has no direction; otherwise `x` the direction of `a`, `y` in the
/// plane of `a` and `y_ref` on its side when `y_ref` has a direction off `a`'s line, unit
/// and square axes and `z = x × y`.
/// `bug:unit-of-extreme-vector`.
pub fn v3_make_unit_ortho_vectors()
-> PinDefect<(V, Option<V>), scx_num::Result<[scx_num::vector3d::UnitVec3; 3]>> {
    PinDefect {
        reason: "the pin's unit of an overflowing or non-finite vector is not a unit vector",
        applies: Applies::Disagreeing,
        check: |(a, b), r| {
            if dir3(*a).is_none() {
                return refused(r, "a vector with no direction");
            }
            let [x, y, z] = answer(r)?.map(|u| u.to_array());
            frame_is(*a, *b, x, y)?;
            near3("z", z, cross3(x, y), 8.0 * f64::EPSILON)
        },
    }
}

/// `Vec3::rotate_vec_about_axis` about an axis whose squared length is not finite: the pin
/// divides a long axis by an infinite length, so that the vector is shortened and not turned,
/// and an axis that is not a number gives no number. scx takes a unit vector, which the
/// comparison makes with `Vec3::normalized`, or Z where the axis has no direction. The check:
/// the answer is the turn of the vector by Rodrigues' formula, to 1e-12 of its largest
/// coordinate. `bug:utilities-overflow-silently`.
pub fn v3_rotate_vec_about_axis() -> PinDefect<(V, V, f64), scx_num::vector3d::Vec3> {
    PinDefect {
        reason: "the pin does not turn about an axis whose squared length overflows",
        applies: Applies::Inputs(|(_, axis, _)| !square3(axis).is_finite()),
        check: |(a, axis, angle), r| {
            let got = [r.x, r.y, r.z];
            let size = biggest(a);
            // A vector whose own squared length overflows has no right answer in either body.
            if !(square3(a).is_finite() && angle.is_finite()) {
                return Ok(());
            }
            if size == 0.0 {
                return near3("the turned zero", got, [0.0; 3], 0.0);
            }
            let k = dir3(*axis).unwrap_or([0.0, 0.0, 1.0]);
            // the part square to the axis is no more than nothing: unchanged, by its doc
            if got == *a && len3(cross3(k, *a)) < NO_LENGTH * (1.0 + 1e-12) {
                return Ok(());
            }
            let v = a.map(|x| x / size);
            let (sin, cos) = scx_num::fmath::sin_cos(*angle);
            let along = dot3(k, v) * (1.0 - cos);
            let side = cross3(k, v);
            let want: V = core::array::from_fn(|i| v[i] * cos + side[i] * sin + k[i] * along);
            near3("the turned vector", got.map(|x| x / size), want, 1e-12)
        },
    }
}

/// Within one unit of the last place of `w` (or both NaN).
fn ulp_close(v: f64, w: f64) -> bool {
    v == w || (v.is_nan() && w.is_nan()) || (v - w).abs() <= f64::EPSILON * w.abs()
}

/// `Extent2d::mid` of a box whose corner sum overflows the pin's guarded divide.
///
/// The pin forms `(min + max) / 2` with a divide that returns the plain sum when it would
/// overflow, so the mid of `[1e20, 1e20]` is `2e20`, outside the box. scx takes the midpoint
/// of each interval. The check: each coordinate is `min/2 + max/2` to an ulp.
/// `bug:box-sentinels-lose-far-coordinates`.
pub fn e2_mid() -> PinDefect<([f64; 4],), Option<scx_num::vector2d::Point2>> {
    PinDefect {
        reason: "the pin's guarded divide answers the corner sum, not the mid, for large boxes",
        applies: Applies::Disagreeing,
        check: |(a,), p| {
            let Some(p) = p else {
                return Err(format!("no mid for the box {a:?}"));
            };
            let (x, y) = (a[0] * 0.5 + a[2] * 0.5, a[1] * 0.5 + a[3] * 0.5);
            if ulp_close(p.x, x) && ulp_close(p.y, y) {
                Ok(())
            } else {
                Err(format!("mid {p:?} is not ({x}, {y})"))
            }
        },
    }
}

// The truths below cover inputs on which scx and the pin disagree past the tolerance
// (`Applies::Disagreeing`): nearly all are vectors of `1e300` or `f64::MAX` scale, whose
// squares or cross products overflow. The pin unitizes them to zero or NaN vectors (see
// [`v3_normalized`]) and answers a frame, map or flag built on those; scx scales first and
// answers for the true direction. Each check recomputes the answer from its definition with
// the overflow-free [`direction`], and holds scx to a few units of the last place of it,
// tighter than the harness's agreement tolerance, so on these inputs scx is also nearer the
// truth than the pin.

type Map = scx_num::math::Affine;
const BASIS: [V; 3] = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
/// The length below which a vector has no direction (`EFF_ZERO`), and around it the band
/// where scx's rounded test and this one may fall either way.
const NO_LENGTH: f64 = 1e-12;

fn finite(a: &[f64]) -> bool {
    a.iter().all(|c| c.is_finite())
}
/// Whether the difference `d` is past `tol`; a NaN is.
fn past(d: f64, tol: f64) -> bool {
    d.is_nan() || d.abs() > tol
}
fn biggest(a: &[f64]) -> f64 {
    a.iter().fold(0.0_f64, |m, c| m.max(c.abs()))
}
/// The length of `a`, with no overflow.
fn len3(a: V) -> f64 {
    let s = biggest(&a);
    if s == 0.0 {
        0.0
    } else {
        s * a.map(|c| c / s).iter().map(|c| c * c).sum::<f64>().sqrt()
    }
}
/// The direction of `a`, if it has one: finite and at least [`NO_LENGTH`] long.
fn dir3(a: V) -> Option<V> {
    (finite(&a) && len3(a) >= NO_LENGTH).then(|| direction(a))
}
fn dot3(a: V, b: V) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
/// `p · u` for a unit `u`, at an eighth of `p` when a partial sum overflows.
fn far_dot3(p: V, u: V) -> f64 {
    let d = dot3(p, u);
    if d.is_finite() {
        d
    } else {
        dot3(p.map(|c| c * 0.125), u) * 8.0
    }
}
fn cross3(a: V, b: V) -> V {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
fn add3(a: V, b: V) -> V {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}
fn sub3(a: V, b: V) -> V {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
fn scale3(a: V, s: f64) -> V {
    a.map(|c| c * s)
}
fn vec(a: V) -> scx_num::vector3d::Vec3 {
    scx_num::vector3d::Vec3::from_array(a)
}
/// `Err` unless `u` is `w` to `tol` in every component.
fn near3(what: &str, u: V, w: V, tol: f64) -> Result<(), String> {
    if (0..3).all(|i| (u[i] - w[i]).abs() <= tol) {
        Ok(())
    } else {
        Err(format!("{what} {u:?} is not {w:?} (to {tol:e})"))
    }
}
/// `Ok` when scx refused.
fn refused<R: std::fmt::Debug, E>(r: &Result<R, E>, why: &str) -> Result<(), String> {
    match r {
        Err(_) => Ok(()),
        Ok(v) => Err(format!("{why}: no answer, not {v:?}")),
    }
}
fn answer<R, E: std::fmt::Debug>(r: &Result<R, E>) -> Result<&R, String> {
    r.as_ref()
        .map_err(|e| format!("a true answer exists, not {e:?}"))
}
/// The map's linear part on the unit axes and its translation, against `lin` and `shift`.
fn map_is(t: &Map, lin: impl Fn(V) -> V, lin_tol: f64, shift: V, tol: f64) -> Result<(), String> {
    for e in BASIS {
        near3(
            "the map of an axis",
            t.apply_vec(vec(e)).to_array(),
            lin(e),
            lin_tol,
        )?;
    }
    let o = scx_num::vector3d::Point3::ORIGIN;
    near3("the translation", t.apply(o).to_array(), shift, tol)
}

/// `Affine::reflection(origin, normal)`: `p' = p - 2 ((p - origin)·n) n`.
/// `bug:unit-of-extreme-vector`.
pub fn tr_reflection() -> PinDefect<(V, V), scx_num::Result<Map>> {
    PinDefect {
        reason: "the pin's unit of an overflowing normal is zero, so its mirror is the identity",
        applies: Applies::Disagreeing,
        check: |(p, n), r| {
            let Some(d) = dir3(*n).filter(|_| finite(p)) else {
                return refused(r, "a mirror with no normal");
            };
            let shift = scale3(scale3(d, far_dot3(*p, d)), 2.0);
            if !finite(&shift) {
                return refused(r, "a mirror too far out to represent");
            }
            // Within rounding of `f64::MAX` scx's unit may overflow where this one does not.
            if r.is_err() && biggest(&shift) > (1.0 - 1e-14) * f64::MAX {
                return Ok(());
            }
            let lin = |e: V| sub3(e, scale3(d, 2.0 * dot3(e, d)));
            map_is(
                answer(r)?,
                lin,
                8.0 * f64::EPSILON,
                shift,
                1e-14 * biggest(p),
            )
        },
    }
}

/// `Affine::rotation(point, axis, angle)`: Rodrigues' formula in vector form,
/// `R v = c v + s (k × v) + (1 - c)(k·v) k`, with `std`'s sine and cosine, about `point`.
/// `bug:unit-of-extreme-vector`.
pub fn tr_rotation() -> PinDefect<(V, V, f64), scx_num::Result<Map>> {
    PinDefect {
        reason: "the pin's unit of an overflowing axis is zero, so its turn is a scaling",
        applies: Applies::Disagreeing,
        check: |(p, a, ang), r| {
            let Some(k) = dir3(*a).filter(|_| finite(p) && ang.is_finite()) else {
                return refused(r, "a turn with no axis");
            };
            let (s, c) = scx_num::fmath::sin_cos(*ang);
            let rot = |v: V| {
                let along = scale3(k, (1.0 - c) * dot3(k, v));
                add3(add3(scale3(v, c), scale3(cross3(k, v), s)), along)
            };
            let near = sub3(*p, rot(*p));
            let shift = if finite(&near) {
                near
            } else {
                let q = scale3(*p, 0.125);
                scale3(sub3(q, rot(q)), 8.0)
            };
            if !finite(&shift) {
                return refused(r, "a turn too far out to represent");
            }
            map_is(
                answer(r)?,
                rot,
                16.0 * f64::EPSILON,
                shift,
                1e-14 * biggest(p),
            )
        },
    }
}

/// `Affine::into_plane_frame(origin, x, y)`: the unit axes `x̂`, `n = unit(x̂ × ŷ)` and
/// `n × x̂` go to X, Z and Y, and `origin` to the origin.
/// `bug:unit-of-extreme-vector`.
pub fn tr_into_plane_frame() -> PinDefect<(V, V, V), scx_num::Result<Map>> {
    PinDefect {
        reason: "the pin's unit of an overflowing axis is zero, so it finds no plane",
        applies: Applies::Disagreeing,
        check: |(p, x, y), r| {
            let (Some(xh), Some(yh)) = (dir3(*x), dir3(*y)) else {
                return refused(r, "an axis with no direction");
            };
            if !finite(p) {
                return refused(r, "an origin not finite");
            }
            let c = cross3(xh, yh);
            let lc = len3(c);
            if lc < 0.5 * NO_LENGTH {
                return refused(r, "axes along one line");
            } else if lc < 2.0 * NO_LENGTH {
                return Ok(());
            }
            let n = direction(c);
            let yv = cross3(n, xh);
            let shift = [-far_dot3(*p, xh), -far_dot3(*p, yv), -far_dot3(*p, n)];
            if !finite(&shift) {
                return refused(r, "a plane too far out to represent");
            }
            let tol = 16.0 * f64::EPSILON / lc;
            let t = answer(r)?;
            for (u, e) in [(xh, BASIS[0]), (yv, BASIS[1]), (n, BASIS[2])] {
                near3(
                    "the map of a frame axis",
                    t.apply_vec(vec(u)).to_array(),
                    e,
                    tol,
                )?;
            }
            let o = scx_num::vector3d::Point3::ORIGIN;
            let tt = (tol + 1e-14) * biggest(p);
            near3("the translation", t.apply(o).to_array(), shift, tt)
        },
    }
}

/// A frame `x`, `y` for `a` and its `y` reference `b`: `x` the direction of `a`, `y` unit and
/// square to it, and in the plane of `a` and `b` on `b`'s side when `b` has a direction not
/// along `a`.
fn frame_is(a: V, b: Option<V>, x: V, y: V) -> Result<(), String> {
    along(x, a)?;
    let tight = 8.0 * f64::EPSILON;
    if (len3(y) - 1.0).abs() > tight || dot3(x, y).abs() > tight {
        return Err(format!("{x:?} {y:?} are not unit and square"));
    }
    let Some(b) = b.and_then(dir3) else {
        return Ok(());
    };
    let xt = direction(a);
    let lc = len3(cross3(xt, b));
    if lc < 2.0 * NO_LENGTH {
        return Ok(());
    }
    let want = direction(sub3(b, scale3(xt, dot3(b, xt))));
    near3("y", y, want, 16.0 * f64::EPSILON / lc)
}

/// `math::orthonormal_frame(x, y)`, `make_unit_ortho_vectors`'s first two axes.
/// `bug:unit-of-extreme-vector`.
pub fn tr_orthonormal_frame() -> PinDefect<(V, V), scx_num::Result<[scx_num::vector3d::Vec3; 2]>> {
    PinDefect {
        reason: "the pin's unit of an overflowing vector is zero, so it finds no perpendicular, \
                 and it takes any perpendicular for a second vector that is not finite",
        applies: Applies::Disagreeing,
        check: |(a, b), r| {
            if dir3(*a).is_none() || !finite(b) {
                return refused(r, "a vector with no direction");
            }
            let [x, y] = answer(r)?.map(|v| v.to_array());
            frame_is(*a, Some(*b), x, y)
        },
    }
}

/// `math::axis_squared_frame(x, y, noise)`: each axis with its coordinates below `noise`
/// dropped, made unit; none when an axis has no direction once cleaned or the two are along
/// one line.
/// `bug:unit-of-extreme-vector`.
pub fn tr_axis_squared_frame() -> PinDefect<(V, V, f64), Option<[scx_num::vector3d::Vec3; 2]>> {
    PinDefect {
        reason: "the pin's unit of an overflowing axis is zero, so it finds no frame",
        applies: Applies::Disagreeing,
        check: |(x, y, noise), r| {
            let clean = |v: V| v.map(|c| if c.abs() < *noise { 0.0 } else { c });
            let ok = finite(x) && finite(y) && noise.is_finite() && *noise >= 0.0;
            let (Some(xc), Some(yc)) = (dir3(clean(*x)), dir3(clean(*y))) else {
                return r.map_or(Ok(()), |f| {
                    Err(format!("an axis has no direction, not {f:?}"))
                });
            };
            let lc = len3(cross3(xc, yc));
            if !ok || lc < 0.5 * NO_LENGTH {
                return r.map_or(Ok(()), |f| Err(format!("no frame, not {f:?}")));
            } else if lc < 2.0 * NO_LENGTH {
                return Ok(());
            }
            let Some([u, v]) = r else {
                return Err("a frame exists".to_owned());
            };
            near3("x", u.to_array(), xc, 8.0 * f64::EPSILON)?;
            near3("y", v.to_array(), yc, 8.0 * f64::EPSILON)
        },
    }
}

/// `axis` as a placed body's own frame sees it, by its definition: the unit axis through the
/// inverse map (`Affine::inverse`, held to the pin by `tr_inverse`), unit. `Ok(None)` when
/// that image's length is in the band about [`NO_LENGTH`] where either answer is right.
fn own_axis(t: &M, axis: V) -> Result<Option<V>, scx_num::math::AxisRefusal> {
    use scx_num::math::AxisRefusal as Ax;
    let t = &crate::facade::affine_part(*t);
    if !(t.iter().all(|r| finite(r)) && finite(&axis)) {
        return Err(Ax::NotFinite);
    }
    // a direction does not see the translation
    let linear = [t[0], t[1], t[2], [0.0, 0.0, 0.0, 1.0]];
    let map = Map::try_from(linear).unwrap();
    if !map.is_regular(0.0).is_yes() {
        return Err(Ax::FlatMap);
    }
    let inverse = map.inverse().ok_or(Ax::NotFinite)?;
    let a = dir3(axis).ok_or(Ax::ZeroAxis)?;
    let own = inverse.apply_vec(vec(a)).to_array();
    if !finite(&own) {
        return Err(Ax::NotFinite);
    }
    let l = len3(own);
    if (0.5 * NO_LENGTH..2.0 * NO_LENGTH).contains(&l) {
        return Ok(None);
    }
    dir3(own).map(Some).ok_or(Ax::ZeroAxis)
}

/// `axis_along_own_axes(t, axis)`: the own axis has a component of size `1 - 1e-9` or more.
/// `bug:unit-of-extreme-vector`.
pub fn axis_along_own_axes() -> PinDefect<(M, V), Result<bool, scx_num::math::AxisRefusal>> {
    PinDefect {
        reason: "the pin's unit of an overflowing axis is zero, so it is along no own axis",
        applies: Applies::Disagreeing,
        check: |(t, axis), r| match (own_axis(t, *axis), r) {
            (Err(e), Err(f)) if e == *f => Ok(()),
            (Ok(None), _) => Ok(()),
            (Ok(Some(own)), Ok(b)) => {
                let top = biggest(&own);
                if (top - (1.0 - 1e-9)).abs() < 1e-12 || *b == (top >= 1.0 - 1e-9) {
                    Ok(())
                } else {
                    Err(format!("own axis {own:?}: along an own axis is {}", !b))
                }
            }
            (want, got) => Err(format!("{got:?}, not {want:?}")),
        },
    }
}

/// `box_extent_along(min, max, t, axis)`: `Σ |dᵢ| |maxᵢ - minᵢ|` for the own axis `d`.
/// `bug:unit-of-extreme-vector`.
pub fn box_extent_along() -> PinDefect<(V, V, M, V), Result<f64, scx_num::math::AxisRefusal>> {
    PinDefect {
        reason: "the pin's unit of an overflowing axis is zero, and its box ends overflow",
        applies: Applies::Disagreeing,
        check: |(min, max, t, axis), r| {
            use scx_num::math::AxisRefusal as Ax;
            let want = own_axis(t, *axis).and_then(|d| {
                let Some(d) = d else { return Ok(None) };
                let size = sub3(*max, *min);
                let e: f64 = (0..3).map(|i| (size[i] * d[i]).abs()).sum();
                if finite(min) && finite(max) && e.is_finite() {
                    Ok(Some(e))
                } else {
                    Err(Ax::NotFinite)
                }
            });
            match (want, r) {
                (Err(e), Err(f)) if e == *f => Ok(()),
                (Ok(None), _) => Ok(()),
                (Ok(Some(e)), Ok(g)) if (e - g).abs() <= 1e-14 * e + f64::MIN_POSITIVE => Ok(()),
                (want, got) => Err(format!("{got:?}, not {want:?}")),
            }
        },
    }
}

/// An answer of the own-axis queries.
type AxisAnswer = Result<Option<f64>, scx_num::math::AxisRefusal>;

/// `plane_offset_square_to(t, origin, normal, axis)`: the placed unit normal against the
/// unit axis, and the placed origin's offset along it.
/// `bug:unit-of-extreme-vector`.
pub fn plane_offset_square_to() -> PinDefect<(M, V, V, V), AxisAnswer> {
    PinDefect {
        reason: "the pin's unit of an overflowing normal is zero, so it is square to any axis",
        applies: Applies::Disagreeing,
        check: |(t, o, n, axis), r| {
            use scx_num::math::AxisRefusal as Ax;
            let t = &crate::facade::affine_part(*t);
            let want = if !(t.iter().all(|r| finite(r)) && finite(axis)) {
                Err(Ax::NotFinite)
            } else if let Some(a) = dir3(*axis) {
                let map = Map::try_from(*t).unwrap();
                let image = dir3(*n)
                    .filter(|_| finite(o))
                    .map(|n| map.apply_vec(vec(n)).to_array());
                if image.is_some_and(|i| (0.5 * NO_LENGTH..2.0 * NO_LENGTH).contains(&len3(i))) {
                    return Ok(());
                }
                match image.and_then(dir3).map(|p| len3(cross3(p, a))) {
                    None => Ok(None),
                    Some(c) if (c - 1e-9).abs() < 1e-15 => return Ok(()),
                    Some(c) if c > 1e-9 => Ok(None),
                    Some(_) => {
                        let at = scx_num::vector3d::Point3::from_array(*o);
                        Ok(Some((map.apply(at).to_array(), a)))
                    }
                }
            } else {
                Err(Ax::ZeroAxis)
            };
            match (want, r) {
                (Err(e), Err(f)) if e == *f => Ok(()),
                (Ok(None), Ok(None)) => Ok(()),
                (Ok(Some((q, a))), Ok(Some(g))) => {
                    let e = far_dot3(q, a);
                    let tol = 1e-14 * biggest(&q);
                    if (e - g).abs() <= tol || (!e.is_finite() && !g.is_finite()) {
                        Ok(())
                    } else {
                        Err(format!("offset {g}, not {e}"))
                    }
                }
                (want, got) => Err(format!("{got:?}, not {want:?}")),
            }
        },
    }
}

type Quad = (
    scx_num::vector3d::Vec3,
    [scx_num::vector3d::Point3; 4],
    [scx_num::vector3d::Point3; 4],
);

/// `offset_quad(corners, lift)`: the unit normal of the edges' units, the corners moved
/// `lift` along and against it.
/// `bug:unit-of-extreme-vector`.
pub fn offset_quad() -> PinDefect<(V, V, V, V, f64), Option<Quad>> {
    PinDefect {
        reason: "the pin's unit of an overflowing cross product is NaN, so its normal is too",
        applies: Applies::Disagreeing,
        check: |(a, b, c, d, lift), r| {
            let corners = [*a, *b, *c, *d];
            let none = |why: &str| {
                r.as_ref()
                    .map_or(Ok(()), |q| Err(format!("{why}, not {q:?}")))
            };
            if !(corners.iter().all(|p| finite(p)) && lift.is_finite()) {
                return none("numbers not finite");
            }
            let (Some(du), Some(dv)) = (dir3(sub3(*b, *a)), dir3(sub3(*d, *a))) else {
                return none("an edge with no direction");
            };
            let cr = cross3(du, dv);
            let lc = len3(cr);
            if lc < 0.5 * NO_LENGTH {
                return none("edges along one line");
            } else if lc < 2.0 * NO_LENGTH {
                return Ok(());
            }
            let n = direction(cr);
            let tol = 16.0 * f64::EPSILON / lc;
            let Some((normal, up, down)) = r else {
                return Err("a normal exists".to_owned());
            };
            near3("the normal", normal.to_array(), n, tol)?;
            for (k, p) in corners.iter().enumerate() {
                let off = scale3(n, *lift);
                let tt = tol * lift.abs() + 2.0 * f64::EPSILON * biggest(p);
                near3("a corner moved up", up[k].to_array(), add3(*p, off), tt)?;
                near3("a corner moved down", down[k].to_array(), sub3(*p, off), tt)?;
            }
            Ok(())
        },
    }
}

/// The scx result of `mx_eigen`: the Jacobi eigen system and the 3x3 eigen vectors, each with
/// the matrix after the call.
type Eigen = (
    (
        scx_num::Result<scx_num::matrix::EigenSystem>,
        scx_num::matrix::Matrix,
    ),
    (
        scx_num::Result<([f64; 3], [scx_num::vector3d::Vec3; 3])>,
        scx_num::matrix::Matrix,
    ),
);

/// `Matrix::eigen_system_jacobi` and `compute_3x3_eigen_vectors` on a symmetric matrix with an
/// entry infinite or NaN.
///
/// The eigenvalues of such a matrix are not defined: `inf - inf` and `0 * inf` enter every
/// characteristic polynomial's coefficients. The pin sweeps it and answers, with NaN or
/// infinite values. scx refuses it before
/// the sweeps (research 62 M3: a solve that runs out of sweeps on finite input is then the
/// method's fault). The check: both calls are refused as invalid input, and leave the matrix
/// as it was, bit for bit.
/// `bug:non-finite-input-answered`.
pub fn mx_eigen() -> PinDefect<(crate::harness::MatR,), Eigen> {
    PinDefect {
        reason: "the pin answers eigenvalues of a matrix with an entry not finite",
        applies: Applies::Inputs(|(a,)| {
            crate::facade::x::mat(a).is_symmetric() && !a.2.iter().all(|x| x.is_finite())
        }),
        check: |(a,), ((jacobi, p), (three, q))| {
            let refused = |r: bool, m: &scx_num::matrix::Matrix, what: &str| {
                let same = (0..a.0 * a.1).all(|k| {
                    m.at(k / a.1, k % a.1).ok().map(f64::to_bits) == a.2.get(k).map(|x| x.to_bits())
                });
                match (r, same) {
                    (true, true) => Ok(()),
                    (false, _) => Err(format!("{what}: no eigen system to give, so refused")),
                    (true, false) => Err(format!("{what}: a refusal changed the matrix")),
                }
            };
            refused(
                matches!(jacobi, Err(scx_num::NumError::InvalidInput { .. })),
                p,
                "eigen_system_jacobi",
            )?;
            refused(
                matches!(three, Err(scx_num::NumError::InvalidInput { .. })),
                q,
                "compute_3x3_eigen_vectors",
            )
        },
    }
}

type Svd = (
    scx_num::Result<(Vec<f64>, scx_num::matrix::Matrix)>,
    scx_num::matrix::Matrix,
);

/// `Matrix::sv_decompose`: `U W Vᵀ` is the matrix, `V` is orthogonal and no singular value is
/// below 0, each to `1e-13` of the largest entry.
/// `bug:svd-split-keeps-the-rotated-entry`.
pub fn mx_svd() -> PinDefect<(crate::harness::MatR,), Svd> {
    PinDefect {
        reason: "the pin splits off a zero singular value with the entries beside it not rotated",
        applies: Applies::Disagreeing,
        check: |(a,), (r, u)| {
            let (w, v) = answer(r)?;
            let (rows, cols) = (a.0, a.1);
            let at = |m: &scx_num::matrix::Matrix, i, j| m.at(i, j).unwrap();
            let sum = |f: &dyn Fn(usize) -> f64| (0..cols).map(f).sum::<f64>();
            if let Some(x) = w.iter().find(|x| x.is_nan() || **x < 0.0) {
                return Err(format!("a singular value {x:e}"));
            }
            let tol = 1e-13 * biggest(&a.2);
            for i in 0..rows {
                for j in 0..cols {
                    let got = sum(&|k| at(u, i, k) * w[k] * at(v, j, k));
                    let want = a.2[i * cols + j];
                    if past(got - want, tol) {
                        return Err(format!(
                            "entry ({i}, {j}) of the product is {got}, not {want}"
                        ));
                    }
                }
            }
            for i in 0..cols {
                for j in 0..cols {
                    let got = sum(&|k| at(v, k, i) * at(v, k, j));
                    if past(got - f64::from(u8::from(i == j)), 1e-13) {
                        return Err(format!("columns {i} and {j} of V: {got}"));
                    }
                }
            }
            Ok(())
        },
    }
}

/// `transform::Transform::mirror_simple(point, normal)`: the transform followed by the
/// mirror in the plane (`x - 2 ((x - point)·n) n`), refused (unchanged) when the plane has
/// no normal or the mirrored transform is too large to represent.
/// `bug:unit-of-extreme-vector`.
pub fn tf_mirror_simple()
-> PinDefect<(crate::facade::TfR, V, V), (scx_num::Result<()>, scx_num::transform::Transform)> {
    PinDefect {
        reason: "the pin's unit of an overflowing normal fails, so it leaves the transform as is",
        applies: Applies::Disagreeing,
        check: |(tf, p, n), (r, after)| {
            use scx_num::vector3d::{Point3, Vec3};
            let before = scx_num::transform::Transform::new(
                Point3::from_array(tf.0),
                Vec3::from_array(tf.1),
                Vec3::from_array(tf.2),
                tf.3.map(Vec3::from_array),
            );
            let m = *before.matrix();
            let rows: [V; 4] = std::array::from_fn(|i| [m[i][0], m[i][1], m[i][2]]);
            let want = dir3(*n).filter(|_| finite(p)).and_then(|d| {
                // `2 (v·d) d` as `((v·d) d) 2`: a row near `f64::MAX` overflows on `2 (v·d)`.
                let lin = |v: V| sub3(v, scale3(scale3(d, far_dot3(v, d)), 2.0));
                let x = rows[3];
                let point = sub3(x, scale3(scale3(d, far_dot3(sub3(x, *p), d)), 2.0));
                let out = [lin(rows[0]), lin(rows[1]), lin(rows[2]), point];
                out.iter().all(|r| finite(r)).then_some(out)
            });
            let Some(out) = want else {
                return match r {
                    Err(_)
                        if after.matrix().map(|r| r.map(f64::to_bits))
                            == m.map(|r| r.map(f64::to_bits)) =>
                    {
                        Ok(())
                    }
                    Err(_) => Err("a refused mirror changed the transform".to_owned()),
                    Ok(()) => Err(format!("no mirror to represent, not {after:?}")),
                };
            };
            answer(r)?;
            let got = *after.matrix();
            for (i, w) in out.iter().enumerate() {
                let tol = if i == 3 {
                    1e-14 * (biggest(&rows[3]) + biggest(p))
                } else {
                    16.0 * f64::EPSILON * biggest(&rows[i])
                };
                near3("a mirrored row", [got[i][0], got[i][1], got[i][2]], *w, tol)?;
            }
            Ok(())
        },
    }
}

/// Apart: one ends before the other starts (a NaN bound compares as not apart).
fn apart(a: &[f64; 2], b: &[f64; 2]) -> bool {
    a[1] < b[0] || b[1] < a[0]
}
/// Not inverted: `lo > hi` does not hold (a NaN bound compares as not inverted).
fn not_inverted(lo: f64, hi: f64) -> bool {
    lo.partial_cmp(&hi) != Some(std::cmp::Ordering::Greater)
}
type Periodic = Option<scx_num::Result<Vec<scx_num::extent1d::Extent1d>>>;
/// `Extent1d::intersect_periodic` at period 0 of intervals that are apart (`b` wholly above
/// or below `a`): the plain intersection, which has none. The pin's error names its inner
/// `intersect` as the failing routine; scx names the routine called. The check holds scx to
/// a `Disjoint` failure of `intersect_periodic` that carries the two intervals.
///
/// A period that is not finite (NaN, ±inf) is no period, so no periodic intersection is
/// defined: scx refuses it (`InvalidInput`). The pin answers on: an empty list for NaN, and
/// for ±inf the first interval whole, even when the two are apart.
/// `bug:non-finite-input-answered`.
///
/// Ends of `b` out of [`near_by`] are placed to the last bit, and the pin's are not: the pieces are
/// held to the overlaps ([`common_pieces`]). The pin leaves an end that a period does not change
/// where it is, and so has a wrong part or none. It reads a negative period below the start, and a
/// `b` of more than a turn as the arc between the places of its ends: scx reads the period's size,
/// and all of `a` is met by the whole circle. Where `a` is longer than the period, the pin has the
/// parts of one or two copies at most, and a piece can run past the end of `b`. A point whole
/// periods from the start of a shorter `a` is placed at the end of the period, and the pin has
/// nothing. `bug:periodic-place-drifts`.
pub fn e1_intersect_periodic() -> PinDefect<([f64; 2], [f64; 2], f64, bool), Periodic> {
    PinDefect {
        reason: "the pin names its inner intersect as the failing routine, and intersects \
                 at a period that is not finite (scx refuses it); its place of an end many periods \
                 out is off by the rounding of the count times the period",
        applies: Applies::Inputs(|(a, b, p, _)| {
            let ordered = |e: &[f64; 2]| not_inverted(e[0], e[1]);
            let plain = crate::facade::plain_ends(a) && crate::facade::plain_ends(b);
            let turns = p.is_finite() && p.abs() > scx_num::math::EFF_ZERO;
            let far = turns && !b.iter().all(|&v| near_by(a, v, *p));
            plain
                && ordered(a)
                && ordered(b)
                && (!p.is_finite()
                    || (*p == 0.0 && apart(a, b))
                    || far
                    || *p < 0.0
                    || (turns && (a[1] - a[0] > *p || point_at_start(a, b, *p)))
                    || (*p != 0.0 && b[1] - b[0] >= p.abs()))
        }),
        check: |(a, b, p, split), r| match r {
            Some(Err(scx_num::NumError::InvalidInput {
                operation: "geom::extent1d::Extent1d::intersect_periodic",
                ..
            })) if !p.is_finite() => Ok(()),
            Some(Err(scx_num::NumError::Failed {
                operation: "geom::extent1d::Extent1d::intersect_periodic",
                failure: scx_num::error::NumFailure::Disjoint { a: x, b: y },
                ..
            })) if *p == 0.0
                && apart(a, b)
                && x.map(f64::to_bits) == a.map(f64::to_bits)
                && y.map(f64::to_bits) == b.map(f64::to_bits) =>
            {
                Ok(())
            }
            // `b` whole, as it was given, where `a` is the circle and may be crossed at its seam
            Some(Ok(pieces))
                if !split
                    && scx_num::tol::are_same(a[1] - a[0], p.abs())
                    && matches!(&pieces[..], [e] if [e.min(), e.max()] == *b) =>
            {
                Ok(())
            }
            Some(Ok(pieces)) if p.is_finite() && *p != 0.0 => common_pieces(a, b, *p, pieces),
            // more copies than are stored
            Some(Err(scx_num::NumError::Exhausted {
                operation: "geom::extent1d::Extent1d::intersect_periodic",
                ..
            })) if p.is_finite()
                && ((a[1] - a[0]) / p.abs()).ceil() + 3.0
                    > (scx_num::limits::MAX_ALLOC_BYTES / 16) as f64 =>
            {
                Ok(())
            }
            _ => Err(format!("{a:?} and {b:?} at period {p}: not {r:?}")),
        },
    }
}

/// A line through a point or along a direction that is not finite is no line: scx refuses it
/// (`InvalidInput`).
fn refused_line<T: std::fmt::Debug>(r: &Option<scx_num::Result<T>>) -> Result<(), String> {
    match r {
        Some(Err(scx_num::NumError::InvalidInput { .. })) => Ok(()),
        _ => Err(format!("an undefined box or line is refused, not {r:?}")),
    }
}
type Span = (V, bool, f64, f64, bool);
type SpanAdded = (
    scx_num::Result<()>,
    scx_num::periodic_extent1d::PeriodicExtent1d,
);

/// The union of the extent `[a, b]`, neither empty nor the whole period, and the span `[f, t]`
/// (forward), `None` where they are apart. `z` is the period's scaled zero: ends no further apart
/// meet, and a union that leaves out no more is the whole circle.
fn pe_union(
    [a, b, period]: V,
    [f, t]: [f64; 2],
    z: f64,
) -> Option<scx_num::periodic_extent1d::PeriodicExtent1d> {
    let whole = scx_num::periodic_extent1d::PeriodicExtent1d::full(period);
    let arc = |min: f64, max: f64| crate::facade::x::pe([min, max, period], false);
    let across = |min: f64, max: f64| if min <= max + z { whole } else { arc(min, max) };
    // The point on the seam, stored as the whole circle without its flag.
    let (a, b) = if a.abs() <= z && (b - period).abs() <= z && period - (b - a) < z {
        (period, 0.0)
    } else {
        (a, b)
    };
    match (a > b, f > t) {
        // Both across the seam.
        (true, true) => Some(across(a.min(f), b.max(t))),
        // Neither.
        (false, false) => (t >= a - z && f <= b + z).then(|| {
            let (min, max) = (a.min(f), b.max(t));
            if pe_whole(min, max, period, z) {
                whole
            } else {
                arc(min, max)
            }
        }),
        // One of them, `[f, t]` below: it meets the other at both ends, at its start or at its end.
        (extent, _) => {
            let ([a, b], [f, t]) = if extent {
                ([f, t], [a, b])
            } else {
                ([a, b], [f, t])
            };
            match (f <= b + z, t >= a - z) {
                (true, true) => Some(whole),
                (true, false) => Some(across(a.min(f), t)),
                (false, true) => Some(across(f, b.max(t))),
                (false, false) => None,
            }
        }
    }
}

/// Whether the span forward from `min` to `max` leaves out no more than `z`, across the seam or
/// from the seam to the seam.
fn pe_whole(min: f64, max: f64, period: f64, z: f64) -> bool {
    if min > max {
        return min <= max + z;
    }
    let ends = min.abs() <= 2.0 * z && (max - period).abs() <= 2.0 * z;
    ends && period <= max + (z - min)
}

/// `PeriodicExtent1d::add_interval` where the union is the whole circle and the pin does not say so
/// (two spans across the seam that meet at their other ends; two spans that run from seam to seam;
/// no more than the period's scaled zero left out), where it takes a span with more than that left
/// out for the whole circle, where it drops the part before the extent's start from the union, or
/// where it takes the point on the seam for the whole circle. Every answer
/// that differs from the pin's is held against the union ([`pe_union`]).
/// `bug:spans-that-meet-past-the-seam-become-a-point`, `bug:periodic-extent-wrong-at-its-ends`.
pub fn pe_add_interval() -> PinDefect<Span, SpanAdded> {
    PinDefect {
        reason: "the pin's union of two spans of a circle is a point, or wrongly said or not said to \
                 be the whole circle, or loses the part before the extent's start, or takes a point \
                 for all of it",
        applies: Applies::Disagreeing,
        check: |&([min, max, period], full, x, y, forward), (result, got)| {
            let [from, to] = if forward { [x, y] } else { [y, x] };
            let extent = crate::facade::x::pe([min, max, period], full);
            let z = scx_num::tol::scaled_zero([period]);
            let want = if full || pe_whole(from, to, period, z) {
                Some(scx_num::periodic_extent1d::PeriodicExtent1d::full(period))
            } else if extent.is_empty() {
                Some(crate::facade::x::pe([from, to, period], false))
            } else {
                pe_union([min, max, period], [from, to], z)
            };
            // apart: refused, the extent as it was
            let right = match want {
                Some(want) => result.is_ok() && *got == want,
                None => result.is_err() && *got == extent,
            };
            if right {
                Ok(())
            } else {
                Err(format!("{result:?} and {got:?} are not {want:?}"))
            }
        },
    }
}

/// One operation's record in `t_hash::ht_voxels`: kind, integers, numbers, error text.
type VoxelRec = (usize, Vec<usize>, Vec<f64>, Option<String>);

/// A state record of `t_hash::ht_voxels`: 14 counts, the buckets' heads, 6 integers for each
/// bucket item, 2 for each point item; the numbers are 4 for each placed item, then the box.
struct VoxelState<'a> {
    dims: [usize; 3],
    heads: &'a [usize],
    /// Next used bucket, next in the bucket, bucket, item, id, removed.
    links: &'a [[usize; 6]],
    /// Each point item's item and, while it is placed, its point and tolerance.
    items: Vec<(usize, Option<[f64; 4]>)>,
    /// The box's two corners.
    bbox: Option<[f64; 6]>,
}

impl<'a> VoxelState<'a> {
    fn of((_, ints, nums, _): &'a VoxelRec) -> Self {
        let links = 14 + ints[9];
        let items = links + 6 * ints[11];
        let mut placed = nums.as_chunks::<4>().0.iter().copied();
        let items: Vec<_> = (ints[items..].as_chunks::<2>().0.iter())
            .map(|&[item, at]| (item, if at == 1 { placed.next() } else { None }))
            .collect();
        let used = 4 * items.iter().filter(|i| i.1.is_some()).count();
        Self {
            dims: [ints[4], ints[5], ints[6]],
            heads: &ints[14..links],
            links: ints[links..links + 6 * ints[11]].as_chunks().0,
            items,
            bbox: nums[used..].try_into().ok(),
        }
    }

    /// Every item not removed is in its bucket's chain once, and in no other.
    fn chains(&self) -> Result<(), String> {
        let mut found = vec![false; self.links.len()];
        for (bucket, &head) in self.heads.iter().enumerate() {
            let mut at = head;
            while at != usize::MAX {
                let l = self.links[at];
                if l[2] != bucket || std::mem::replace(&mut found[at], true) {
                    return Err(format!(
                        "item {at} is in the chain of bucket {bucket}: {l:?}"
                    ));
                }
                at = l[1];
            }
        }
        match (0..found.len()).find(|&i| found[i] == (self.links[i][5] == 1)) {
            Some(i) => Err(format!("item {i} is in no chain, or removed and in one")),
            None => Ok(()),
        }
    }

    /// The voxels that the tolerance of the point item `i` reaches on each axis: those it must
    /// be in, and those it may be in, a side of which it only touches to rounding.
    fn reached(&self, i: usize) -> Option<[[std::ops::RangeInclusive<usize>; 2]; 3]> {
        let (at, bbox) = (self.items[i].1?, self.bbox?);
        let axis = |a: usize| {
            let (near, far, n) = (bbox[a], bbox[a + 3], self.dims[a]);
            let step = ((far - near) / n as f64).abs();
            let slack = 1e-12 * (near.abs() + far.abs() + at[a].abs() + at[3]);
            // The first voxel runs on before the box and the last past it.
            let voxel = |c: f64| (((c - near) / step).floor().max(0.0) as usize).min(n - 1);
            let (lo, hi) = (at[a] - at[3], at[a] + at[3]);
            let must = voxel(lo + slack)..=voxel(hi - slack);
            // a step further, for a box of no width at a coordinate of 0
            [
                must,
                voxel((lo - slack).next_down())..=voxel((hi + slack).next_up()),
            ]
        };
        Some([axis(0), axis(1), axis(2)])
    }

    /// The voxels in which the pin enters the point item `i`, whose own voxel is `home`: that
    /// one, and on each axis the one past the side within its tolerance. Where both sides are,
    /// the pin takes the near one, also where that is the box's and nothing lies past it.
    fn pins(&self, i: usize, home: [usize; 3]) -> Option<Vec<[usize; 3]>> {
        let (at, bbox) = (self.items[i].1?, self.bbox?);
        let mut voxels = vec![home];
        for a in 0..3 {
            let (near, far, n) = (bbox[a], bbox[a + 3], self.dims[a]);
            let side = |k: usize| near + k as f64 * ((far - near) / n as f64);
            let mut next = home;
            if (at[a] - side(home[a])).abs() <= at[3] {
                next[a] = home[a].saturating_sub(1);
            } else if (at[a] - side(home[a] + 1)).abs() <= at[3] {
                next[a] = (home[a] + 1).min(n - 1);
            }
            if next != home {
                voxels.push(next);
            }
        }
        Some(voxels)
    }

    /// Whether the point item `i` is 2^64 voxels or more past the box on an axis: there the
    /// pin's cast to an integer wraps.
    fn past_the_cast(&self, i: usize) -> bool {
        let Some((at, bbox)) = self.items[i].1.zip(self.bbox) else {
            return false;
        };
        (0..3).any(|a| {
            let step = (bbox[a + 3] - bbox[a]).abs() / self.dims[a] as f64;
            (at[a] - bbox[a]) / step >= 18_446_744_073_709_551_616.0
        })
    }
}

/// One `add` of `t_hash::ht_voxels` between two states: the item is entered once in every voxel
/// that its tolerance reaches and in no other, the list the caller gets is of those voxels, and
/// nothing before it moved. Answers whether the pin leaves one of those voxels out, or puts the
/// item in another one because its cast wraps.
fn placed_where_it_reaches(
    before: &VoxelState<'_>,
    (_, ints, _, _): &VoxelRec,
    after: &VoxelState<'_>,
) -> Result<bool, String> {
    let from = before.items.len();
    let same = before.items == after.items[..from]
        && (before.links.iter().zip(after.links)).all(|(b, a)| b[2..] == a[2..]);
    if !same {
        return Err("an add changed the items before it".to_owned());
    }
    if from == after.items.len() {
        return Ok(false);
    }
    let Some(reached) = after.reached(from) else {
        return Err("an add placed an item in a model with no box".to_owned());
    };
    let new: Vec<usize> = after.links[from..].iter().map(|l| l[2]).collect();
    let [nx, ny, _] = after.dims;
    let at = |v: usize| [v % nx, v / nx % ny, v / (nx * ny)];
    let within = |v: usize, k: usize| (0..3).all(|a| reached[a][k].contains(&at(v)[a]));
    let wrong = |what: &str| Err(format!("{:?} is in {new:?}: {what}", after.items[from]));
    let mut once = new.clone();
    once.sort_unstable();
    once.dedup();
    if once.len() != new.len() || after.items[from..].iter().any(|i| *i != after.items[from]) {
        return wrong("one voxel twice, or two items");
    }
    if new.iter().any(|&v| !within(v, 1)) {
        return wrong("a voxel it does not reach");
    }
    if (0..after.heads.len()).any(|v| within(v, 0) && !new.contains(&v)) {
        return wrong("not every voxel it reaches");
    }
    if ints[0] != new[0] || (ints.len() > 1 && ints[1..] != new) {
        return wrong("another voxel or list is answered");
    }
    let pins = after.pins(from, at(new[0])).unwrap_or_default();
    Ok(after.past_the_cast(from) || new.iter().any(|&v| !pins.contains(&at(v))))
}

/// One search of `t_hash::ht_voxels` in `state`: its record is the limit, whether the gaps are
/// counted, the number of buckets asked for and those (`usize::MAX`: all), then the answer. The
/// pairs are exactly those of two items with entries in one of these buckets, not both under the
/// limit, nearer than the sum of their tolerances, each once; every comparison is counted; and
/// only a bucket that the model does not have is refused.
fn pairs_are_all_the_near_ones(
    state: &VoxelState<'_>,
    (_, ints, _, err): &VoxelRec,
) -> Result<(), String> {
    use std::collections::BTreeSet;
    let (limit, counted) = (ints[0], ints[1] == 1);
    let every: Vec<usize> = (0..state.heads.len()).collect();
    let (asked, answer) = match ints[2] {
        usize::MAX => (&every[..], &ints[3..]),
        n => ints[3..].split_at(n),
    };
    let known = asked.iter().all(|b| *b < state.heads.len());
    if err.is_some() || !known {
        return if err.is_some() && !known {
            Ok(())
        } else {
            Err(format!("a search of the buckets {asked:?} answers {err:?}"))
        };
    }
    let (mut near, mut compared) = (BTreeSet::new(), 0);
    for &bucket in asked {
        let live = |l: &&[usize; 6]| l[2] == bucket && l[5] == 0;
        let entries: Vec<_> = state.links.iter().filter(live).collect();
        for (n, l) in entries.iter().enumerate() {
            for k in &entries[..n] {
                if limit != usize::MAX && l[4] < limit && k[4] < limit {
                    continue;
                }
                compared += 1;
                let ((a, p), (b, q)) = (state.items[l[3]], state.items[k[3]]);
                let Some((p, q)) = p.zip(q) else {
                    return Err(format!("bucket {bucket} holds an item with no place"));
                };
                let gap_sq: f64 = (0..3).map(|k| (p[k] - q[k]) * (p[k] - q[k])).sum();
                if gap_sq < (p[3] + q[3]) * (p[3] + q[3]) {
                    near.insert((a.min(b), a.max(b)));
                }
            }
        }
    }
    let (pairs, gaps) = answer.split_at(answer.len() - 11);
    let (first, second) = pairs.split_at(pairs.len() / 2);
    let item = |i: usize| state.items[i].0;
    let given: Vec<_> = (first.iter().zip(second))
        .map(|(&i, &j)| (item(i).min(item(j)), item(i).max(item(j))))
        .collect();
    let set: BTreeSet<_> = given.iter().copied().collect();
    if set != near || set.len() != given.len() {
        return Err(format!("the pairs {given:?} are given, {near:?} are near"));
    }
    if gaps.iter().sum::<usize>() != if counted { compared } else { 0 } {
        return Err(format!("{gaps:?} counts {compared} comparisons"));
    }
    Ok(())
}

/// The voxel model, where scx and the pin disagree for one of four reasons (each checked
/// against its truth, whichever applies).
///
/// A box that reaches the end of the `f64` range: the voxel grid's ends `min + i * step`
/// round past it. The pin stores those ends as infinity (the last voxel of the box itself among
/// them); an extent's ends are finite in scx, so its last voxel closes on the box's max and a
/// voxel past the counts with an end past the range has no box. The check holds scx to finite
/// numbers throughout.
///
/// A point before the box's near side (TV14b, 83 section 9): the pin casts the negative
/// position to `unsigned long` (undefined; the reference build wraps it to a huge index) and
/// puts the point in the last voxel of that axis; the true voxel is the first. The box runs
/// between the origin and `scale` on each axis, and a kind-4 record starts its numbers with the point, so the check
/// holds scx to index 0 on every axis where the point is below the box. The pin puts such a
/// point in the first voxel from 0c0da31e54 (#33810), so only older pins disagree here.
/// `bug:point-before-voxel-grid-goes-to-last-cell`.
///
/// A point 2^64 voxels or more past the box: the pin's cast wraps and puts it in the first voxel;
/// it is in the last. The same entry.
///
/// An item whose tolerance reaches a voxel across an edge or a corner, or both sides of its
/// own: the pin does not enter it there, and so loses pairs; scx enters it in every voxel that
/// the tolerance reaches. The check holds every add to exactly those voxels, worked out from the
/// recorded box, every state to whole chains and every search to all the pairs that its buckets
/// and limit have in the state before it. What a removal, a resize and a voxel query answer is
/// not worked out here: the exact inputs hold those to the pin. An input that disagrees has an item of these two kinds or a box near the end of the `f64` range, else the difference is
/// another one. `bug:voxel-corner-pair-lost`.
pub fn ht_voxels() -> PinDefect<(usize, [f64; 3], f64), Vec<VoxelRec>> {
    PinDefect {
        reason: "the pin's voxel boxes at the end of the f64 range have infinite ends, it maps a point before the box to the last voxel and one 2^64 voxels past it to the first, and it enters no item across a voxel's edge or corner",
        applies: Applies::Disagreeing,
        check: |(_, _, scale), r| {
            // The voxel queries go up to 70 steps past the box.
            let mut explained = !(scale * 71.0).is_finite();
            for w in r.windows(3).filter(|w| w[0].0 == 255) {
                let (before, after) = (VoxelState::of(&w[0]), VoxelState::of(&w[2]));
                after.chains()?;
                match w[1].0 {
                    1 if w[1].3.is_none() => {
                        explained |= placed_where_it_reaches(&before, &w[1], &after)?;
                    }
                    1 => {
                        let voxels: usize = before.dims.iter().product();
                        if voxels != 0 || before.items != after.items {
                            return Err("an add is refused in a model with voxels".to_owned());
                        }
                    }
                    3 => pairs_are_all_the_near_ones(&before, &w[1])?,
                    _ => {}
                }
            }
            if !explained {
                return Err("no item reaches a voxel that the pin leaves out".to_owned());
            }
            // The box runs between 0 and `scale` on every axis.
            let near = scale.min(0.0);
            for rec in r {
                let (kind, ints, nums, err) = rec;
                // A kind-4 record's first three numbers are the queried point.
                let boxes = if *kind == 4 { &nums[3..] } else { &nums[..] };
                if let Some(x) = boxes.iter().find(|x| !x.is_finite()) {
                    return Err(format!("scx records {x}"));
                }
                if *kind == 4 {
                    let hit_len = ints.len() - 1 - if err.is_none() { 3 } else { 0 };
                    if hit_len == 4 {
                        for a in 0..3 {
                            if nums[a] < near && ints[2 + a] != 0 {
                                return Err(format!(
                                    "scx maps the point {:?} to voxel {} on axis {a}, not 0",
                                    &nums[..3],
                                    ints[2 + a]
                                ));
                            }
                        }
                    }
                }
            }
            Ok(())
        },
    }
}

// ---- scx-p21 against solidcore-record's Part 21 reader (`t_p21`) ---------------------------
//
// Each predicate reads the DATA section's text (the pools have no strings or comments that
// could hide the construct). The clauses are those of ISO 10303-21:2016.

use crate::t_p21::{
    EMPTY_COMPLEX, ENUM_DASH, LOWER_HEX, PAGE_LATIN, TYPED_MANY, TYPED_NONE, Text, XRead,
};
use scx_p21::{P21Error, Param, Refusal, Syntax};

/// scx's refusal cause, through any `Within` chain.
fn syntax_cause(r: &XRead) -> Option<&Syntax> {
    match r.0.as_ref().err().map(P21Error::innermost) {
        Some(P21Error::Refused(Refusal::Syntax { cause, .. })) => Some(cause),
        _ => None,
    }
}

/// `#1`'s first parameter, as scx read it.
fn first_param(r: &XRead) -> Result<&Param, String> {
    let parsed = r.0.as_ref().map_err(|e| format!("scx refused: {e}"))?;
    parsed
        .exchange
        .get(1)
        .and_then(|e| e.params().first())
        .ok_or_else(|| "scx read no #1 with a parameter".to_owned())
}

/// The number of values in each typed parameter `KEYWORD(...)` inside a record's
/// parameters (a keyword directly before `(` at depth 1 or more).
fn typed_arities(body: &str) -> Vec<usize> {
    let b = body.as_bytes();
    let mut out = Vec::new();
    let mut depth = 0usize;
    for (i, &c) in b.iter().enumerate() {
        match c {
            b'(' => {
                let keyword = i > 0 && b[i - 1].is_ascii_alphabetic();
                if keyword && depth >= 1 {
                    // count the values up to the matching parenthesis
                    let (mut d, mut commas, mut empty) = (0usize, 0usize, true);
                    for &k in &b[i + 1..] {
                        match k {
                            b'(' => d += 1,
                            b')' if d == 0 => break,
                            b')' => d -= 1,
                            b',' if d == 0 => commas += 1,
                            _ => {}
                        }
                        empty = false;
                    }
                    out.push(if empty { 0 } else { commas + 1 });
                }
                depth += 1;
            }
            b')' => depth = depth.saturating_sub(1),
            b';' => depth = 0,
            _ => {}
        }
    }
    out
}

/// `#n=();`: a complex instance with no records.
///
/// §5.5 `SUBSUPER_RECORD = "(" SIMPLE_RECORD_LIST ")"`, `SIMPLE_RECORD_LIST = SIMPLE_RECORD
/// { SIMPLE_RECORD }`: at least one record. The true reading is a refusal; scx refuses with
/// `Syntax::ExpectedKeyword` at the `)`. The pin accepts an instance with no records.
/// `bug:part21-grammar-accepted-or-garbled`.
pub fn p21_empty_complex() -> PinDefect<(Text<EMPTY_COMPLEX>,), XRead> {
    PinDefect {
        reason: "the pin reads an empty complex instance",
        applies: Applies::Inputs(|(t,)| t.0.replace(' ', "").contains("=();")),
        check: |_, r| match syntax_cause(r) {
            Some(Syntax::ExpectedKeyword) => Ok(()),
            _ => Err(format!("§5.5 needs a record; scx: {:?}", r.0)),
        },
    }
}

/// `B(1,2)` as a parameter: a typed parameter with more than one value.
///
/// §5.5 `TYPED_PARAMETER = KEYWORD "(" PARAMETER ")"`: exactly one parameter (a list is one).
/// The true reading is a refusal; scx refuses with `Syntax::TypedArity`. The pin accepts
/// and keeps every value.
/// `bug:part21-grammar-accepted-or-garbled`.
pub fn p21_typed_many() -> PinDefect<(Text<TYPED_MANY>,), XRead> {
    PinDefect {
        reason: "the pin reads a typed parameter of several values",
        applies: Applies::Inputs(|(t,)| typed_arities(t.0).iter().any(|&n| n > 1)),
        check: |_, r| match syntax_cause(r) {
            Some(Syntax::TypedArity(_)) => Ok(()),
            _ => Err(format!("§5.5 allows one value; scx: {:?}", r.0)),
        },
    }
}

/// `B()` as a parameter: a typed parameter with no value.
///
/// The same clause as [`p21_typed_many`]: one parameter, so none is a syntax error. scx
/// refuses with `Syntax::TypedArity`; the pin accepts a typed value with no values.
/// `bug:part21-grammar-accepted-or-garbled`.
pub fn p21_typed_none() -> PinDefect<(Text<TYPED_NONE>,), XRead> {
    PinDefect {
        reason: "the pin reads a typed parameter of no value",
        applies: Applies::Inputs(|(t,)| typed_arities(t.0).contains(&0)),
        check: |_, r| match syntax_cause(r) {
            Some(Syntax::TypedArity(_)) => Ok(()),
            _ => Err(format!("§5.5 needs one value; scx: {:?}", r.0)),
        },
    }
}

/// `.A-B.`: an enumeration value with a `-`.
///
/// §5.4 `ENUMERATION = "." UPPER { UPPER | DIGIT } "."` (with `_` among the upper-case
/// characters, §5.3), and §6.4.5: no `-`. The true reading is a refusal; scx refuses with
/// `Syntax::BadEnumeration`. The pin reads `A-B`.
/// `bug:part21-grammar-accepted-or-garbled`.
pub fn p21_enum_dash() -> PinDefect<(Text<ENUM_DASH>,), XRead> {
    PinDefect {
        reason: "the pin reads an enumeration with a dash",
        applies: Applies::Inputs(|(t,)| {
            t.0.split('.').skip(1).step_by(2).any(|tok| {
                tok.contains('-')
                    && tok.bytes().all(|c| {
                        c.is_ascii_uppercase() || c.is_ascii_digit() || c == b'_' || c == b'-'
                    })
            })
        }),
        check: |_, r| match syntax_cause(r) {
            Some(Syntax::BadEnumeration) => Ok(()),
            _ => Err(format!("§6.4.5 has no '-'; scx: {:?}", r.0)),
        },
    }
}

/// `'\PA\\S\a'`: a string with a `\PA\` page directive.
///
/// §6.4.3.3: `\PA\` is a directive, not text; it selects ISO 8859-1 for the `\S\`
/// directives that follow, and `\S\c` is the character at `c`'s code plus 0x80 in that
/// part: `\S\a` is 0x61 + 0x80 = 0xE1, `á`. The pin does not read the page directive and
/// keeps the string's text raw (`\PA\\S\a`, and `\PA\abc` for `abc`); scx reads `á` and
/// `abc`. The check decodes the string independently: Latin-1 is
/// the first 256 code points, so the character is `char::from(c + 0x80)`.
/// `bug:part21-grammar-accepted-or-garbled`.
pub fn p21_page_latin() -> PinDefect<(Text<PAGE_LATIN>,), XRead> {
    PinDefect {
        reason: "the pin keeps a \\PA\\ string raw",
        applies: Applies::Inputs(|(t,)| t.0.contains(r"\PA\")),
        check: |(t,), r| {
            let raw = t.0.split('\'').nth(1).ok_or("no string in the input")?;
            let mut truth = String::new();
            let mut rest = raw;
            while !rest.is_empty() {
                if let Some(r) = rest.strip_prefix(r"\PA\") {
                    rest = r;
                } else if let Some(r) = rest.strip_prefix(r"\S\") {
                    let c = r.bytes().next().ok_or("\\S\\ at the end")?;
                    truth.push(char::from(c + 0x80));
                    rest = &r[1..];
                } else {
                    let c = rest.chars().next().unwrap();
                    truth.push(c);
                    rest = &rest[c.len_utf8()..];
                }
            }
            match first_param(r)? {
                Param::Str(s) if *s == truth => Ok(()),
                p => Err(format!("§6.4.3.3 gives {truth:?}; scx: {p:?}")),
            }
        },
    }
}

/// `"0f"`: a binary with lower-case hexadecimal digits.
///
/// §5.4 `BINARY = """" ("0" | "1" | "2" | "3") { HEX } """"`, `HEX` being `0`-`9` and
/// `A`-`F` (§5.3, §6.4.6): lower case is outside the grammar. Both readers accept it
/// (leniency kept for real files); scx normalises the digits to upper case, so the value
/// it holds (and writes back) is valid, while the pin keeps `0f`. The check: scx holds the
/// input's digits upper-cased.
/// `bug:part21-hex-case`.
pub fn p21_lower_hex() -> PinDefect<(Text<LOWER_HEX>,), XRead> {
    PinDefect {
        reason: "the pin keeps lower-case hex in a binary",
        applies: Applies::Inputs(|(t,)| {
            t.0.split('"')
                .nth(1)
                .is_some_and(|h| h.bytes().any(|c| c.is_ascii_lowercase()))
        }),
        check: |(t,), r| {
            let hex = t.0.split('"').nth(1).ok_or("no binary in the input")?;
            match first_param(r)? {
                Param::Binary(b) if *b == hex.to_ascii_uppercase() => Ok(()),
                p => Err(format!(
                    "the digits upper-cased are {:?}; scx: {p:?}",
                    hex.to_ascii_uppercase()
                )),
            }
        },
    }
}

// ---- scx-nurbs (t_nurbs) ----------------------------------------------------------------

use crate::t_nurbs::{At, Hom};
use scx_testkit::Rat;
use scx_testkit::nurbs as tk;

/// The two pieces of a split Bezier curve.
type Pieces = Option<[Vec<[f64; 3]>; 2]>;

fn tk_side(above: bool) -> tk::Side {
    if above {
        tk::Side::Above
    } else {
        tk::Side::Below
    }
}

/// The largest coordinate of the control points, at least 1: the scale of every point the
/// curve passes through.
fn hull_scale(a: &At) -> f64 {
    a.curve
        .points
        .iter()
        .flatten()
        .fold(1.0_f64, |m, x| m.max(x.abs()))
}

/// The larger of two differences, a NaN difference counting as infinite.
fn worst(m: f64, d: f64) -> f64 {
    if d.is_nan() { f64::INFINITY } else { m.max(d) }
}

/// The largest coordinate difference of two point lists of the same length.
fn max_diff(a: &[[f64; 3]], b: &[[f64; 3]]) -> f64 {
    a.iter()
        .zip(b)
        .flat_map(|(p, q)| p.iter().zip(q).map(|(x, y)| (x - y).abs()))
        .fold(0.0, worst)
}

/// `scx` is within `tol` of `truth`, and no further from it than the pin's `pin` (when the
/// pin answered) by more than `tol / 8`.
fn closest(
    what: &str,
    scx: &[[f64; 3]],
    pin: Option<&[[f64; 3]]>,
    truth: &[[f64; 3]],
    tol: f64,
) -> Result<(), String> {
    if scx.len() != truth.len() {
        return Err(format!(
            "{what}: {} values, the truth has {}",
            scx.len(),
            truth.len()
        ));
    }
    let e = max_diff(scx, truth);
    if e > tol {
        return Err(format!("{what}: {e:e} from the truth (tolerance {tol:e})"));
    }
    if let Some(p) = pin.filter(|p| p.len() == truth.len()) {
        let ep = max_diff(p, truth);
        if e > ep + tol / 8.0 {
            return Err(format!("{what}: {e:e} from the truth, the pin {ep:e}"));
        }
    }
    Ok(())
}

/// The first interior knot of `a`'s curve repeated `p + 1` times: a break, where the curve
/// is two curves (`Knots::Multiple` makes some).
fn break_knot(a: &At) -> Option<f64> {
    let k = &a.curve.knots;
    k.iter()
        .copied()
        .filter(|&u| u > 0.0 && u < 1.0)
        .find(|&u| k.iter().filter(|&&x| x == u).count() > a.curve.degree)
}

/// Where `a`'s curve has a break: `Some` of whether scx's refusal is right. scx refuses to
/// build a curve with an interior knot of multiplicity `p + 1` (04, 11-27 scx-nurbs ruling
/// 2: every curve is C0, a break is a split); the pin's `Curve::new` checks only for empty
/// inputs and builds it, though its own `KnotVector::validate` refuses those knots. The
/// truth: the exact curve's limits from either side of the knot differ, so the data is not
/// one continuous curve, and scx answered `None`.
fn break_refused(a: &At, scx_answered: bool) -> Option<Result<(), String>> {
    let u = break_knot(a)?;
    Some((|| {
        if scx_answered {
            return Err(format!("scx built a curve with a break at {u}"));
        }
        let truth = a.curve.exact().map_err(|e| format!("{e:?}"))?;
        let below = truth
            .point(u, tk::Side::Below)
            .map_err(|e| format!("{e:?}"))?;
        let above = truth
            .point(u, tk::Side::Above)
            .map_err(|e| format!("{e:?}"))?;
        if below.rounded == above.rounded {
            return Err(format!("the exact curve is continuous at the break {u}"));
        }
        Ok(())
    })())
}

/// `NurbsCurve::insert_knot` where scx and the pin disagree: curves with a break, which scx
/// does not build ([`break_refused`]).
/// `bug:spline-split-across-a-break`.
pub fn nurbs_insert_knot() -> PinDefect<(At, usize), Option<Hom>> {
    PinDefect {
        reason: "the pin builds a curve across a knot of multiplicity p + 1",
        applies: Applies::Disagreeing,
        check: |(a, _), r| {
            break_refused(a, r.is_some()).unwrap_or_else(|| Err("no break".to_owned()))
        },
    }
}

/// `NurbsCurve::split` where scx and the pin disagree: curves with a break, as
/// [`nurbs_insert_knot`].
/// `bug:spline-split-across-a-break`.
pub fn nurbs_split() -> PinDefect<(At,), Option<[Hom; 2]>> {
    PinDefect {
        reason: "the pin builds a curve across a knot of multiplicity p + 1",
        applies: Applies::Disagreeing,
        check: |(a,), r| {
            break_refused(a, r.is_some()).unwrap_or_else(|| Err("no break".to_owned()))
        },
    }
}

/// `NurbsCurve::point` where scx and the pin disagree: at the ends of the domain.
///
/// The pin's `crv_eval` refuses `u = U[p]` and `u = U[n+1]` (`basis_eval` errs there, and the
/// upstream caller evaluated the end control points itself); scx's span search is exact and
/// the ends evaluate. The check: scx's point is within `4 eps` of the hull's scale of the
/// exact point (`scx_testkit::nurbs::Curve`, rationals). (Its "no further than the pin's"
/// went with the live pin, 80 QK12b: the truth's bound is the test.) Also curves with a
/// break, which scx does not build ([`break_refused`]).
/// `bug:spline-limits-narrower`.
pub fn nurbs_point() -> PinDefect<(At, bool), Option<[f64; 3]>> {
    PinDefect {
        reason: "the pin's crv_eval refuses the ends of the domain",
        applies: Applies::Disagreeing,
        check: |(a, above), r| {
            if let Some(refused) = break_refused(a, r.is_some()) {
                return refused;
            }
            let truth = a.curve.exact().map_err(|e| format!("{e:?}"))?;
            let want = truth
                .point(a.u, tk_side(*above))
                .map_err(|e| format!("{e:?}"))?
                .rounded;
            let got = r.ok_or("scx refused")?;
            let tol = 4.0 * f64::EPSILON * hull_scale(a);
            closest("point", &[got], None, &[want], tol)
        },
    }
}

/// `NurbsCurve::derivs` (orders 0 to 5) where scx and the pin disagree past `Tol::DEFAULT`:
/// a component far smaller than the others in a high derivative of a rational curve, where
/// both carry the cancellation of the quotient rule and land a few ulps of the largest
/// component apart (2 inputs). The check: each order of scx's is within `1e-12 * 10^k`
/// of the largest component of the exact derivatives (the pin clause went with the live pin,
/// 80 QK12b). Also curves with a break, which scx does not build ([`break_refused`]).
/// `bug:rounding-of-spline-derivatives`.
pub fn nurbs_derivs() -> PinDefect<(At, bool), Option<Vec<[f64; 3]>>> {
    PinDefect {
        reason: "the pin and scx round a cancelling high derivative differently",
        applies: Applies::Disagreeing,
        check: |(a, above), r| {
            if let Some(refused) = break_refused(a, r.is_some()) {
                return refused;
            }
            let truth = a.curve.exact().map_err(|e| format!("{e:?}"))?;
            let want = truth
                .derivs(a.u, tk_side(*above), 5)
                .map_err(|e| format!("{e:?}"))?;
            let got = r.as_ref().ok_or("scx refused")?;
            for (k, w) in want.iter().enumerate() {
                let scale = w.rounded.iter().fold(hull_scale(a), |m, x| m.max(x.abs()));
                let tol = 1e-12 * [1.0, 1e1, 1e2, 1e3, 1e4, 1e5][k] * scale;
                closest(&format!("order {k}"), &got[k..=k], None, &[w.rounded], tol)?;
            }
            Ok(())
        },
    }
}

/// `NurbsCurve::elevate` against the exact elevation, on every input (80 QK12b: was against
/// the pin, with this check on its disagreeing inputs): curves with knots a few ulps apart
/// (`Knots::Clustered`). A5.9 removes each inserted knot by solving to a fixed middle
/// equation, extrapolating across the neighbouring spans and multiplying the rounding by
/// their length ratio (about 1e16): the pin's weights come out zero or negative, or its
/// points far off, 2 to 1e32 from the exact elevation. scx drops the equation that bounds
/// the rounding least and answers the exact elevation to rounding (`scx-nurbs`' truth test
/// `elevation_at_degree_15_keeps_the_exact_curve`); it refuses (`NurbsError::Unstable`)
/// only where that bound passes `scx_num::consts::ELEVATION_ERROR`, which no input here
/// reaches.
///
/// The check: where scx answers, its curve is the exact elevation (knots equal, homogeneous
/// points within `1e-12` of the hull's scale); it does not refuse (the pin's answer, which
/// once excused a refusal, is no longer called, 80 QK12b). Also curves with a break, which
/// scx does not build ([`break_refused`]).
/// `bug:spline-degree-raise-unstable`.
pub fn nurbs_elevate_exact() -> crate::harness::Law<(At, usize), Option<Hom>> {
    crate::harness::Law {
        reason: "the exact elevation (rational arithmetic), to rounding",
        panics: |_| false,
        check: |(a, times), r| {
            if let Some(refused) = break_refused(a, r.is_some()) {
                return refused;
            }
            let t = times % 4;
            let Ok(want) = a.curve.exact().and_then(|c| c.elevate(t)) else {
                return match r {
                    None => Ok(()),
                    Some(_) => Err("scx answered where the exact elevation refuses".to_owned()),
                };
            };
            let want = want.rounded();
            let hom: Vec<[f64; 4]> = match &want.weights {
                None => want
                    .points
                    .iter()
                    .map(|p| [p[0], p[1], p[2], 1.0])
                    .collect(),
                Some(w) => want
                    .points
                    .iter()
                    .zip(w)
                    .map(|(p, &w)| [w * p[0], w * p[1], w * p[2], w])
                    .collect(),
            };
            let scale = hull_scale(a);
            let off = |(k, p): &Hom| {
                if *k != want.knots || p.len() != hom.len() {
                    return f64::INFINITY;
                }
                p.iter()
                    .zip(&hom)
                    .flat_map(|(x, y)| x.iter().zip(y).map(|(a, b)| (a - b).abs()))
                    .fold(0.0, worst)
            };
            match r {
                Some(x) if off(x) <= 1e-12 * scale => Ok(()),
                Some(x) => Err(format!("scx is {:e} from the exact elevation", off(x))),
                None => Err("scx refused".to_owned()),
            }
        },
    }
}

/// `x^n` by repeated multiplication.
fn ipow(x: f64, n: usize) -> f64 {
    (0..n).fold(1.0, |a, _| a * x)
}

/// `C(n, k)` exactly, in integers.
fn binomial_exact(n: usize, k: usize) -> u128 {
    if k > n {
        return 0;
    }
    (1..=k as u128).fold(1, |c, i| c * (n as u128 - k as u128 + i) / i)
}

/// `bezier::binomial(n, k)` for `n` from 18 (the pin's table has 18 rows) or `k > n`.
///
/// The pin reads an 18-row Pascal triangle and errs outside it, which limits its Bezier
/// elevation to degree 17; scx computes the coefficient exactly in integers (`None` only
/// above `2^53`, past every degree it supports). `C(n, k)` is `0` for `k > n`. The check:
/// scx's value is the exact integer.
/// `bug:spline-limits-narrower`.
pub fn nurbs_binomial() -> PinDefect<(usize, usize), Option<f64>> {
    PinDefect {
        reason: "the pin's 18-row Pascal table",
        applies: Applies::Inputs(|(n, k)| n % 40 >= 18 || k % 40 > n % 40),
        check: |(n, k), r| {
            let want = binomial_exact(n % 40, k % 40);
            match r {
                Some(v) if *v == want as f64 => Ok(()),
                r => Err(format!("C({}, {}) is {want}; scx {r:?}", n % 40, k % 40)),
            }
        },
    }
}

/// `Rat` of a finite double.
fn rat(x: f64) -> Result<Rat, String> {
    Rat::from_f64(x).ok_or_else(|| format!("{x} is not finite"))
}

/// `bezier::bernstein(n, i, u)` for `i > n`, a finite `u` outside `[0, 1]`, or a NaN `u`.
///
/// The pin errs for the first two (`NL_IND_ERR`, `NL_PAR_ERR`); `B[i, n]` is `0` for `i > n`,
/// and the polynomial `C(n, i) u^i (1 - u)^(n - i)` is defined for every `u` (a Bezier curve
/// extended past its ends). For a NaN `u` the pin returns NaN as a value; scx refuses every
/// non-finite `u` with `ParameterNotFinite`, as it does for infinities, where the pin refuses
/// too. The check: for a non-finite `u`, that scx refused; otherwise scx's value against the exact rational
/// value, to `4 n eps (|u| + |1 - u|)^n`, the forward error bound of A1.2's recursion.
/// `bug:spline-limits-narrower`.
pub fn nurbs_bernstein() -> PinDefect<(usize, usize, f64), Option<f64>> {
    PinDefect {
        reason: "the pin refuses i > n and u outside [0, 1], and returns NaN for a NaN u",
        applies: Applies::Inputs(|(n, i, u)| {
            i % 17 > n % 17 || u.is_nan() || (u.is_finite() && !(0.0..=1.0).contains(u))
        }),
        check: |(n, i, u), r| {
            let (n, i) = (n % 17, i % 17);
            if !u.is_finite() {
                return match r {
                    None => Ok(()),
                    Some(v) => Err(format!("scx answered {v} for the parameter {u}")),
                };
            }
            let got = r.ok_or("scx refused")?;
            if i > n {
                return if got == 0.0 {
                    Ok(())
                } else {
                    Err(format!("B[{i}, {n}] is 0; scx {got}"))
                };
            }
            let bound = 4.0 * n as f64 * f64::EPSILON * ipow(u.abs() + (1.0 - u).abs(), n);
            let (ur, vr) = (rat(*u)?, &Rat::one() - &rat(*u)?);
            let mut want = Rat::from(binomial_exact(n, i) as i64);
            for _ in 0..i {
                want = &want * &ur;
            }
            for _ in i..n {
                want = &want * &vr;
            }
            let w = want.to_f64();
            if !bound.is_finite() || (got - w).abs() <= bound.max(f64::MIN_POSITIVE) {
                Ok(())
            } else {
                Err(format!(
                    "B[{i}, {n}]({u}) is {w:e}; scx {got:e}, bound {bound:e}"
                ))
            }
        },
    }
}

/// `bezier::split(points, u)` for `u` outside `[0, 1]`.
///
/// The pin errs (`NL_PAR_ERR`); scx's de Casteljau extends the curve, which is the
/// subdivision of the polynomial at `u` (the left piece runs from `0` to `u`). The check: the
/// pieces against an exact de Casteljau in rationals, to `4 n eps (|u| + |1 - u|)^n` of the
/// points' scale.
/// `bug:spline-limits-narrower`.
pub fn nurbs_bezier_split() -> PinDefect<(At,), Pieces> {
    PinDefect {
        reason: "the pin's Bezier split refuses u outside [0, 1]",
        applies: Applies::Inputs(|(a,)| !(0.0..=1.0).contains(&a.u)),
        check: |(a,), r| {
            let [l, rt] = r.as_ref().ok_or("scx refused")?;
            let n = a.curve.points.len() - 1;
            let (ur, vr) = (rat(a.u)?, &Rat::one() - &rat(a.u)?);
            let mut work: Vec<[Rat; 3]> = a
                .curve
                .points
                .iter()
                .map(|p| p.map(|x| rat(x).unwrap()))
                .collect();
            let mut left = vec![work[0].clone()];
            let mut right = vec![work[n].clone()];
            for k in 1..=n {
                for i in 0..=n - k {
                    let next: [Rat; 3] =
                        std::array::from_fn(|c| &(&vr * &work[i][c]) + &(&ur * &work[i + 1][c]));
                    work[i] = next;
                }
                left.push(work[0].clone());
                right.push(work[n - k].clone());
            }
            right.reverse();
            let round = |v: &[[Rat; 3]]| {
                v.iter()
                    .map(|p| p.clone().map(|x| x.to_f64()))
                    .collect::<Vec<_>>()
            };
            let tol = 4.0
                * n.max(1) as f64
                * f64::EPSILON
                * ipow(a.u.abs() + (1.0 - a.u).abs(), n)
                * hull_scale(a);
            closest("left", l, None, &round(&left), tol)?;
            closest("right", rt, None, &round(&right), tol)
        },
    }
}

// ---- scx-algo's pseudo box against solidcore's `SmPseudoBox` (`t_pbox`) --------------------

use crate::t_pbox::{BoxR, ProjR};
type XV3 = scx_num::vector3d::Vec3;
type XIv = scx_num::extent1d::Extent1d;
type BoxParts = ([XV3; 3], [XIv; 3]);
type BasisR = Option<([XV3; 3], bool)>;
type LineR = Option<scx_num::Result<(&'static str, Vec<f64>)>>;
type HullR = Option<Option<BoxParts>>;
type ExpandR = Option<Option<(Option<BoxParts>, BoxParts)>>;

/// `BoxBasis::new` (the pin's `SetBasis` then `InvertAbsolute`'s determinant test) of
/// vectors with a component not finite.
///
/// Such vectors span no box: a NaN component has no value, and an infinite one has no
/// direction once unitised (`inf / inf`). The pin's `SetBasis` compares the determinant
/// with `<`, which NaN passes, and its `InvertAbsolute` divides on, so it keeps a basis of
/// NaN vectors. scx refuses the basis (`None`). The check: `None` for every such input.
/// `bug:non-finite-input-answered`.
pub fn pb_basis() -> PinDefect<(V, V, V), BasisR> {
    PinDefect {
        reason: "the pin keeps a basis of vectors that are not finite",
        applies: Applies::Inputs(|(a, b, c)| !(finite(a) && finite(b) && finite(c))),
        check: |_, r| match r {
            None => Ok(()),
            Some(b) => Err(format!("vectors not finite span no box, not {b:?}")),
        },
    }
}

/// `PseudoBox::intersect_line` of a line through a point, or along a direction, that is not
/// finite: no line, so no clip is defined. scx refuses it (`InvalidInput`); the pin clips
/// its NaN parameters on and answers a miss or a hit (as [`e3_intersect_line`] for boxes
/// on the axes). The check: refused, or no box at all.
/// `bug:non-finite-input-answered`.
pub fn pb_intersect_line() -> PinDefect<(BoxR, V, V), LineR> {
    PinDefect {
        reason: "the pin clips an undefined line",
        applies: Applies::Inputs(|(_, p, v)| !(finite(p) && finite(v))),
        check: |(b, _, _), r| match r {
            None if crate::t_pbox::xbox(b).is_none() => Ok(()),
            _ => refused_line(r),
        },
    }
}

/// The corners of `r` on its unit basis vectors.
fn pb_corners(r: &BoxR) -> Vec<V> {
    let u = r.b.map(direction);
    let mut out = Vec::with_capacity(8);
    for k in 0..8 {
        let mut c = [0.0; 3];
        for (i, ui) in u.iter().enumerate() {
            c = add3(c, scale3(*ui, r.i[i][(k >> i) & 1]));
        }
        out.push(c);
    }
    out
}

/// Whether the perspective image of `r` from `p.e` onto the plane through `p.p` along `p.n`
/// is unbounded, with slack around each boundary: the eye on the view plane (every ray
/// meets the plane at the eye or nowhere), or the box reaching the plane through the eye
/// parallel to the view plane.
fn pb_perspective_unbounded(r: &BoxR, p: &ProjR) -> bool {
    let n = direction(p.n);
    if pb_along_view_plane(sub3(p.p, p.e), n) {
        return true;
    }
    let sides: Vec<f64> = pb_corners(r)
        .into_iter()
        .map(|c| {
            let d = sub3(c, p.e);
            if pb_along_view_plane(d, n) {
                0.0
            } else {
                far_dot3(d, n).signum()
            }
        })
        .collect();
    !(sides.iter().all(|&s| s > 0.0) || sides.iter().all(|&s| s < 0.0))
}

/// Whether the step `d` is square to the unit normal `n`, with slack.
fn pb_along_view_plane(d: V, n: V) -> bool {
    far_dot3(d, n).abs() <= 1e-9 * (1.0 + len3(d))
}

/// Whether the pin's box of the perspective image of `r` is undefined: the image is
/// ([`pb_perspective_unbounded`]), or a basis vector at the plane's point is seen along a ray
/// parallel to the plane (its image is at infinity).
fn pb_perspective_undefined(r: &BoxR, p: &ProjR) -> bool {
    let n = direction(p.n);
    pb_perspective_unbounded(r, p)
        || r.b
            .iter()
            .any(|b| pb_along_view_plane(add3(sub3(p.p, p.e), direction(*b)), n))
}

/// The widest gap between the true images of `a` and `b`, and the size of their coordinates.
/// It is negative for images with a common inside, and `None` where an image is unbounded.
///
/// A corner's image has two coordinates square to the normal: its own ones in a parallel
/// projection, those of its ray from the eye at the depth 1 in a perspective. A turn about an
/// axis keeps the height along it, so there the height is the one coordinate (scx does not
/// look at the distance from the axis). An image is the convex hull of the corners' images,
/// and two hulls in the plane are apart along the line through two of the corners' images or
/// square to it.
fn pb_image_gap(a: &BoxR, b: &BoxR, p: &ProjR) -> Option<(f64, f64)> {
    if p.kind == 1 && (pb_perspective_unbounded(a, p) || pb_perspective_unbounded(b, p)) {
        return None;
    }
    let n = direction(p.n);
    let least = (0..3).min_by(|&i, &j| n[i].abs().total_cmp(&n[j].abs()))?;
    let mut e = [0.0; 3];
    e[least] = 1.0;
    let u = direction(cross3(n, e));
    let v = cross3(n, u);
    let image = |c: V| match p.kind {
        0 => [dot3(c, u), dot3(c, v)],
        1 => {
            let d = sub3(c, p.e);
            [dot3(d, u) / dot3(d, n), dot3(d, v) / dot3(d, n)]
        }
        _ => [dot3(c, n), 0.0],
    };
    let [a, b] = [a, b].map(|r| pb_corners(r).into_iter().map(image).collect::<Vec<_>>());
    let all: Vec<[f64; 2]> = a.iter().chain(&b).copied().collect();
    let size = all.iter().fold(1.0_f64, |m, c| m.max(biggest(c)));
    let mut gap = f64::NEG_INFINITY;
    for (i, q) in all.iter().enumerate() {
        for r in &all[..i] {
            let d = [r[0] - q[0], r[1] - q[1]];
            if biggest(&d) <= 1e-9 * size {
                continue;
            }
            let [x, y] = direction(d);
            for t in [[x, y], [-y, x]] {
                let ends = |c: &[[f64; 2]]| {
                    c.iter()
                        .map(|c| c[0] * t[0] + c[1] * t[1])
                        .fold([f64::INFINITY, f64::NEG_INFINITY], |m, h| {
                            [m[0].min(h), m[1].max(h)]
                        })
                };
                let ([al, ah], [bl, bh]) = (ends(&a), ends(&b));
                // two images on one line: nothing is told square to it
                if ah.max(bh) - al.min(bl) > 1e-9 * size {
                    gap = gap.max(bl - ah).max(al - bh);
                }
            }
        }
    }
    // images at one point: no gap
    Some((if gap == f64::NEG_INFINITY { 0.0 } else { gap }, size))
}

/// `PseudoBox::project_to_plane` in perspective where the image is undefined
/// ([`pb_perspective_undefined`]).
///
/// The pin divides by the ray's distance along the normal and answers a box of NaN or of
/// numbers past any scale (the true image is unbounded); for a box across the eye's plane it
/// answers a bounded box, though the image of the corners behind the eye folds through
/// infinity and no bounded box holds it. scx refuses. The check: scx refused (`Some(None)`),
/// and the projection is perspective and undefined for this box.
/// `bug:perspective-box-called-disjoint`.
pub fn pb_project() -> PinDefect<(BoxR, ProjR), Option<Option<BoxParts>>> {
    PinDefect {
        reason: "the pin answers a box for an unbounded perspective image",
        applies: Applies::Disagreeing,
        check: |(b, p), r| {
            if p.kind != 1 || !pb_perspective_undefined(b, p) {
                return Err(format!("a defined projection has an image, not {r:?}"));
            }
            match r {
                Some(None) => Ok(()),
                _ => Err(format!("an unbounded image is refused, not {r:?}")),
            }
        },
    }
}

/// `PseudoBox::are_project_disjoint` where the pin compares the boxes of [`pb_project`].
///
/// These boxes do not hold the images in a perspective (the pin takes the image of a box from
/// the images of its axes) or in a rotation, so the pin separates images that meet. A box of a
/// parallel image is wider than the image, and the pin misses gaps. For an unbounded
/// perspective image the pin compares boxes of NaN. The check: `true` exactly where the true
/// images have a gap ([`pb_image_gap`]), either answer for a gap or an overlap of rounding
/// size, and `false` for an unbounded image, which nothing shows apart.
///
/// For a rotation this check compares only the heights along the axis. Thus it also accepts
/// `false` where the images are apart in their distance from the axis. There the `true` of the
/// pin can be correct, and the answer of scx is a loss and not a repair.
/// `bug:perspective-box-called-disjoint`, `bug:projected-boxes-called-disjoint`.
pub fn pb_project_disjoint() -> PinDefect<(BoxR, BoxR, ProjR), Option<bool>> {
    PinDefect {
        reason: "the pin compares boxes that do not hold the images, or are wider",
        applies: Applies::Disagreeing,
        check: |(a, b, p), r| {
            let Some(apart) = *r else {
                return Err("two boxes and a projection have an answer".to_owned());
            };
            match pb_image_gap(a, b, p) {
                None if apart => Err("an unbounded image is not proven disjoint".to_owned()),
                Some((gap, size)) if apart != (gap > 0.0) && gap.abs() > 1e-9 * size => {
                    Err(format!("the images' gap is {gap:e}, not {r:?}"))
                }
                _ => Ok(()),
            }
        },
    }
}

/// `true` coordinates of `q` in the basis `u` (Cramer's rule through cross then dot, a
/// different rounding from scx's six-term determinant) and the tolerance on each: a few
/// thousand units of the last place of `|q| / |det|`.
fn pb_true_coords(u: [V; 3], q: V) -> ([f64; 3], f64) {
    let det = dot3(u[0], cross3(u[1], u[2]));
    let c = [
        far_dot3(q, cross3(u[1], u[2])) / det,
        far_dot3(q, cross3(u[2], u[0])) / det,
        far_dot3(q, cross3(u[0], u[1])) / det,
    ];
    (c, 1e-12 * (1.0 + len3(q) / det.abs()))
}

/// `PseudoBox::bounding` (the pin's `Init` then `AddPoint3d`) of points far from the origin.
///
/// The pin's hull starts at `±1e20` (`HULL_START`, as `e1_hull`), so a coordinate past it on
/// one side is lost and the box is short of its points; scx starts empty. The check: the
/// basis is the unit vectors of the input, each interval is the hull of the points' true
/// coordinates (NaN ones, from overflow, skipped) to the tolerance of [`pb_true_coords`],
/// and it is `None` exactly when an axis has no coordinate. A point not finite has no true
/// coordinates (the pin's and scx's are what `inf · 0` and `inf - inf` round to): with one
/// in the list, the intervals need only hold the finite points' hull, and no box (scx's hull
/// refuses an end that is not finite) is right too.
/// `bug:box-sentinels-lose-far-coordinates`.
pub fn pb_bounding() -> PinDefect<(BoxR, List<V>), HullR> {
    PinDefect {
        reason: "the pin's hull starts at 1e20 and loses coordinates past it",
        applies: Applies::Disagreeing,
        check: |(b, pts), r| {
            let Some(got) = r else {
                return Err("a basis of independent vectors has a box".to_owned());
            };
            let u = b.b.map(direction);
            let mut hull = [[f64::INFINITY, f64::NEG_INFINITY]; 3];
            let mut tol = [0.0_f64; 3];
            let all_finite = pts.0.iter().all(|q| finite(q));
            for &q in pts.0.iter().filter(|q| finite(*q)) {
                let (c, t) = pb_true_coords(u, q);
                for i in 0..3 {
                    if !c[i].is_nan() {
                        hull[i] = [hull[i][0].min(c[i]), hull[i][1].max(c[i])];
                        tol[i] = tol[i].max(t);
                    }
                }
            }
            let want: Option<Vec<XIv>> = hull.iter().map(|h| XIv::new(h[0], h[1])).collect();
            match (got, want) {
                (None, None) => Ok(()),
                // no box holds a point that is not finite
                (None, Some(_)) if !all_finite => Ok(()),
                (Some(_), None) if !all_finite => Ok(()),
                (Some((gb, gi)), Some(w)) => {
                    for i in 0..3 {
                        along(gb[i].to_array(), b.b[i])?;
                    }
                    for i in 0..3 {
                        let (g, w) = (gi[i], w[i]);
                        let close = |a: f64, b: f64| a == b || (a - b).abs() <= tol[i];
                        let holds = all_finite
                            || (g.min() <= w.min() + tol[i] && g.max() >= w.max() - tol[i]);
                        let equal = close(g.min(), w.min()) && close(g.max(), w.max());
                        if !(holds && (equal || !all_finite)) {
                            return Err(format!(
                                "interval {i} {g:?} is not {w:?} (to {:e})",
                                tol[i]
                            ));
                        }
                    }
                    Ok(())
                }
                (g, w) => Err(format!("box {g:?}, but the points' hull is {w:?}")),
            }
        },
    }
}

// ---- Parameter domains and frames (`t_math`) ------------------------------------------------

/// A domain kind, its ends, the reach and whether the rule is `Clamp::Sample`.
type DomainIn = (usize, f64, f64, f64, bool);
/// A frame's axes and a mapped point.
type FrameOut = Option<([V; 3], V)>;

/// `ParamDomain::working`: where the pin's marked extent cannot hold the domain (a one-sided
/// end past the marker `±1234567` swaps with it) or its window end overflows (`a + 2h` past
/// `f64::MAX` is infinite), the check computes the window from the rule: `[a, a + 2h]` from
/// `a > -h`, `[b - 2h, b]` up to `b < h`, `[-h, h]` otherwise, ends saturated at `±f64::MAX`.
/// `bug:box-sentinels-lose-far-coordinates`.
pub fn domain_working() -> PinDefect<DomainIn, Option<(f64, f64)>> {
    PinDefect {
        reason: "the pin's marked extent swaps an end past its marker and overflows a window",
        applies: Applies::Disagreeing,
        check: |&(kind, a, b, h, sample), r| {
            let h = if sample { 33.0 } else { h };
            let sat = |x: f64| x.clamp(-f64::MAX, f64::MAX);
            let want = match kind % 4 {
                0 => (-h, h),
                1 if a > -h => (a, sat(a + 2.0 * h)),
                2 if a < h => (sat(a - 2.0 * h), a),
                1 | 2 => (-h, h),
                _ => (a, b),
            };
            match r {
                Some(got) if *got == want => Ok(()),
                _ => Err(format!("want {want:?}, not {r:?}")),
            }
        },
    }
}

/// `PseudoBox::expanded` (the pin's `ExpandAbsolute`) by NaN, then `union` with the
/// expanded box: a move by no number moves nothing (`NAN_MOVE`, as `e1_expanded`). The pin
/// moves every bound by NaN and its union of the NaN corners is NaN; scx leaves the box as
/// it was. The check: the expanded box is the box, and the union is the box's own hull in
/// the second basis.
/// `bug:non-finite-input-answered`.
pub fn pb_expand_union() -> PinDefect<(BoxR, BoxR, f64), ExpandR> {
    PinDefect {
        reason: "the pin moves a box by NaN",
        applies: Applies::Inputs(|(_, _, d)| d.is_nan()),
        check: |(a, q, _), r| {
            use crate::t_pbox::{xbasis, xbox, xparts};
            let want = xbox(a)
                .zip(xbasis(&q.b))
                .map(|(a, basis)| Some((a.union(&a, basis).map(|b| xparts(&b)), xparts(&a))));
            if *r == want {
                Ok(())
            } else {
                Err(format!("a move by NaN leaves the box: {r:?}, not {want:?}"))
            }
        },
    }
}

// ---- scx-algo's geom and sort against solidcore's geom_utility (t_gutil) -------------------
//
// Most of these share one cause: the pin keeps upstream's arithmetic, so where a square
// overflows (components past `1e154`), a direction has no length (below `SM_EFF_ZERO`), or
// an input is not finite, it divides on and answers NaN, an infinity, or a silent 0. scx
// answers `None` there, measures an overflowing direction scaled, and refuses an answer
// that is not finite. Each check computes the truth from the inputs, with every length
// taken scaled ([`len3`], [`dir3`], [`far_dot3`]) and every difference of points taken at
// half size so it cannot overflow. scx must agree with it to `GU_REL` of the size its
// rounding is bounded by; it may refuse only where the question has no answer (no
// direction, input not finite, the answer past `f64`'s range), where its own products pass
// `f64`'s range, or in the band of rounding around its own thresholds.

use crate::harness::List;
use crate::t_gutil::{FitOut, Pts};
type XP3 = scx_num::vector3d::Point3;
type V4 = (V, V, V, V);
type Two = Option<(f64, f64)>;
type SegR = ((f64, f64), (f64, f64));
type V5 = (V, V, V, V, V);
type Three = Option<(f64, f64, f64)>;
type V6 = (V, V, V, V, V, V);

/// Agreement with the truth, relative to the size that bounds the rounding.
const GU_REL: f64 = 1e-12;
/// `f64::EPSILON / 2`.
const GU_U: f64 = 1.1102230246251565e-16;

/// Eight steps of `2^-1074`: an answer below `f64::MIN_POSITIVE` is rounded absolutely.
const GU_SUBNORMAL: f64 = 8.0 * 5e-324;

fn gu_close(what: &str, x: f64, t: f64, scale: f64) -> Result<(), String> {
    let tol = GU_REL * (t.abs() + scale.abs()) + GU_SUBNORMAL;
    if (x - t).abs() <= tol {
        Ok(())
    } else {
        Err(format!("{what} {x:e} is not the true {t:e} (to {tol:e})"))
    }
}
fn half(a: V) -> V {
    scale3(a, 0.5)
}
/// `(q - p) / 2`, which cannot overflow.
fn half_gap(q: V, p: V) -> V {
    sub3(half(q), half(p))
}
/// The unit normal the test gives both sides, as an array.
fn gu_unit(n: V) -> Option<V> {
    crate::t_gutil::unit(n).map(|u| [u.x, u.y, u.z])
}
/// `x / |v|`, with `|v|` past `f64`'s range taken scaled.
fn over_len(x: f64, v: V) -> f64 {
    let s = biggest(&v);
    x / s / len3(v.map(|c| c / s))
}
/// A length is in the band where `|v|² < SM_EFF_ZERO_SQ` may round either way.
fn near_no_length(len: f64) -> bool {
    (len - NO_LENGTH).abs() <= 1e-9 * NO_LENGTH
}
/// Whether the products scx forms of these points and directions may pass `f64`'s range.
fn products_overflow(points: &[V], dirs: &[V]) -> bool {
    let mut m = points.iter().map(|p| biggest(p)).sum::<f64>() + 1.0;
    for d in dirs {
        m *= 1.0 + biggest(d);
    }
    !(m * 4.0).is_finite()
}
/// `x` against what the truth allows: a refusal only where `may_refuse`, an answer only
/// where the truth has one.
fn judge<X: std::fmt::Debug, T>(
    x: &Option<X>,
    may_refuse: bool,
    truth: Option<T>,
    agree: impl Fn(&X, &T) -> Result<(), String>,
) -> Result<(), String> {
    match (x, truth) {
        (None, _) if may_refuse => Ok(()),
        (None, Some(_)) => Err("a true answer exists".into()),
        (None, None) => Ok(()),
        (Some(x), Some(t)) => agree(x, &t),
        (Some(x), None) => Err(format!("no true answer, not {x:?}")),
    }
}

/// The parameter, its rounding scale `|q - p| / |v|`, and the distance (which
/// can overflow even with a finite parameter).
fn gu_line_projection(p: V, v: V, q: V) -> Three {
    if !(finite(&p) && finite(&v) && finite(&q)) {
        return None;
    }
    let u = dir3(v)?;
    let dh = half_gap(q, p);
    let along = far_dot3(dh, u);
    let t = over_len(2.0 * along, v);
    let s = over_len(2.0 * len3(dh), v);
    let dist = 2.0 * len3(sub3(dh, scale3(u, along)));
    if t.is_finite() && s.is_finite() && dist.is_finite() {
        return Some((t, s, dist));
    }

    // Doubling the projection before dividing can overflow for a finite
    // parameter. Decide the range in integers, as in true_circle. With d = q - p,
    // t = (d.v)/(v.v) and distance² = (d.d (v.v) - (d.v)²)/(v.v).
    use scx_testkit::exact::{Int, ldexp, ratio, sqrt_ratio};
    let ([px, py, pz, vx, vy, vz, qx, qy, qz], e) =
        Int::of_doubles([p[0], p[1], p[2], v[0], v[1], v[2], q[0], q[1], q[2]]);
    let (x, y, z) = (qx.sub(&px), qy.sub(&py), qz.sub(&pz));
    let sq = |x: &Int, y: &Int, z: &Int| x.mul(x).add(&y.mul(y)).add(&z.mul(z));
    let (dd, vv) = (sq(&x, &y, &z), sq(&vx, &vy, &vz));
    let dv = x.mul(&vx).add(&y.mul(&vy)).add(&z.mul(&vz));
    // Halfway from the largest finite double to 2^1024.
    let ([max, half], w) = Int::of_doubles([f64::MAX, ldexp(1.0, 970)]);
    let top = max.add(&half);
    if !dv.cmp_scaled(0, &top.mul(&vv), w).is_lt() {
        return None;
    }
    let t = ratio(&dv, &vv, 0).clamp(-f64::MAX, f64::MAX);
    let s = sqrt_ratio(&dd, &vv, 0).min(f64::MAX);
    let gap = dd.mul(&vv).sub(&dv.mul(&dv));
    let dist = if gap
        .cmp_scaled(2 * e, &top.mul(&top).mul(&vv), 2 * w)
        .is_lt()
    {
        sqrt_ratio(&gap, &vv, 2 * e).min(f64::MAX)
    } else {
        f64::INFINITY
    };
    Some((t, s, dist))
}

fn gu_line_param(p: V, v: V, q: V) -> Option<(f64, f64)> {
    gu_line_projection(p, v, q).map(|(t, s, _)| (t, s))
}

/// Keep the relative tolerance finite even when the sum of the sizes overflows.
fn gu_line_close(what: &str, x: f64, t: f64, scale: f64) -> Result<(), String> {
    let scale = scale.min(f64::MAX);
    if (t.abs() + scale).is_finite() {
        gu_close(what, x, t, scale)
    } else {
        gu_close(what, 0.5 * x, 0.5 * t, 0.5 * scale)
    }
}
/// What scx may refuse for the line `(p, v)` and point `q`, past the true refusals.
fn gu_line_may_refuse(p: V, v: V, q: V) -> bool {
    !(finite(&p) && finite(&v) && finite(&q))
        || len3(v) < NO_LENGTH
        || near_no_length(len3(v))
        || !finite(&sub3(q, p))
        || products_overflow(&[p, q], &[v])
        || gu_line_param(p, v, q).is_none()
}

/// `line_closest_point` where `v` has no direction, overflows when squared, or the
/// parameter is past `f64`'s range.
///
/// For `|v|² < SM_EFF_ZERO_SQ` the pin answers 0 (upstream's "line beginning"), and NaN
/// for input not finite; for `|v|²` past `f64`'s range it divides by infinity and answers
/// 0 or NaN where the true parameter is a small number.
/// scx refuses the first and measures the second scaled. The check: the truth
/// `2 ((q - p)/2 · v̂) / |v|`, or a refusal where [`gu_line_may_refuse`].
/// `bug:utilities-overflow-silently`.
pub fn gu_line_closest_point() -> PinDefect<(V, V, V), Option<f64>> {
    PinDefect {
        reason: "the pin answers 0 or NaN for a direction with no length or an overflowing one",
        applies: Applies::Disagreeing,
        check: |&(p, v, q), r| {
            judge(
                r,
                gu_line_may_refuse(p, v, q),
                gu_line_param(p, v, q),
                |x, &(t, s)| gu_line_close("the parameter", *x, t, s),
            )
        },
    }
}

/// `line_point_distance` on the inputs of [`gu_line_closest_point`], and distances whose
/// squares overflow (the pin answers infinity for points `1e300` apart). The check: the
/// truth parameter and the distance `2 |(q - p)/2 - ((q - p)/2 · v̂) v̂|`, the distance to
/// the rounding of the points' coordinates.
/// `bug:utilities-overflow-silently`.
pub fn gu_line_point_distance() -> PinDefect<(V, V, V), Option<(f64, f64)>> {
    PinDefect {
        reason: "the pin answers 0, NaN or infinity for a direction with no length or an \
                 overflowing one",
        applies: Applies::Disagreeing,
        check: |&(p, v, q), r| {
            let truth = gu_line_projection(p, v, q).filter(|&(_, _, d)| d.is_finite());
            judge(
                r,
                gu_line_may_refuse(p, v, q),
                truth,
                |&(xd, xt), &(t, s, d)| {
                    gu_line_close("the parameter", xt, t, s)?;
                    // the foot is `p + v t` for an `f64` `t`, rounded at `2^-1074` when subnormal
                    // Half the length fits even for [MAX; 3].
                    let foot = 8.0 * (biggest(&p) + biggest(&q)) + len3(half(v)) * 1e-323 / GU_REL;
                    gu_line_close("the distance", xd, d, foot)
                },
            )
        },
    }
}

#[test]
fn line_checks_distinguish_an_overflowing_projection_from_an_overflowing_answer() {
    let parameter = gu_line_closest_point().check;
    let distance = gu_line_point_distance().check;
    let max = f64::MAX;
    let diagonal = ([0.0; 3], [2.0; 3], [-max; 3]);
    assert!(parameter(&diagonal, &Some(-max / 2.0)).is_ok());
    assert!(parameter(&diagonal, &Some(0.0)).is_err());
    let on_line = ([0.0; 3], [-max; 3], [-max; 3]);
    assert!(distance(&on_line, &Some((0.0, 1.0))).is_ok());
    assert!(distance(&on_line, &Some((max, 1.0))).is_err());
    let too_far = ([0.0; 3], [0.5; 3], [max; 3]);
    assert!(parameter(&too_far, &Some(max)).is_err());
    let across = ([0.0; 3], [1.0, 0.0, 0.0], [0.0, max, max]);
    assert!(parameter(&across, &Some(0.0)).is_ok());
    assert!(distance(&across, &Some((max, 0.0))).is_err());
}

/// `point_project_to_plane` with a normal of no length, an overflowing one, or a projection
/// past `f64`'s range.
///
/// The pin divides by `|n|²`: NaN or the point unmoved for a normal of no length, the
/// point unmoved or NaN for one whose square overflows. The check: the truth
/// `q - 2 ((q - p)/2 · n̂) n̂`, or a refusal where the normal has no direction, an input
/// is not finite, the products overflow, or the truth is not finite.
/// `bug:utilities-overflow-silently`.
pub fn gu_point_project_to_plane() -> PinDefect<(V, V, V), Option<XP3>> {
    PinDefect {
        reason: "the pin moves a point by NaN or 0 along a normal with no length or an \
                 overflowing one",
        applies: Applies::Disagreeing,
        check: |&(q, p, n), r| {
            let ok_in = finite(&q) && finite(&p) && finite(&n);
            let truth = dir3(n).filter(|_| ok_in).and_then(|u| {
                let k = 2.0 * far_dot3(half_gap(q, p), u);
                let res = sub3(q, scale3(u, k));
                finite(&res).then_some((res, k))
            });
            let may = !ok_in
                || len3(n) < NO_LENGTH
                || near_no_length(len3(n))
                || products_overflow(&[p, q], &[n])
                || truth.is_none();
            judge(r, may, truth, |x, &(t, k)| {
                let s = 8.0 * (biggest(&q) + biggest(&p)) + k.abs();
                let x = [x.x, x.y, x.z];
                (0..3).try_for_each(|i| gu_close("the projection", x[i], t[i], s))
            })
        },
    }
}

/// The true closest-point parameters of two lines and the sizes their rounding is bounded
/// by, from `t1 = ((q - p) × ŵ)·(v̂ × ŵ) / (|v̂ × ŵ|² |v|)` and its twin.
fn gu_line_line_truth(p: V, v: V, q: V, w: V) -> Option<(f64, f64, f64, f64)> {
    if !(finite(&p) && finite(&v) && finite(&q) && finite(&w)) {
        return None;
    }
    let (u1, u2) = (dir3(v)?, dir3(w)?);
    let (l1, l2) = (len3(v), len3(w));
    let c = cross3(u1, u2);
    let c2 = dot3(c, c);
    if l1 * l2 * c2.sqrt() < NO_LENGTH {
        return None; // parallel
    }
    // `(q - p) / 8`, so the triple products cannot overflow
    let dh = sub3(scale3(q, 0.125), scale3(p, 0.125));
    let t1 = 8.0 * over_len(dot3(cross3(dh, u2), c) / c2, v);
    let t2 = 8.0 * over_len(dot3(cross3(dh, u1), c) / c2, w);
    // a size past range is held at `f64::MAX`, a tighter bound
    let size = |l| (8.0 * (over_len(len3(dh), l) / c2)).min(f64::MAX);
    (t1.is_finite() && t2.is_finite()).then_some((t1, t2, size(v), size(w)))
}

/// `line_line_closest_point` where the pin's unit of an overflowing direction fails, or it
/// answers a NaN or an infinity.
///
/// The pin unitises `(v1 × v2) × v1`, which fails once its square overflows, so lines
/// along `[1e300, 1e-13, 1e-12]` get no answer; and for input not finite or past range it
/// answers NaN or infinity. The check: the truth by Cramer's rule on unit directions, or a
/// refusal where a direction has none, the lines are parallel (in the band of scx's
/// `|v × w|² < SM_EFF_ZERO_SQ`), the products overflow, or the truth is not finite.
/// `bug:utilities-overflow-silently`.
pub fn gu_line_line_closest_point() -> PinDefect<V4, Two> {
    PinDefect {
        reason: "the pin fails on overflowing directions and answers NaN or infinity past range",
        applies: Applies::Disagreeing,
        check: |&(p, v, q, w), r| {
            let truth = gu_line_line_truth(p, v, q, w);
            let par = len3(v) * len3(w) * len3(cross3(direction(v), direction(w)));
            let may = !(finite(&p) && finite(&v) && finite(&q) && finite(&w))
                || len3(v) < NO_LENGTH * (1.0 + 1e-9)
                || len3(w) < NO_LENGTH * (1.0 + 1e-9)
                || par < NO_LENGTH * (1.0 + 1e-6)
                || products_overflow(&[p, q], &[v, w])
                || truth.is_none();
            judge(r, may, truth, |&(x1, x2), &(t1, t2, s1, s2)| {
                gu_close("t1", x1, t1, s1)?;
                gu_close("t2", x2, t2, s2)
            })
        },
    }
}

/// `line_plane_intersect` where the pin answers NaN or an infinity: input not finite, or
/// sums past `f64`'s range. The check: the truth `2 ((q - p)/2 · n̂) / (|v| v̂ · n̂)`, or a
/// refusal where a direction has none, the line is parallel (in the band of scx's
/// `|v · n| < SM_EFF_ZERO max |v_i| + SM_EFF_ZERO_SQ`), the products overflow, or the
/// truth is not finite.
/// `bug:utilities-overflow-silently`.
pub fn gu_line_plane_intersect() -> PinDefect<(V, V, V, V), Option<f64>> {
    PinDefect {
        reason: "the pin answers NaN or infinity for input not finite or past range",
        applies: Applies::Disagreeing,
        check: |&(p, v, q, n), r| {
            let ok_in = finite(&p) && finite(&v) && finite(&q) && finite(&n);
            let truth = (|| {
                let (uv, un) = (dir3(v)?, dir3(n)?);
                let (lv, ln) = (len3(v), len3(n));
                let cos = dot3(uv, un);
                let m = lv * ln * cos.abs();
                if !ok_in || m < GU_REL * biggest(&v) + 1e-24 {
                    return None;
                }
                let dh = half_gap(q, p);
                let t = over_len(2.0 * far_dot3(dh, un) / cos, v);
                let s = (t.abs() + over_len(2.0 * len3(dh), v)) / cos.abs();
                t.is_finite().then_some((t, s))
            })();
            let m = len3(v) * len3(n) * dot3(direction(v), direction(n)).abs();
            let thr = GU_REL * biggest(&v) + 1e-24;
            let may = !ok_in
                || len3(v) < NO_LENGTH * (1.0 + 1e-9)
                || len3(n) < NO_LENGTH * (1.0 + 1e-9)
                || m < thr + 8.0 * GU_U * len3(v) * len3(n)
                || products_overflow(&[p, q], &[v, n])
                || truth.is_none();
            judge(r, may, truth, |x, &(t, s)| {
                gu_close("the parameter", *x, t, s)
            })
        },
    }
}

/// `line_plane_intersect_uv` on the inputs of [`gu_line_plane_intersect`]. The check: the
/// truth by Cramer's rule on unit vectors, `t = -(n̂·(p - q)) / (|v| v̂·n̂)`,
/// `u = ((p - q) × ŝv)·v̂ / (|su| v̂·n̂)`, `v = (ŝu × (p - q))·v̂ / (|sv| v̂·n̂)` with
/// `n̂ = ŝu × ŝv`, or a refusal as there (and for tangents with a parallel cross product).
/// `bug:utilities-overflow-silently`.
pub fn gu_line_plane_intersect_uv() -> PinDefect<V5, Three> {
    PinDefect {
        reason: "the pin answers NaN or infinity for input not finite or past range",
        applies: Applies::Disagreeing,
        check: |&(p, v, q, a, b), r| {
            let ok_in = [p, v, q, a, b].iter().all(|x| finite(x));
            let (lv, l1, l2) = (len3(v), len3(a), len3(b));
            let nn = cross3(direction(a), direction(b));
            let ln = l1 * l2 * len3(nn);
            let g = dot3(direction(v), nn);
            let m = lv * l1 * l2 * g.abs();
            let thr = GU_REL * biggest(&v) + 1e-24;
            let truth = (|| {
                let (uv, u1, u2) = (dir3(v)?, dir3(a)?, dir3(b)?);
                if !ok_in || ln < NO_LENGTH || m < thr {
                    return None;
                }
                let dh = half_gap(p, q);
                let t = over_len(-2.0 * dot3(nn, dh) / g, v);
                let u = over_len(2.0 * dot3(cross3(dh, u2), uv) / g, a);
                let w = over_len(2.0 * dot3(cross3(u1, dh), uv) / g, b);
                let d = 2.0 * len3(dh);
                let sizes = [
                    (t.abs() + over_len(d, v)) / g.abs(),
                    (u.abs() + over_len(d, a)) / g.abs(),
                    (w.abs() + over_len(d, b)) / g.abs(),
                ];
                (t.is_finite() && u.is_finite() && w.is_finite()).then_some(([t, u, w], sizes))
            })();
            let may = !ok_in
                || [lv, l1, l2].iter().any(|&l| l < NO_LENGTH * (1.0 + 1e-9))
                || ln < NO_LENGTH * (1.0 + 1e-6)
                || m < thr + 8.0 * GU_U * lv * l1 * l2
                || products_overflow(&[p, q], &[v, a, b])
                || truth.is_none();
            judge(r, may, truth, |&(xt, xu, xv), (t, s)| {
                gu_close("t", xt, t[0], s[0])?;
                gu_close("u", xu, t[1], s[1])?;
                gu_close("v", xv, t[2], s[2])
            })
        },
    }
}

/// The common point of three planes, scaled by an eighth so the sums cannot overflow, with
/// the planes' unit normals and `|n1 · (n2 × n3)|`; `None` for input not finite or a point
/// past `f64`'s range.
fn gu_three_planes_truth(planes: [(V, V); 3]) -> Option<(V, f64)> {
    let [(p1, n1), (p2, n2), (p3, n3)] = planes;
    if !planes.iter().all(|(p, n)| finite(p) && finite(n)) {
        return None;
    }
    let det = dot3(n1, cross3(n2, n3));
    let r = [p1, p2, p3]
        .iter()
        .zip([n1, n2, n3])
        .map(|(p, n)| far_dot3(scale3(*p, 0.125), n))
        .collect::<Vec<_>>();
    let x8 = add3(
        add3(scale3(cross3(n2, n3), r[0]), scale3(cross3(n3, n1), r[1])),
        scale3(cross3(n1, n2), r[2]),
    )
    .map(|x| x / det);
    (finite(&x8) && biggest(&x8) < f64::MAX / 8.0 * (1.0 + 1e-12))
        .then(|| (scale3(x8, 8.0), det.abs()))
}
/// Each plane passes through `x`: `|n̂·x - n̂·p| <= GU_REL (|x| + |p|) / |det|`.
fn gu_on_planes(x: V, planes: &[(V, V)], det: f64) -> Result<(), String> {
    for &(p, n) in planes {
        // an eighth of both where the sum of their lengths could overflow
        let s = if biggest(&x).max(biggest(&p)) > 1e300 {
            0.125
        } else {
            1.0
        };
        let (x, p) = (scale3(x, s), scale3(p, s));
        let res = far_dot3(x, n) - far_dot3(p, n);
        let tol = GU_REL * (len3(x) + len3(p)) / det.min(1.0);
        if res.is_nan() || res.abs() > tol {
            return Err(format!(
                "{x:?} is {res:e} off the plane through {p:?} (to {tol:e})"
            ));
        }
    }
    Ok(())
}

/// `intersect_three_planes` where the pin answers a point not finite, or rounds an
/// ill-conditioned one differently.
///
/// For a plane point not finite, or a point past `f64`'s range, the pin answers NaN or
/// infinite coordinates; scx refuses. Where the normals are nearly dependent the pin's
/// six-term determinant and scx's triple product round apart (`1e-12` relative for a
/// determinant near `1e-5`), and below a determinant of 1/16 scx eliminates where the pin
/// uses Cramer's rule. The check: scx's point lies on all three planes to the
/// rounding of the input, magnified by `1 / |det|`; a refusal only for input not finite,
/// a point past range, or a determinant in the band of `SM_EFF_ZERO`.
/// `bug:utilities-overflow-silently`.
pub fn gu_intersect_three_planes() -> PinDefect<V6, Option<Option<XP3>>> {
    PinDefect {
        reason: "the pin answers points not finite, and rounds ill-conditioned ones apart",
        applies: Applies::Disagreeing,
        check: |&(a, m, b, n, c, o), r| {
            let (Some(m), Some(n), Some(o)) = (gu_unit(m), gu_unit(n), gu_unit(o)) else {
                return match r {
                    None => Ok(()),
                    Some(x) => Err(format!("a normal has no direction, not {x:?}")),
                };
            };
            let planes = [(a, m), (b, n), (c, o)];
            let det = dot3(m, cross3(n, o)).abs();
            let truth = gu_three_planes_truth(planes).filter(|_| det >= 1e-12);
            let may = truth.is_none_or(|(x, _)| biggest(&x) >= f64::MAX * (1.0 - 1e-12))
                || (det - 1e-12).abs() <= 8.0 * GU_U;
            let x = r.as_ref().ok_or("the normals have directions")?;
            judge(x, may, truth, |x, &(_, det)| {
                gu_on_planes(x.to_array(), &planes, det)
            })
        },
    }
}

type TwoPlanes = Option<Option<(&'static str, Vec<f64>)>>;

/// `intersect_two_planes` where the pin answers a line point not finite, or rounds an
/// ill-conditioned one apart.
///
/// For a point not finite or past range the pin answers NaN or infinity; where the planes
/// are nearly parallel (the sine of their angle under `1e-5`) its line point rounds apart
/// from scx's, as in [`gu_intersect_three_planes`]. On any other input a difference fails.
/// The check: parallel normals (`|n1 × n2|² < SM_EFF_ZERO_SQ`, with a band) are
/// "Coincident" exactly when both absolute distances are below
/// `SM_EFF_ZERO (1 + max |coordinate|)` (with a band), else "Parallel"; a line's point lies
/// on both planes and the plane through their midpoint normal to both, and its direction
/// is `n̂1 × n̂2` normalised; a refusal only as [`gu_intersect_three_planes`].
/// `bug:utilities-overflow-silently`.
pub fn gu_intersect_two_planes() -> PinDefect<(V, V, V, V), TwoPlanes> {
    PinDefect {
        reason: "the pin answers a line point not finite, and rounds ill-conditioned ones apart",
        applies: Applies::Disagreeing,
        check: |&(a, m, b, n), r| {
            let (Some(m), Some(n)) = (gu_unit(m), gu_unit(n)) else {
                return match r {
                    None => Ok(()),
                    Some(x) => Err(format!("a normal has no direction, not {x:?}")),
                };
            };
            let x = r.as_ref().ok_or("the normals have directions")?;
            let c = cross3(m, n);
            let c_len = len3(c);
            let parallel_band = (c_len - NO_LENGTH).abs() <= 1e-6 * NO_LENGTH;
            let ok_in = finite(&a) && finite(&b);
            let past = !ok_in || products_overflow(&[a, b], &[]);
            if c_len < NO_LENGTH || parallel_band {
                let sz = 1e-12 * (1.0 + biggest(&a).max(biggest(&b)));
                let dh = half_gap(b, a);
                let d1 = 2.0 * far_dot3(dh, m).abs();
                let d2 = 2.0 * far_dot3(dh, n).abs();
                let near = |d: f64| (d - sz).abs() <= 1e-9 * sz;
                let want = if d1 < sz && d2 < sz {
                    "Coincident"
                } else {
                    "Parallel"
                };
                match x {
                    Some((label, _)) if *label == want && past => return Ok(()),
                    Some((label, _)) if *label == want => {
                        return Err(format!("the pin disagrees on {want} planes in range"));
                    }
                    Some((label, _)) if (near(d1) || near(d2)) && *label != "Line" => return Ok(()),
                    None if !ok_in => return Ok(()),
                    Some(("Line", _)) if parallel_band => {}
                    _ => return Err(format!("parallel planes are {want}, not {x:?}")),
                }
            }
            let Some(u) = dir3(c) else {
                return Err(format!("the planes cross, not {x:?}"));
            };
            if !past && c_len >= 1e-5 {
                return Err(format!(
                    "the pin disagrees on a line in range, sine {c_len:e}"
                ));
            }
            let mid = add3(half(a), half(b));
            let planes = [(a, m), (b, n), (mid, u)];
            let truth = gu_three_planes_truth(planes);
            let may = past || truth.is_none_or(|(x, _)| biggest(&x) >= f64::MAX * (1.0 - 1e-12));
            judge(x, may, truth, |(label, v), &(_, det)| {
                if *label != "Line" || v.len() != 6 {
                    return Err(format!("the planes cross along a line, not {label}"));
                }
                gu_on_planes([v[0], v[1], v[2]], &planes, det)?;
                near3("the direction", [v[3], v[4], v[5]], u, 1e-12)
            })
        },
    }
}

/// `segment_point_distance` and `segment_point_angle_to_perp` (in degrees) where the pin
/// answers NaN, an infinity or a silent 0.
///
/// Past range the pin's `|v|²`, `|q - foot|²` and the angle's squares overflow: it answers
/// NaN parameters, infinite distances and a 0 parameter for segments `1e300` long (so the
/// distance is to the wrong end). Where the angle is a few `1e-14` degrees from square the
/// pin's `angle · 180/π - 90` rounds at `90`'s ulp; scx takes `|angle - π/2|` in radians,
/// exactly, before converting. The check: the true parameter (clamped), the distance to
/// the true foot, and the angle `asin(|ĝ · v̂|)` of the gap `g` from the nearest end, each
/// to the rounding of its inputs; NaN parameters only where there is no answer.
/// `bug:utilities-overflow-silently`.
pub fn gu_segment_point() -> PinDefect<(V, V, V), SegR> {
    PinDefect {
        reason: "the pin answers NaN, infinity or 0 past range, and rounds near-square angles",
        applies: Applies::Disagreeing,
        check: |&(a, b, q), &((xd, xt), (xang, xt2))| {
            let ok_in = finite(&a) && finite(&b) && finite(&q);
            let vh = half_gap(b, a);
            let v = scale3(vh, 2.0);
            let lv = 2.0 * len3(vh);
            if !ok_in {
                return if xt.is_nan() && xt2.is_nan() {
                    Ok(())
                } else {
                    Err(format!("no segment, so no parameter, not {xt:e}"))
                };
            }
            let tl = if lv < NO_LENGTH {
                if near_no_length(lv) {
                    return Ok(());
                }
                Some((0.0, 0.0))
            } else {
                gu_line_param(a, v, q).filter(|_| finite(&v))
            };
            let Some((tl, s)) = tl else {
                // the parameter is past range, or the segment's length overflows
                return if xt.is_nan() || !finite(&v) {
                    Ok(())
                } else {
                    Err(format!("no finite parameter, not {xt:e}"))
                };
            };
            if xt.is_nan() && products_overflow(&[a, b, q], &[v]) {
                return Ok(());
            }
            let t = tl.clamp(0.0, 1.0);
            gu_close("the parameter", xt, t, s)?;
            gu_close("the angle's parameter", xt2, t, s)?;
            // the foot and the gap, at half size
            let foot_h = add3(half(a), scale3(vh, t));
            let gh = sub3(half(q), foot_h);
            let dist = 2.0 * len3(gh);
            let coords = biggest(&a) / 2.0 + biggest(&b) / 2.0 + biggest(&q) / 2.0;
            if dist.is_finite() {
                gu_close("the distance", xd, dist, 16.0 * coords)?;
            } else if xd.is_finite() {
                return Err(format!("the distance is past range, not {xd:e}"));
            }
            let ang = if (0.0..=1.0).contains(&tl) || dist < NO_LENGTH {
                0.0
            } else {
                // atan2, not asin, so the truth is good next to square too
                let (ug, uv) = (direction(gh), direction(v));
                let (cos, sin) = (dot3(ug, uv).abs(), len3(cross3(ug, uv)));
                scx_num::math::rad_to_deg(scx_num::fmath::atan2(cos, sin))
            };
            // the gap is rounded at the coordinates' ulps (the half gap and coordinates
            // are both at half size)
            let slack_rad = 4.0 * GU_U * (1.0 + 2.0 * coords / len3(gh).max(f64::MIN_POSITIVE));
            let tol = GU_REL * ang + scx_num::math::rad_to_deg(slack_rad);
            let near_end = tl.abs() <= GU_REL * s || (tl - 1.0).abs() <= GU_REL * s;
            if (xang - ang).abs() <= tol || (near_end && xang.abs() <= tol) {
                Ok(())
            } else {
                Err(format!(
                    "the angle {xang:e} is not the true {ang:e} (to {tol:e})"
                ))
            }
        },
    }
}

/// `polygon_area` of no points. Upstream reads `sPoints[-1]` and the pin fails; no points
/// enclose no area. The check: 0 (when the normal has a direction).
/// `bug:empty-polygon-area`.
pub fn gu_polygon_area() -> PinDefect<(List<V>, V), Option<f64>> {
    PinDefect {
        reason: "the pin fails on a polygon of no points",
        applies: Applies::Inputs(|(pts, _)| pts.0.is_empty()),
        check: |(_, n), r| {
            let want = gu_unit(*n).map(|_| 0.0);
            if r.map(f64::to_bits) == want.map(f64::to_bits) {
                Ok(())
            } else {
                Err(format!("no points enclose no area: {want:?}, not {r:?}"))
            }
        },
    }
}

/// `triangle_decomposition` of sides past `1e154`, whose squares overflow: the pin answers
/// NaN; scx takes the sides over the longest. The check: the foot `q` of the apex from the
/// right end and the height from the scaled sides, `q = (b² + r² - l²) / 2b`,
/// `h = √(r² - q²)`, each to the rounding of the squares (`s² / b` and `s² / h` for the
/// longest side `s`); a refusal only for sides not finite, or in the band of the
/// triangle's own tests.
/// `bug:utilities-overflow-silently`.
pub fn gu_triangle_decomposition() -> PinDefect<(f64, f64, f64), Option<(f64, f64)>> {
    PinDefect {
        reason: "the pin answers NaN for sides whose squares overflow",
        applies: Applies::Disagreeing,
        check: |&(b, l, r), x| {
            let ok_in = b.is_finite() && l.is_finite() && r.is_finite();
            let s = b.abs().max(l.abs()).max(r.abs());
            let (bs, ls, rs) = (b / s, l / s, r / s);
            let qs = (bs * bs + rs * rs - ls * ls) / (2.0 * bs);
            let least = b + 1e-12 * (1.0 + b);
            let legs = l + r;
            let triangle = ok_in && b.abs() >= 1e-12 && legs >= least && qs.abs() <= rs;
            let band = (b.abs() - 1e-12).abs() <= 1e-9
                || (legs - least).abs() <= 1e-9 * least.abs()
                || (qs.abs() - rs).abs() <= 1e-9;
            let truth = triangle.then(|| {
                let h = (rs * rs - qs * qs).max(0.0).sqrt();
                ((bs - qs) * s, h * s)
            });
            judge(x, !ok_in || band, truth, |&(xa, xh), &(a, h)| {
                gu_close("the foot", xa, a, s * (s / b.abs()))?;
                gu_close(
                    "the height",
                    xh,
                    h,
                    s * (s / h.max(f64::MIN_POSITIVE)).min(1e12),
                )
            })
        },
    }
}

/// `parallelogram_cross_vectors` with sides past `1e154`, parallel sides, or distances not
/// finite or past range.
///
/// The pin's unitise fails on sides whose square overflows (no answer for
/// `[1e300, 1e300, -1]`); it divides by a zero sine for parallel sides and answers
/// infinities and NaN, and does likewise for distances not finite. The check: the true
/// diagonals `â (2h / s) + b̂ (h / s)` and `b̂ (h / s) - â (2h / s)` with `s = |â × b̂|`, to
/// the rounding of the sine (relative `ε / s`); a refusal only for sides of no direction,
/// sides parallel to rounding (`s` below `1e-15`), or diagonals past range.
/// `bug:utilities-overflow-silently`.
pub fn gu_parallelogram_cross_vectors() -> PinDefect<(V, V, f64), Option<(XV3, XV3)>> {
    PinDefect {
        reason: "the pin fails on overflowing sides and divides by a zero sine",
        applies: Applies::Disagreeing,
        check: |&(a, b, h), r| {
            let truth = (|| {
                let (ua, ub) = (dir3(a)?, dir3(b)?);
                let s = len3(cross3(ua, ub));
                if s == 0.0 || !h.is_finite() {
                    return None;
                }
                let (lb, ls) = (2.0 * h / s, h / s);
                let d1 = add3(scale3(ua, lb), scale3(ub, ls));
                let d2 = sub3(scale3(ub, ls), scale3(ua, lb));
                (finite(&d1) && finite(&d2)).then_some((d1, d2, s, lb.abs()))
            })();
            let may = truth.is_none_or(|(_, _, s, _)| s < 1e-15)
                || [a, b].iter().any(|v| near_no_length(len3(*v)));
            judge(r, may, truth, |(x1, x2), (d1, d2, s, lb)| {
                // unit sides are rounded at `ε`, so the sine is good to `ε` absolute
                let tol = lb * (GU_REL + 8.0 * GU_U / s);
                near3("the first diagonal", x1.to_array(), *d1, tol)?;
                near3("the second diagonal", x2.to_array(), *d2, tol)
            })
        },
    }
}

/// How far a fitted direction may be from an eigenvector, over the trace of the points' matrix:
/// the solve stops at 1e-12 off the diagonal of a matrix whose trace is at least 1.
const FIT_REL: f64 = 2e-12;

/// The points' scatter matrix about their mean over its trace, that trace in mm², and the room
/// the rounding of the fit's centre `c` needs. The points are taken from the first and scaled
/// by their spread, so nothing here is as small as the set.
fn unit_scatter(pts: &Pts, c: V) -> Result<([V; 3], f64, f64), String> {
    let first = *pts.0.first().ok_or("no points")?;
    let size = pts
        .0
        .iter()
        .fold(0.0_f64, |m, &p| m.max(biggest(&sub3(p, first))));
    if !(size > 0.0 && size.is_finite()) {
        return Err("the points have no spread to fit".into());
    }
    let q: Vec<V> = pts
        .0
        .iter()
        .map(|&p| sub3(p, first).map(|x| x / size))
        .collect();
    let n = q.len() as f64;
    let mean = q.iter().fold([0.0; 3], |s, &a| add3(s, a)).map(|x| x / n);
    let mut m = [[0.0; 3]; 3];
    for &a in &q {
        let a = sub3(a, mean);
        for i in 0..3 {
            for j in 0..3 {
                m[i][j] += a[i] * a[j];
            }
        }
    }
    let trace = m[0][0] + m[1][1] + m[2][2];
    // the matrix about `c` is this one and `n d d^T`, `d` from the mean to `c`
    let d = sub3(sub3(c, first).map(|x| x / size), mean);
    let room = n * dot3(d, d) / trace;
    Ok((m.map(|r| r.map(|x| x / trace)), trace * size * size, room))
}

/// Whether the unit `d` is the direction of least (`least`) or largest squared sum of the points
/// of `m` ([`unit_scatter`]), by what defines it and no eigen solve: `m d = r d`, and square to
/// `d` the matrix `m - r` (`r - m`) has no negative eigenvalue, by the lesser one of its 2 by 2
/// block there. (Not by the product of the two: next to a tolerance that is a product of gaps,
/// and a middle direction passes.)
fn extreme(m: &[V; 3], d: V, least: bool, room: f64) -> Result<(), String> {
    if !finite(&d) || (len3(d) - 1.0).abs() > 8.0 * GU_U {
        return Err(format!("{d:?} is not a unit vector"));
    }
    let tol = FIT_REL + 4.0 * room;
    let on = |v: V| m.map(|r| dot3(r, v));
    let r = dot3(on(d), d);
    let off = len3(sub3(on(d), scale3(d, r)));
    if off > tol {
        return Err(format!("{d:?} is no eigenvector, by {off:e} of the trace"));
    }
    let k = (0..3).fold(0, |k, i| if d[i].abs() < d[k].abs() { i } else { k });
    let e = cross3(d, std::array::from_fn(|i| if i == k { 1.0 } else { 0.0 }));
    let e = scale3(e, 1.0 / len3(e));
    let f = cross3(d, e);
    let sign = if least { 1.0 } else { -1.0 };
    let (a, b) = (sign * (dot3(on(e), e) - r), sign * (dot3(on(f), f) - r));
    let lesser = 0.5 * (a + b) - scx_num::fmath::hypot(0.5 * (a - b), dot3(on(e), f));
    if lesser < -tol {
        return Err(format!(
            "{d:?} is an eigenvector, not the outermost, by {lesser:e} of the trace"
        ));
    }
    Ok(())
}

/// The centre and the direction of a fit of `pts`, once every number of it is finite, the
/// centre is the points' mean and the last gap their largest distance from it, each to the
/// rounding of the points' coordinates. Before anything else: [`extreme`]'s room is taken from
/// the centre, so a wrong one would excuse a wrong direction.
fn fit_centre(pts: &Pts, &(_, c, d, gap, far): &FitOut) -> Result<(V, V), String> {
    let (c, d) = (c.to_array(), d.ok_or("the fit has no direction")?);
    if !(finite(&c) && finite(&d) && gap.is_finite() && far.is_finite()) {
        return Err(format!("a number is not finite: {c:?} {d:?} {gap} {far}"));
    }
    let first = *pts.0.first().ok_or("no points")?;
    let n = pts.0.len() as f64;
    let mean = pts.0.iter().fold([0.0; 3], |s, &p| add3(s, sub3(p, first)));
    let mean = add3(first, mean.map(|x| x / n));
    let size = pts.0.iter().fold(0.0_f64, |m, p| m.max(biggest(p)));
    if len3(sub3(c, mean)) > 4.0 * n * GU_U * size {
        return Err(format!("the centre {c:?} is not the mean {mean:?}"));
    }
    let want = pts
        .0
        .iter()
        .map(|&p| len3(sub3(p, c)))
        .fold(0.0_f64, f64::max);
    small_gap(pts, far, want)?;
    Ok((c, d))
}

/// The check of a line fit of a set whose matrix has a trace below 1, where the pin's solve
/// can stop too early: the centre and the distance from it ([`fit_centre`]), the direction is
/// the points' own ([`extreme`]), the gap the largest distance from that line, and the type is
/// by the gap.
/// `bug:small-point-set-fit-direction`.
fn small_line(pts: &Pts, tol: f64, r: &FitOut) -> Result<(), String> {
    let (c, d) = fit_centre(pts, r)?;
    let (kind, gap) = (r.0, r.3);
    let (m, trace, room) = unit_scatter(pts, c)?;
    if trace >= 1.0 {
        return Err(format!(
            "the trace is {trace:e}: outside this small-set exception"
        ));
    }
    extreme(&m, d, false, room)?;
    let want = pts
        .0
        .iter()
        .map(|&p| len3(cross3(sub3(p, c), d)))
        .fold(0.0_f64, f64::max);
    small_gap(pts, gap, want)?;
    let kind_want = if gap <= tol { "Linear" } else { "Scattered" };
    if kind != kind_want {
        return Err(format!(
            "a gap of {gap:e} at {tol:e} is {kind_want}, not {kind}"
        ));
    }
    Ok(())
}

/// A gap of `pts` against the true one, to the rounding of the points' own coordinates.
fn small_gap(pts: &Pts, gap: f64, want: f64) -> Result<(), String> {
    let size = pts.0.iter().fold(0.0_f64, |m, p| m.max(biggest(p)));
    if (gap - want).abs() <= 16.0 * GU_U * size {
        Ok(())
    } else {
        Err(format!(
            "the gap {gap:e} is not the largest distance {want:e}"
        ))
    }
}

/// The check of a plane fit of a set whose matrix has a trace below 1: a linear set's is its
/// line's ([`small_line`]); any other is no line, has that line's centre and distance from it,
/// and its normal, gap and type are the points'.
/// `bug:small-point-set-fit-direction`.
fn small_plane(pts: &Pts, tol: f64, r: &FitOut) -> Result<(), String> {
    use crate::t_gutil::{xdir, xpt, xtype};
    let p: Vec<_> = pts.0.iter().map(|&q| xpt(q)).collect();
    let l = scx_algo::geom::fit::best_fit_line(&p, tol).map_err(|e| format!("{e:?}"))?;
    let line: FitOut = (
        xtype(l.set_type),
        l.point,
        xdir(l.direction),
        l.max_line_gap,
        l.max_centroid_gap,
    );
    small_line(pts, tol, &line)?;
    let (c, n) = fit_centre(pts, r)?;
    if (r.1, r.4) != (line.1, line.4) {
        return Err(format!("the centre is not the line fit's: {r:?}, {line:?}"));
    }
    let (kind, gap) = (r.0, r.3);
    if line.0 == "Linear" {
        return if *r == line {
            Ok(())
        } else {
            Err(format!("a linear set is its line {line:?}, not {r:?}"))
        };
    }
    let (m, _, room) = unit_scatter(pts, c)?;
    extreme(&m, n, true, room)?;
    let want = pts
        .0
        .iter()
        .map(|&p| dot3(sub3(p, c), n).abs())
        .fold(0.0_f64, f64::max);
    small_gap(pts, gap, want)?;
    let kind_want = if gap <= tol { "Planar" } else { "Scattered" };
    if kind != kind_want {
        return Err(format!(
            "a gap of {gap:e} at {tol:e} is {kind_want}, not {kind}"
        ));
    }
    Ok(())
}

/// What `gu_best_fit_point_line` answers: the point fit, and the line fit.
pub type PointLineOut = (
    (&'static str, scx_num::vector3d::Point3, f64),
    Option<FitOut>,
);

/// The line of a small set: the pin gives the points' matrix to an eigen solve that stops at
/// an absolute limit, so the direction can be wrong. The point fit, which the row answers too, is
/// held to the mean and the largest distance from it.
/// `bug:small-point-set-fit-direction`.
pub fn gu_small_set_line() -> PinDefect<(Pts, f64), PointLineOut> {
    PinDefect {
        reason: "the pin's eigen solve stops at an absolute limit, too early for a small set",
        applies: Applies::Disagreeing,
        check: |(pts, tol), (point, line)| {
            let line = line.as_ref().ok_or("scx fits these points")?;
            small_line(pts, *tol, line)?;
            // the point fit is what the line's centre and distance were just held to
            if point.0 != "Scattered" || point.2 <= *tol || (line.1, line.4) != (point.1, point.2) {
                return Err(format!("{point:?} at {tol:e}"));
            }
            Ok(())
        },
    }
}

/// The plane of a small set, as [`gu_small_set_line`].
/// `bug:small-point-set-fit-direction`.
pub fn gu_small_set_plane() -> PinDefect<(Pts, f64), Option<FitOut>> {
    PinDefect {
        reason: "the pin's eigen solve stops at an absolute limit, too early for a small set",
        applies: Applies::Disagreeing,
        check: |(pts, tol), r| small_plane(pts, *tol, r.as_ref().ok_or("scx fits these points")?),
    }
}

/// What the checks of a small set's fit must refuse, each beside the right answer they take.
#[test]
fn small_set_checks_refuse_a_wrong_fit() {
    use scx_num::vector3d::Point3;
    let fit = |pts: &Pts, tol: f64| -> FitOut {
        let p: Vec<_> = pts.0.iter().map(|&q| crate::t_gutil::xpt(q)).collect();
        let f = scx_algo::geom::fit::best_fit_plane(&p, tol).unwrap();
        (
            crate::t_gutil::xtype(f.set_type),
            f.point,
            crate::t_gutil::xdir(f.direction),
            f.max_plane_gap,
            f.max_centroid_gap,
        )
    };
    let refused = |r: Result<(), String>, why: &str| {
        let e = r.expect_err(why);
        assert!(e.contains(why), "{e}");
    };
    // four points of the plane x = z
    let b = 5e-7;
    let a = b / 2.0_f64.sqrt();
    let square = Pts(vec![[a, b, a], [a, -b, a], [-a, -b, -a], [-a, b, -a]]);
    let right = fit(&square, 1e-8);
    small_plane(&square, 1e-8, &right).unwrap();
    // the pin's answer; then with a centre so far off that its room would excuse the normal
    let pins = ("Scattered", right.1, Some([1.0, 0.0, 0.0]), a, right.4);
    refused(small_plane(&square, 1e-8, &pins), "no eigenvector");
    let off = Point3::new(0.0, b, 0.0);
    for far in [right.4, 2.0 * b] {
        let r = ("Scattered", off, pins.2, a, far);
        refused(small_plane(&square, 1e-8, &r), "not the mean");
    }
    let n = right.2.unwrap();
    let turned = Some([n[0], 1e-11, n[2]]);
    let r = (right.0, right.1, turned, right.3, right.4);
    refused(small_plane(&square, 1e-8, &r), "no eigenvector");
    let r = (right.0, right.1, right.2, right.3, 1.1 * right.4);
    refused(small_plane(&square, 1e-8, &r), "largest distance");
    for r in [
        (right.0, right.1, right.2, right.3, f64::NAN),
        (right.0, right.1, right.2, f64::NAN, right.4),
        (right.0, right.1, Some([f64::NAN; 3]), right.3, right.4),
        (
            right.0,
            Point3::new(f64::NAN, 0.0, 0.0),
            right.2,
            right.3,
            right.4,
        ),
    ] {
        refused(small_plane(&square, 1e-8, &r), "not finite");
    }
    // three directions whose squared sums are a millionth apart: the middle one is neither end
    let l = [1.0 / 3.0 - 1e-6, 1.0 / 3.0, 1.0 / 3.0 + 1e-6].map(|l: f64| (l / 4.0).sqrt());
    let six = Pts((0..6)
        .map(|k| {
            let mut p = [0.0; 3];
            p[k / 2] = if k % 2 == 0 { l[k / 2] } else { -l[k / 2] };
            p
        })
        .collect());
    let right = fit(&six, 1e-8);
    small_plane(&six, 1e-8, &right).unwrap();
    let middle = Some([0.0, 1.0, 0.0]);
    let r = ("Scattered", right.1, middle, l[1], right.4);
    refused(small_plane(&six, 1e-8, &r), "not the outermost");
    let r = ("Scattered", right.1, middle, l[2], right.4);
    refused(small_line(&six, 1e-8, &r), "not the outermost");
    // a loop
    let n = [0.0, 0.0, 1.0];
    let ring = Pts(vec![[0.0; 3], [b, 0.0, 0.0], [b, b, 0.0], [0.0, b, 0.0]]);
    let at = vec!["Inside"; crate::t_pset::queries(&ring).len()];
    loop_truth(&ring, f64::NAN, n, b * b, &at).unwrap();
    refused(loop_truth(&ring, f64::NAN, n, f64::NAN, &at), "the area");
    refused(
        loop_truth(&ring, f64::NAN, n, b * b, &at[1..]),
        "answers to",
    );
    // the middles of its sides are on a side, but the side's ends are in two quadrants about them:
    // the pin measures it
    let axes = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0]];
    assert!(!near_in_one_quadrant(&ring, 1e-3 * b, axes));
    // the centroid is the origin; the first side is 1.5556 from it, its ends are 1.5620 from it and
    // in one quadrant, and each other side is as far as those ends or farther
    let cut = Pts(vec![
        [1.0, 1.2, 0.0],
        [1.2, 1.0, 0.0],
        [12.0, -10.0, 0.0],
        [-4.2, -4.2, 0.0],
        [-10.0, 12.0, 0.0],
    ]);
    assert!(near_in_one_quadrant(&cut, 1.56, axes));
    assert!(!near_in_one_quadrant(&cut, 1.55, axes));
    assert!(!near_in_one_quadrant(&cut, 1.57, axes));
    // seen along axes turned by 45 degrees, that side's ends are in two quadrants
    let h = 0.5_f64.sqrt();
    let turned = [[h, h, 0.0], [-h, h, 0.0]];
    assert!(!near_in_one_quadrant(&cut, 1.56, turned));
}

/// `best_fit_plane`'s truth check, which the point-set defects below use.
///
/// `smgu_BestFitPlaneToPoints` kept the largest signed distance `n · (p - c)` up to pin
/// 3c52d2d4a3, so a set bent to one side of its plane passed for planar however far it
/// bent below; scx keeps the largest absolute one, and the pin does too since #33700
/// (pin 6ead6f50ca), so `gu_best_fit_plane` itself now agrees with the pin but for small sets
/// ([`gu_small_set_plane`]).
/// The check: scx's gap is the largest `|n · (p - c)|` over the points for scx's own point
/// and normal, the set is "Planar" exactly when that gap is within the tolerance, and the
/// largest signed distance differs from it.
/// `bug:best-fit-plane-ignores-points-below`.
pub fn gu_best_fit_plane() -> PinDefect<(Pts, f64), Option<FitOut>> {
    PinDefect {
        reason: "the pin's plane gap is the largest signed distance, not the largest distance",
        applies: Applies::Disagreeing,
        check: |(pts, tol), r| {
            let (kind, c, n, gap, cgap) = r.ok_or("the pin fits these points")?;
            let n = n.ok_or("a plane fit has a normal")?;
            let c = c.to_array();
            let want = pts
                .0
                .iter()
                .map(|&p| far_dot3(sub3(p, c), n).abs())
                .fold(0.0_f64, f64::max);
            if !ulp_close(gap, want) && (gap - want).abs() > 4.0 * GU_U * biggest(&c) {
                return Err(format!(
                    "the gap {gap:e} is not the largest distance {want:e}"
                ));
            }
            let kind_want = if gap <= *tol { "Planar" } else { "Scattered" };
            if kind != kind_want {
                return Err(format!(
                    "a gap of {gap:e} at {tol:e} is {kind_want}, not {kind}"
                ));
            }
            // the pin's gap, its largest signed distance, must differ: the defect is there
            let _ = cgap;
            if ulp_close(signed_gap(pts, c, n), gap) {
                return Err("the largest signed distance is the largest distance".into());
            }
            Ok(())
        },
    }
}

/// The pin's plane gap: the largest signed distance of `pts` from the plane through `c`
/// normal to `n` (the defect [`gu_best_fit_plane`] names).
fn signed_gap(pts: &Pts, c: [f64; 3], n: [f64; 3]) -> f64 {
    pts.0
        .iter()
        .map(|&p| far_dot3(sub3(p, c), n))
        .fold(f64::NEG_INFINITY, f64::max)
}

/// `sort` of values with a NaN. The pin's shell sort compares with `<`, which a NaN fails
/// both ways, so the NaN stops nowhere and splits the run around it unsorted
/// (`[2, 1.1e-11, NaN]` stays put; `[-1e-12, 5e-6, NaN, 1.2e6, …]` keeps `7.3e-12` after
/// `NaN`). scx sorts by `f64::total_cmp`, NaNs at the ends by sign. The check: the output
/// is the input reordered (as bits) and runs in the total order.
/// `bug:non-finite-input-answered`.
pub fn gu_sort() -> PinDefect<(List<f64>,), Vec<f64>> {
    PinDefect {
        reason: "the pin's shell sort leaves a NaN anywhere and the run around it unsorted",
        applies: Applies::Inputs(|(v,)| v.0.iter().any(|x| x.is_nan())),
        check: |(v,), r| {
            let mut a: Vec<u64> = v.0.iter().map(|x| x.to_bits()).collect();
            let mut b: Vec<u64> = r.iter().map(|x| x.to_bits()).collect();
            a.sort_unstable();
            b.sort_unstable();
            if a != b {
                return Err(format!("{r:?} is not {:?} reordered", v.0));
            }
            if r.windows(2).all(|w| w[0].total_cmp(&w[1]).is_le()) {
                Ok(())
            } else {
                Err(format!("{r:?} is not in the total order"))
            }
        },
    }
}

// ---- point sets ----------------------------------------------------------------------

use crate::t_pset::{SetOut, XBox};

/// Whether the pin's `unitize_or_z` loses `v`: its squared length is past `f64::MAX`
/// (the pin divides by an infinite length and gets the zero vector) or under
/// `SM_EFF_ZERO_SQ` (it answers `Z`).
/// Only vectors scx makes unit: it refuses the others as well.
fn ps_unitize_lost(v: &V) -> bool {
    let l = v.iter().map(|c| c * c).sum::<f64>();
    crate::t_gutil::unit(*v).is_some() && (!l.is_finite() || l < 1e-24)
}

/// The set's fit is [`gu_best_fit_plane`]'s, whose pin defect (a signed gap) makes a set
/// bent to one side of its plane `Planar` in the pin and `Scattered` in scx; the type
/// picks the tight box's hull-edge alignment, so the boxes, and through a `Linear`/
/// `Planar` frame the loop's answers, follow. The check: scx's fit passes
/// [`gu_best_fit_plane`]'s truth check, and the pin's fit has the other type.
fn ps_fit_moved(pts: &Pts, tol: f64) -> Result<&'static str, String> {
    use crate::t_gutil::{xdir, xtype};
    let xp: Vec<scx_num::vector3d::Point3> = pts
        .0
        .iter()
        .map(|q| scx_num::vector3d::Point3::new(q[0], q[1], q[2]))
        .collect();
    let tol = tol.abs();
    let f = scx_algo::geom::fit::best_fit_plane(&xp, tol).map_err(|e| format!("{e:?}"))?;
    let out: FitOut = (
        xtype(f.set_type),
        f.point,
        xdir(f.direction),
        f.max_plane_gap,
        f.max_centroid_gap,
    );
    (gu_best_fit_plane().check)(&(pts.clone(), tol), &Some(out))?;
    // the pin's type, from its signed gap about the same point and normal
    let n = out.2.ok_or("a plane fit has a normal")?;
    let pin_planar = signed_gap(pts, out.1.to_array(), n) <= tol;
    if (out.0 == "Planar") == pin_planar {
        return Err(format!(
            "both fits are {}: the disagreement is not the fit's",
            out.0
        ));
    }
    Ok(out.0)
}

/// What `ps_loop` answers: the loop's area, and where each query is against it.
pub type LoopOut = Option<(f64, Vec<&'static str>)>;

/// A loop through a small set: the pin's normal is the wrong one of [`gu_small_set_plane`], and
/// the area and the containment are seen along it. The check: the set's fit is right
/// ([`small_plane`]); the area is the polygon's along the set's own normal, which is the fit's
/// (square to a linear set's line); a query within the tolerance of a segment is on the boundary,
/// one clear of the loop by the tolerance is not, and is inside by the turns the loop makes
/// about it as seen along the normal. A query as far from a segment as the tolerance, or nearer
/// the seen loop than rounding, has no one answer, nor has any at a tolerance that is NaN, nor
/// one near only a segment shorter than `SM_EFF_ZERO`, which both kernels measure from its start.
///
/// The pin also measures no distance to a segment whose ends are in one quadrant about the
/// query. For a set that is not small this is the only defect: the check asks for a query the pin
/// must miss ([`near_in_one_quadrant`]), and for the normal of the points ([`extreme`]).
/// `bug:small-point-set-fit-direction`, `bug:loop-boundary-in-one-quadrant-missed`.
pub fn ps_loop() -> PinDefect<(Pts, f64), LoopOut> {
    PinDefect {
        reason: "the pin's loop takes its normal from the plane fit, wrong for a small set; and it measures no distance to a segment whose ends are in one quadrant about the query",
        applies: Applies::Disagreeing,
        check: |(pts, tol), r| {
            use crate::t_gutil::{xdir, xpt, xtype};
            let (area, at) = r.as_ref().ok_or("scx builds this loop")?;
            let tol = tol.abs();
            let p: Vec<_> = pts.0.iter().map(|&q| xpt(q)).collect();
            let f = scx_algo::geom::fit::best_fit_plane(&p, tol).map_err(|e| format!("{e:?}"))?;
            let fit: FitOut = (
                xtype(f.set_type),
                f.point,
                xdir(f.direction),
                f.max_plane_gap,
                f.max_centroid_gap,
            );
            let set = scx_algo::point_set::PointSet::new(p, tol).map_err(|e| format!("{e:?}"))?;
            let [x, y, _] = set.frame().map(|a| a.to_array());
            if unit_scatter(pts, f.point.to_array())?.1 < 1.0 {
                small_plane(pts, tol, &fit)?;
            } else if near_in_one_quadrant(pts, tol, [x, y]) {
                // the pin's normal is right for this set, but not its boundary
                let (c, n) = fit_centre(pts, &fit)?;
                let (m, _, room) = unit_scatter(pts, c)?;
                extreme(&m, n, true, room)?;
            } else {
                return Err("the set is not small, and the pin measures each near segment".into());
            }
            let (n, d) = (
                set.normal().to_array(),
                fit.2.ok_or("the fit has a direction")?,
            );
            let off = if fit.0 == "Linear" {
                dot3(n, d).abs()
            } else {
                len3(cross3(n, d))
            };
            if off > 16.0 * GU_U {
                return Err(format!("the normal {n:?} is not the fit's {d:?}"));
            }
            loop_truth(pts, tol, n, *area, at)
        },
    }
}

/// The rounding of a distance from a query to the loop through `pts`.
fn loop_room(pts: &Pts) -> f64 {
    let far = pts.0.iter().fold(0.0_f64, |m, a| {
        m.max(biggest(a)).max(biggest(&sub3(*a, pts.0[0])))
    });
    64.0 * GU_U * far
}

/// The distance from the origin to the segment from `a` to `b`.
fn near(a: V, b: V) -> f64 {
    let ab = sub3(b, a);
    let l = dot3(ab, ab);
    let t = if l > 0.0 {
        (-dot3(a, ab) / l).clamp(0.0, 1.0)
    } else {
        0.0
    };
    len3(add3(a, scale3(ab, t)))
}

/// Whether the pin must miss the boundary for a query of `ps_loop`: a segment is within the
/// tolerance, each point is farther than it, and each segment that is not clear of the tolerance
/// has its two ends in one quadrant of `axes` about the query.
fn near_in_one_quadrant(pts: &Pts, tol: f64, axes: [V; 2]) -> bool {
    let (p, room) = (&pts.0, loop_room(pts));
    let quadrant = |v: V| axes.map(|a| dot3(v, a) > 0.0);
    crate::t_pset::queries(pts).iter().any(|&q| {
        let to: Vec<V> = p.iter().map(|&a| sub3(a, q)).collect();
        let sides = || to.iter().zip(to.iter().cycle().skip(1));
        to.iter().all(|&a| len3(a) > tol + room)
            && sides().any(|(&a, &b)| near(a, b) + room <= tol)
            && sides().all(|(&a, &b)| near(a, b) > tol + room || quadrant(a) == quadrant(b))
    })
}

fn loop_truth(pts: &Pts, tol: f64, n: V, area: f64, at: &[&str]) -> Result<(), String> {
    let p = &pts.0;
    let next = |i: usize| p[(i + 1) % p.len()];
    let size = p
        .iter()
        .fold(0.0_f64, |m, &a| m.max(biggest(&sub3(a, p[0]))));
    let want = (0..p.len())
        .map(|i| dot3(cross3(sub3(p[i], p[0]), sub3(next(i), p[0])), n))
        .sum::<f64>()
        / 2.0;
    if !area.is_finite() || (area - want).abs() > 16.0 * p.len() as f64 * GU_U * size * size {
        return Err(format!("the area {area:e} is not {want:e}"));
    }
    let qs = crate::t_pset::queries(pts);
    if qs.len() != at.len() {
        return Err(format!("{} answers to {} queries", at.len(), qs.len()));
    }
    if tol.is_nan() {
        // no query is within or clear of a tolerance that is no number
        return Ok(());
    }
    let room = loop_room(pts);
    let flat = |a: V| sub3(a, scale3(n, dot3(a, n)));
    for (&q, &got) in qs.iter().zip(at) {
        let about = |i: usize| (sub3(p[i], q), sub3(next(i), q));
        let edge = (0..p.len())
            .map(|i| near(about(i).0, about(i).1))
            .fold(f64::MAX, f64::min);
        // both kernels measure a segment shorter than `SM_EFF_ZERO` from its start only
        let told = (0..p.len())
            .map(|i| match about(i) {
                (a, _) if len3(sub3(next(i), p[i])) < 1.01 * NO_LENGTH => len3(a),
                (a, b) => near(a, b),
            })
            .fold(f64::MAX, f64::min);
        let seen = (0..p.len())
            .map(|i| near(flat(about(i).0), flat(about(i).1)))
            .fold(f64::MAX, f64::min);
        let want = if told + room <= tol {
            "OnBoundary"
        } else if edge <= tol + room || seen <= room {
            continue;
        } else {
            let turn: f64 = (0..p.len())
                .map(|i| {
                    let (a, b) = (flat(about(i).0), flat(about(i).1));
                    scx_num::fmath::atan2(dot3(cross3(a, b), n), dot3(a, b))
                })
                .sum::<f64>()
                / std::f64::consts::TAU;
            match turn.abs().round() {
                0.0 => "Outside",
                1.0 => "Inside",
                _ => "Unknown",
            }
        };
        if got != want {
            return Err(format!("{q:?} is {want}, not {got}"));
        }
    }
    Ok(())
}

/// `bug:best-fit-plane-ignores-points-below`.
pub fn ps_set() -> PinDefect<(Pts, f64), Option<SetOut>> {
    PinDefect {
        reason: "the pin's set takes its type from the signed-gap plane fit; and its tight box (five rotations and a hull-edge turn) is not the least-area box scx's rotating calipers find",
        applies: Applies::Disagreeing,
        check: |(pts, tol), r| {
            let out = r.as_ref().ok_or("scx builds this set")?;
            match ps_fit_moved(pts, *tol) {
                Ok(kind) if out.0 == kind => Ok(()),
                Ok(kind) => Err(format!("the set is {}, its fit {kind}", out.0)),
                Err(_) => ps_set_truth(pts, *tol, out),
            }
        },
    }
}

/// `bug:best-fit-plane-ignores-points-below`.
pub fn ps_tight_about() -> PinDefect<(Pts, f64, V), Option<Option<XBox>>> {
    PinDefect {
        reason: "the pin's set takes its type, which picks the alignment, from the signed-gap plane fit; its tight box is not the least-area box scx's rotating calipers find; and its unitize_or_z loses a z whose squared length is past f64::MAX or under SM_EFF_ZERO_SQ",
        applies: Applies::Disagreeing,
        check: |(pts, tol, z), r| {
            if ps_unitize_lost(z) {
                let b = r.as_ref().ok_or("scx takes this z")?;
                // no points: no box either side
                return match b {
                    Some(_) => ps_box_along(b, *z),
                    None => Err("the pin and scx both have no box".into()),
                };
            }
            let b = r.as_ref().ok_or("scx takes this z")?;
            ps_fit_moved(pts, *tol)
                .map(|_| ())
                .or_else(|_| ps_tight_least(pts, b, Some(*z)))
        },
    }
}

/// The box's third vector is `z`'s direction (the check for a `z` the pin loses).
fn ps_box_along(b: &Option<XBox>, z: V) -> Result<(), String> {
    let (v, _) = b.as_ref().ok_or("scx boxes these points")?;
    along(v[2].to_array(), z)
}

/// `bug:best-fit-plane-ignores-points-below`.
pub fn ps_with_normal() -> PinDefect<(Pts, f64, V), Option<SetOut>> {
    PinDefect {
        reason: "the pin's unitize_or_z loses a normal whose squared length is past f64::MAX or under SM_EFF_ZERO_SQ, and fits the points instead; and its tight box is not the least-area box scx's rotating calipers find",
        applies: Applies::Disagreeing,
        check: |(pts, _, n), r| {
            let (kind, c, normal, _, tight) = r.as_ref().ok_or("scx builds this set")?;
            if *kind != "Planar" {
                return Err(format!("a set with a given normal is {kind}"));
            }
            along(normal.ok_or("a set has a normal")?, *n)?;
            if ps_unitize_lost(n) {
                return match tight {
                    Some(_) => ps_box_along(tight, *n),
                    None => Ok(()),
                };
            }
            let k = pts.0.len().max(1) as f64;
            let mean = pts
                .0
                .iter()
                .fold([0.0; 3], |s, q| add3(s, scale3(*q, 1.0 / k)));
            let size = pts.0.iter().fold(1.0_f64, |m, q| m.max(biggest(q)));
            if len3(sub3(c.to_array(), mean)) > 1e-12 * size {
                return Err(format!("centroid {c:?}, mean {mean:?}"));
            }
            ps_tight_least(pts, tight, Some(*n))
        },
    }
}

/// `Frame::new(origin, z, x_hint)` against `SetSTEPCanonical`: the pin keeps an origin that
/// is not finite, and picks an arbitrary x where the hint has no direction off z (scx
/// refuses: there is no x to take), and crosses the hint as given, so one too short passes
/// for parallel and one too long overflows; it refuses an axis whose squared length
/// overflows, and keeps NaN axes for one that is not finite. The check: no frame where the origin is not finite, z or the hint has no
/// direction, or the hint lies along z; otherwise unit square axes with x the hint's part
/// square to z, `y = z × x`, and the point mapped by those axes.
/// `bug:unit-of-extreme-vector`.
pub fn frame_new() -> PinDefect<(V, V, V, V), FrameOut> {
    PinDefect {
        reason: "the pin frames no direction, overflows on long axes and keeps a non-finite origin",
        applies: Applies::Disagreeing,
        check: |&(o, z, h, q), r| {
            let (Some(zd), Some(hd)) = (dir3(z), dir3(h)) else {
                return match r {
                    None => Ok(()),
                    Some(_) => Err("no direction: no frame".into()),
                };
            };
            let lc = len3(cross3(zd, hd));
            if !finite(&o) || lc < NO_LENGTH / 2.0 {
                return match r {
                    None => Ok(()),
                    Some(_) => Err("no x direction or origin: no frame".into()),
                };
            }
            let Some(([x, y, zz], p)) = r else {
                return if lc < 2.0 * NO_LENGTH {
                    Ok(())
                } else {
                    Err("a frame exists".into())
                };
            };
            near3("z", *zz, zd, 8.0 * f64::EPSILON)?;
            let want_x = direction(sub3(hd, scale3(zd, dot3(hd, zd))));
            near3("x", *x, want_x, 16.0 * f64::EPSILON / lc)?;
            near3("y", *y, cross3(zd, want_x), 32.0 * f64::EPSILON / lc)?;
            let want_p = add3(
                o,
                add3(scale3(*x, q[0]), add3(scale3(*y, q[1]), scale3(*zz, q[2]))),
            );
            if !finite(&q) || !finite(&want_p) {
                return Ok(());
            }
            let size = biggest(&o) + biggest(&q);
            near3(
                "the point",
                *p,
                want_p,
                16.0 * f64::EPSILON * size.max(f64::MIN_POSITIVE),
            )
        },
    }
}

// ---- scx-nurbs-surface ----------------------------------------------------------------------

use crate::t_nurbs_surface::{Homog, Raw, Read};

/// Why `r` is not a NURBS surface, or `None` when it is one: the definition, as scx's rulings
/// read it.
///
/// A surface is a tensor product of two bases, each of a degree from 1 to 31 (the cap ruled for
/// scx-nurbs; the pin's is 17) on finite non-decreasing knots, `n + p + 1` of them for `n`
/// points along it, with a non-empty domain `[U[p], U[n]]`. Ends need not be clamped (the
/// basis is defined on the domain all the same) and a knot may repeat up to `p + 1` times
/// at the ends, `p` times inside the domain (a break, `p + 1` inside, splits it into two
/// surfaces whose limits differ: 04, 11-27). Every control point and its `w P` are finite;
/// every weight is finite and positive (scaling all weights leaves the surface unchanged, so
/// there is no range beyond that).
fn not_a_surface(r: &Raw) -> Option<String> {
    let (p, q) = r.degrees;
    let n = r.points.len();
    if r.cols == 0 || !n.is_multiple_of(r.cols) {
        return Some(format!("{n} points do not fill rows of {}", r.cols));
    }
    let rows = n / r.cols;
    for (axis, d, k, count) in [("u", p, &r.knots_u, rows), ("v", q, &r.knots_v, r.cols)] {
        if !(1..=31).contains(&d) {
            return Some(format!("{axis} degree {d}"));
        }
        if k.len() != count + d + 1 {
            return Some(format!(
                "{} {axis} knots for {count} points of degree {d}",
                k.len()
            ));
        }
        if k.iter().any(|x| !x.is_finite()) || k.windows(2).any(|w| w[1] < w[0]) {
            return Some(format!("{axis} knots not finite and non-decreasing"));
        }
        if count <= d {
            return Some(format!("{count} {axis} points for degree {d}"));
        }
        let (low, high) = (k[d], k[count]);
        if low == high {
            return Some(format!("empty {axis} domain"));
        }
        let run = |x: f64| k.iter().filter(|&&y| y == x).count();
        if k.iter().any(|&x| run(x) > d + 1) {
            return Some(format!("an {axis} knot repeats more than {} times", d + 1));
        }
        if k.iter().any(|&x| low < x && x < high && run(x) > d) {
            return Some(format!("a break in the {axis} domain"));
        }
    }
    if r.points.iter().flatten().any(|x| !x.is_finite()) {
        return Some("a control point is not finite".to_owned());
    }
    if let Some(w) = &r.weights {
        if w.len() != n {
            return Some(format!("{} weights for {n} points", w.len()));
        }
        if w.iter().any(|w| !(w.is_finite() && *w > 0.0)) {
            return Some("a weight is not finite and positive".to_owned());
        }
        if r.hom().iter().flatten().any(|x| !x.is_finite()) {
            return Some("a weighted point w P is not finite".to_owned());
        }
    }
    None
}

/// Checks scx's answer on `r` against [`not_a_surface`]: refused exactly when `r` is not a
/// surface, and built unchanged (the exact doubles given, `w P` as given) when it is. A built
/// surface must also be one the testkit's exact model takes.
fn surface_answer(r: &Raw, built: &Option<Read>) -> Result<(), String> {
    match (not_a_surface(r), built) {
        (Some(_), None) => Ok(()),
        (Some(why), Some(_)) => Err(format!("scx built a surface from {}: {why}", r.edit)),
        (None, None) => Err(format!("scx refused a surface ({})", r.edit)),
        (None, Some(b)) => {
            r.data()
                .exact()
                .map_err(|e| format!("the exact model refuses it: {e:?}"))?;
            let want: Read = (
                r.degrees.0,
                r.degrees.1,
                r.knots_u.clone(),
                r.knots_v.clone(),
                r.hom(),
            );
            let same = |a: &[f64], b: &[f64]| {
                a.len() == b.len() && a.iter().zip(b).all(|(x, y)| x.to_bits() == y.to_bits())
            };
            let pts = |v: &[[f64; 4]]| v.iter().flatten().copied().collect::<Vec<_>>();
            if b.0 == want.0
                && b.1 == want.1
                && same(&b.2, &want.2)
                && same(&b.3, &want.3)
                && same(&pts(&b.4), &pts(&want.4))
            {
                Ok(())
            } else {
                Err("scx's surface is not the data given".to_owned())
            }
        }
    }
}

/// `NurbsSurface::new` where scx and the pin disagree on acceptance. The pin's `Surface::new`
/// then `is_valid` refuses what is a surface: unclamped ends (`validate` wants end multiplicity
/// exactly `p + 1`), degrees 18 to 31 (its cap is 17), and weights outside `[1e-3, 100]`
/// (`weights_are_valid`; the surface does not change when every weight is scaled, so no
/// range is a property of it). It builds what is not one: NaN weights (`w < 1e-3` and
/// `w > 100` are both false), NaN interior knots (`validate` compares with `<`), infinite or
/// NaN control points, and `w P` that overflows (nothing checks a coordinate). Truth: the
/// definition ([`not_a_surface`]); scx must answer by it, exactly ([`surface_answer`]).
/// `bug:spline-surface-accepts-nonsense`, `bug:spline-limits-narrower`.
pub fn nurbs_surface_new() -> PinDefect<(Raw,), Option<Read>> {
    PinDefect {
        reason: "the pin's is_valid refuses unclamped, high-degree and wide-weight surfaces, \
                 and passes NaN weights and knots and non-finite points",
        applies: Applies::Disagreeing,
        check: |(r,), b| surface_answer(r, b),
    }
}

/// `NurbsSurface::from_homogeneous`, as [`nurbs_surface_new`]: the same inputs, given as
/// `(w P, w)`.
/// `bug:spline-surface-accepts-nonsense`, `bug:spline-limits-narrower`.
pub fn nurbs_surface_from_homogeneous() -> PinDefect<(Homog,), Option<Read>> {
    PinDefect {
        reason: "as nurbs_surface_new",
        applies: Applies::Disagreeing,
        check: |(h,), b| surface_answer(&h.0, b),
    }
}

// ---- scx-nurbs-surface: IGES 128 ----------------------------------------------------------

use crate::t_nurbs_surface_iges::Ent;

/// Why `e` is not IGES 128 data for a surface, or `None` when it is: the entity's definition,
/// as scx's rulings read it.
///
/// The net is a whole rectangle with one weight per point; no knot strictly inside the bounds
/// repeats `p + 1` times (a break: two surfaces); each degree is from 1 to 31 and
/// the knots number `points + degree + 1` along it, finite and non-decreasing; the bounds
/// satisfy `U[p] <= U(0) < U(1) <= U[m - p]` (and the same in v); every point is finite, every
/// weight finite and positive, and `w P` finite when the weights differ.
fn not_an_entity(e: &Ent) -> Option<String> {
    if !e.net_is_whole() {
        return Some("the net is not a rectangle with a weight per point".to_owned());
    }
    let rows = e.rows();
    let axes = [
        ("u", e.degrees.0, &e.knots_u, rows, e.u),
        ("v", e.degrees.1, &e.knots_v, e.cols, e.v),
    ];
    for (axis, d, k, count, b) in axes {
        if !(1..=31).contains(&d) {
            return Some(format!("{axis} degree {d}"));
        }
        if k.len() != count + d + 1 {
            return Some(format!(
                "{} {axis} knots for {count} points of degree {d}",
                k.len()
            ));
        }
        if k.iter().any(|x| !x.is_finite()) || k.windows(2).any(|w| w[1] < w[0]) {
            return Some(format!("{axis} knots not finite and non-decreasing"));
        }
        if !(k[d] <= b[0] && b[0] < b[1] && b[1] <= k[k.len() - 1 - d]) {
            return Some(format!("{axis} bounds {b:?} outside the domain"));
        }
        let run = |x: f64| k.iter().filter(|&&y| y == x).count();
        if k.iter().any(|&x| b[0] < x && x < b[1] && run(x) > d) {
            return Some(format!("a break in the {axis} domain"));
        }
    }
    if e.points.iter().flatten().any(|x| !x.is_finite()) {
        return Some("a control point is not finite".to_owned());
    }
    if e.weights.iter().any(|w| !(w.is_finite() && *w > 0.0)) {
        return Some("a weight is not finite and positive".to_owned());
    }
    let w0 = e.weights[0];
    if e.weights.iter().any(|&w| w != w0)
        && e.points
            .iter()
            .zip(&e.weights)
            .any(|(p, &w)| p.iter().any(|x| !(x * w).is_finite()))
    {
        return Some("a weighted point w P is not finite".to_owned());
    }
    None
}

/// Whether an end knot of `e` is repeated more than `p + 1` times. scx drops the surplus
/// knots with their rows and columns (exact: the dropped basis functions are zero on the
/// domain, proved by the unit test `surplus_end_knots_drop_exactly`); the testkit's exact model
/// takes no such knots, so these are checked structurally here.
fn has_surplus_end_knots(e: &Ent) -> bool {
    [(e.degrees.0, &e.knots_u), (e.degrees.1, &e.knots_v)]
        .into_iter()
        .any(|(p, k)| {
            let run = |x: Option<&f64>| k.iter().filter(|&&y| Some(&y) == x).count();
            run(k.first()) > p + 1 || run(k.last()) > p + 1
        })
}

/// Checks scx's answer on `e` against [`not_an_entity`]: refused exactly when `e` is not an
/// entity; otherwise a surface of the entity's degrees clamped to its bounds, and (when the
/// repairs keep the surface) the entity's own surface on the bounds, by the testkit's exact
/// evaluation, to rounding.
fn iges_answer(e: &Ent, built: &Option<Read>) -> Result<(), String> {
    use scx_testkit::nurbs::{Side, Surface};
    match (not_an_entity(e), built) {
        (Some(_), None) => return Ok(()),
        (Some(why), Some(_)) => return Err(format!("scx built a surface from {}: {why}", e.edit)),
        (None, None) => return Err(format!("scx refused an entity ({})", e.edit)),
        (None, Some(_)) => {}
    }
    let Some((p, q, ku, kv, hom)) = built else {
        return Ok(());
    };
    if (*p, *q) != e.degrees {
        return Err("the degrees changed".to_owned());
    }
    for (d, k, b) in [(*p, ku, e.u), (*q, kv, e.v)] {
        let clamped = k.len() > 2 * d + 1
            && k.iter().take(d + 1).all(|&x| x == b[0])
            && k.iter().rev().take(d + 1).all(|&x| x == b[1])
            && k.windows(2).all(|w| w[0] <= w[1]);
        if !clamped {
            return Err(format!("knots {k:?} are not clamped to {b:?}"));
        }
    }
    if hom.len() != (ku.len() - p - 1) * (kv.len() - q - 1) {
        return Err("the net does not fit the knots".to_owned());
    }
    // The exact evaluation is rational arithmetic on doubles of every exponent: small nets of
    // moderate weights only (the rest are checked structurally above).
    let moderate = e.weights.iter().all(|w| (1e-3..=1e3).contains(w));
    if has_surplus_end_knots(e) || e.points.len() > 20 || !moderate {
        return Ok(());
    }
    let want = Surface::<3>::new(
        (*p, *q),
        &e.knots_u,
        &e.knots_v,
        &e.points,
        Some(&e.weights),
    )
    .map_err(|x| format!("the exact model refuses the entity: {x:?}"))?;
    let (weighted, weights): (Vec<[f64; 3]>, Vec<f64>) =
        hom.iter().map(|h| ([h[0], h[1], h[2]], h[3])).unzip();
    let got = Surface::<3>::from_homogeneous((*p, *q), ku, kv, &weighted, &weights)
        .map_err(|x| format!("the exact model refuses the result: {x:?}"))?;
    // Two samples per direction: the exact evaluation is rational arithmetic.
    for i in 0..2 {
        for j in 0..2 {
            let uv = (
                e.u[0] + (e.u[1] - e.u[0]) * (0.13 + 0.5 * f64::from(i)),
                e.v[0] + (e.v[1] - e.v[0]) * (0.27 + 0.4 * f64::from(j)),
            );
            let side = (Side::Above, Side::Above);
            let (a, b) = (
                want.point(uv, side).map_err(|x| format!("{x:?}"))?,
                got.point(uv, side).map_err(|x| format!("{x:?}"))?,
            );
            for (x, y) in a.rounded.iter().zip(&b.rounded) {
                if (x - y).abs() > 1e-6 * (1.0 + x.abs()) {
                    return Err(format!("{} differs at {uv:?}: {x} against {y}", e.edit));
                }
            }
        }
    }
    Ok(())
}

/// `from_iges` where scx and the pin disagree. The pin's `N_Iges128Srf` refuses what is an
/// entity: degrees 18 to 31 (its cap is 17) and weights outside `[1e-3, 100]` (the surface
/// does not change when every weight is scaled). It reads a prefix of arrays longer than its
/// counts say, builds from NaN knots, bounds and points and from `w P` that overflows
/// (`up > v[0]` is false for NaN; nothing checks a coordinate; a NaN weight is refused since
/// #35741), and
/// "repairs" by averaging control points: a break (an interior knot repeated `p + 1` times, two
/// surfaces) and a surplus end knot (it drops the point after the first, where the first is the
/// one whose basis function is zero on the domain). Both change the surface. Truth: the
/// definition ([`not_an_entity`]): scx refuses the break and drops the surplus end knot with its
/// row or column, exactly; a surface it builds is clamped to the bounds and is the entity's
/// surface on them ([`iges_answer`]).
/// `bug:iges-surface-altered-on-read`.
pub fn iges_128_surface() -> PinDefect<(Ent,), Option<Read>> {
    PinDefect {
        reason: "the pin refuses degrees above 17 and weights outside [1e-3, 100], reads a \
                 prefix of long arrays, passes NaN knots, bounds and points, and \
                 averages away breaks and surplus end knots, changing the surface",
        applies: Applies::Disagreeing,
        check: |(e,), b| iges_answer(e, b),
    }
}

// ---- scx-nurbs-surface edits ----------------------------------------------------------------

use crate::t_nurbs_surface_edit::{Along, Raise};
use scx_nurbs_surface::ParamAxis;

/// The exact surface both sides are given: the homogeneous points `(w P, w)` as stored.
pub fn stored(r: &Raw) -> Result<tk::Surface<3>, String> {
    let hom = r.hom();
    match &r.weights {
        None => tk::Surface::new(r.degrees, &r.knots_u, &r.knots_v, &r.points, None),
        Some(_) => {
            let wp: Vec<[f64; 3]> = hom.iter().map(|h| [h[0], h[1], h[2]]).collect();
            let w: Vec<f64> = hom.iter().map(|h| h[3]).collect();
            tk::Surface::from_homogeneous(r.degrees, &r.knots_u, &r.knots_v, &wp, &w)
        }
    }
    .map_err(|e| format!("{e:?}"))
}

/// The exact surface a read-back denotes.
fn read_surface((p, q, ku, kv, hom): &Read) -> Result<tk::Surface<3>, String> {
    let wp: Vec<[f64; 3]> = hom.iter().map(|h| [h[0], h[1], h[2]]).collect();
    let w: Vec<f64> = hom.iter().map(|h| h[3]).collect();
    tk::Surface::from_homogeneous((*p, *q), ku, kv, &wp, &w).map_err(|e| format!("{e:?}"))
}

/// How far `got` is from `want` (rounded): `INFINITY` for other degrees or knots, else the
/// largest difference of homogeneous coordinates over the largest of them (at least 1).
pub fn surface_off(got: &Read, want: &tk::Surface<3>) -> f64 {
    let d = want.rounded();
    let (p, q, ku, kv, hom) = got;
    if (*p, *q) != d.degrees || *ku != d.knots_u || *kv != d.knots_v || hom.len() != d.points.len()
    {
        return f64::INFINITY;
    }
    let ws = d.weights.unwrap_or_else(|| vec![1.0; d.points.len()]);
    let want: Vec<[f64; 4]> = d
        .points
        .iter()
        .zip(&ws)
        .map(|(p, &w)| [w * p[0], w * p[1], w * p[2], w])
        .collect();
    let scale = want.iter().flatten().fold(1.0_f64, |m, x| m.max(x.abs()));
    hom.iter()
        .zip(&want)
        .flat_map(|(a, b)| a.iter().zip(b).map(|(x, y)| (x - y).abs()))
        .fold(0.0, worst)
        / scale
}

/// `scx_nurbs_surface::NurbsSurface::elevate`: where scx answers it is within `1e-12` of the
/// exact elevation (`1e-11` from degree 9, kept from when the curve elevation was A5.9's);
/// it does not refuse (the pin's answer, which once excused a refusal, is no longer called,
/// 80 QK12b).
/// `bug:spline-degree-raise-unstable`.
pub fn nurbs_surface_elevate() -> PinDefect<(Raise,), Option<Read>> {
    PinDefect {
        reason: "the pin's A5.9 loses the surface across near-coincident knots, as for curves",
        applies: Applies::Disagreeing,
        check: |(a,), r| {
            let e = &a.0;
            let t = stored(&e.r)?;
            let Some(x) = r else {
                return Err("scx refused".to_owned());
            };
            let want = match e.axis {
                ParamAxis::U => t.elevate_u(e.times),
                ParamAxis::V => t.elevate_v(e.times),
            }
            .map_err(|err| format!("{err:?}"))?;
            let p = match e.axis {
                ParamAxis::U => e.r.degrees.0,
                ParamAxis::V => e.r.degrees.1,
            };
            let tol = if p >= 9 { 1e-11 } else { 1e-12 };
            let off = surface_off(x, &want);
            if off <= tol {
                Ok(())
            } else {
                Err(format!("scx is {off:e} from the exact elevation"))
            }
        },
    }
}

/// `scx_nurbs_surface::NurbsSurface::reversed`: scx negates the parameter (`t` to `-t`,
/// the domain `[a, b]` to `[-b, -a]`), as the curves' reversal does (research 63 §3.9);
/// the pin reflects the knots about `U[0] + U[m]`, which rounds them and moves the domain
/// to `[U[0] + U[m] - b, U[0] + U[m] - a]`. The answers differ by a shift of the parameter,
/// so they disagree wherever the knots are not symmetric about zero. The check: scx's knots
/// are exactly the given ones negated in reverse order, its net is the given net flipped
/// exactly, and (degrees up to 3) it is the original surface at `-t` from the other side.
/// `bug:reversed-surface-domain`.
pub fn nurbs_surface_reversed() -> PinDefect<(Along,), Option<Read>> {
    PinDefect {
        reason: "the pin reflects the knots about U[0] + U[m]; scx negates the parameter",
        applies: Applies::Disagreeing,
        check: |(a,), r| {
            let e = &a.0;
            let x = r.as_ref().ok_or("scx refused")?;
            let (knots, rows, cols) = match e.axis {
                ParamAxis::U => (&e.r.knots_u, e.r.rows(), e.r.cols),
                ParamAxis::V => (&e.r.knots_v, e.r.rows(), e.r.cols),
            };
            let got = match e.axis {
                ParamAxis::U => &x.2,
                ParamAxis::V => &x.3,
            };
            let want: Vec<f64> = knots.iter().rev().map(|k| -k).collect();
            if *got != want {
                return Err(format!("scx's knots are {got:?}, not {want:?}"));
            }
            let hom = e.r.hom();
            for i in 0..rows {
                for j in 0..cols {
                    let (fi, fj) = match e.axis {
                        ParamAxis::U => (rows - 1 - i, j),
                        ParamAxis::V => (i, cols - 1 - j),
                    };
                    if x.4[i * cols + j] != hom[fi * cols + fj] {
                        return Err(format!("point ({i}, {j}) is not the flipped point"));
                    }
                }
            }
            // The exact references are slow at high degree; the structure above is the
            // definition, the points a cross-check on the low degrees.
            if e.r.degrees.0.max(e.r.degrees.1) > 3 {
                return Ok(());
            }
            let (t, rev) = (stored(&e.r)?, read_surface(x)?);
            let ((u0, u1), (v0, v1)) = t.domain();
            let uv = (u0 + 0.3 * (u1 - u0), v0 + 0.9 * (v1 - v0));
            let (back, side) = match e.axis {
                ParamAxis::U => ((-uv.0, uv.1), (tk::Side::Below, tk::Side::Above)),
                ParamAxis::V => ((uv.0, -uv.1), (tk::Side::Above, tk::Side::Below)),
            };
            let above = (tk::Side::Above, tk::Side::Above);
            let g = rev
                .point(back, above)
                .map_err(|e| format!("{e:?}"))?
                .rounded;
            let w = t.point(uv, side).map_err(|e| format!("{e:?}"))?.rounded;
            if g.iter()
                .zip(&w)
                .any(|(a, b)| (a - b).abs() > 1e-9 * (1.0 + b.abs()))
            {
                return Err(format!("at {uv:?}: {g:?} reversed, {w:?} original"));
            }
            Ok(())
        },
    }
}

// ---- scx-curve ------------------------------------------------------------------------------

use crate::t_curve::{Angle, ConicIn, GoodConic, LineIn, axes2, axes3};
use scx_testkit::analytic;
use scx_testkit::dd::Dd;

/// The definition of a line: finite data and a direction no shorter than `EFF_ZERO` (the
/// pin's own degenerate-line threshold). scx builds exactly that line, as given, and refuses
/// the rest.
fn line_answer(o: &[f64], d: &[f64], got: &Option<Vec<f64>>) -> Result<(), String> {
    let finite = o.iter().chain(d).all(|x| x.is_finite());
    let length = d.iter().map(|x| x * x).sum::<f64>().sqrt();
    let is_line = finite && length >= scx_num::math::EFF_ZERO;
    let want = is_line.then(|| o.iter().chain(d).copied().collect::<Vec<_>>());
    if *got == want {
        Ok(())
    } else {
        Err(format!("the definition gives {want:?}"))
    }
}

/// `Line::new` where the pin builds what is no line: `Line::infinite` divides by the length,
/// so a zero direction gives NaN data and a non-finite one is kept. Truth: [`line_answer`].
/// `bug:curve-built-from-no-direction`.
pub fn curve_line_new() -> PinDefect<(LineIn,), Option<Vec<f64>>> {
    PinDefect {
        reason: "the pin builds lines from zero and non-finite directions",
        applies: Applies::Disagreeing,
        check: |(l,), r| line_answer(&l.o, &l.d, r),
    }
}

/// `Line::through` where the pin builds what is no line: `from_points` turns a segment
/// shorter than `EFF_ZERO` into the X axis over `[0, 0]` and keeps non-finite points.
/// Truth: [`line_answer`] on `(start, end - start)`.
/// `bug:curve-built-from-no-direction`.
pub fn curve_line_through() -> PinDefect<(LineIn,), Option<Vec<f64>>> {
    PinDefect {
        reason: "the pin turns a degenerate segment into the X axis over [0, 0]",
        applies: Applies::Disagreeing,
        check: |(l,), r| {
            let d: Vec<f64> = l.d.iter().zip(&l.o).map(|(e, s)| e - s).collect();
            line_answer(&l.o, &d, r)
        },
    }
}

/// `Line2::new`, as [`curve_line_new`] on the x and y coordinates.
/// `bug:curve-built-from-no-direction`.
pub fn curve_line2_new() -> PinDefect<(LineIn,), Option<Vec<f64>>> {
    PinDefect {
        reason: "as curve_line_new",
        applies: Applies::Disagreeing,
        check: |(l,), r| line_answer(&l.o[..2], &l.d[..2], r),
    }
}

/// The definition of a conic: finite radii above `EFF_ZERO` (the pin's circle rule, for
/// both radii). scx builds exactly that conic on its frame, and refuses the rest.
fn conic_answer(
    axes: ([f64; 3], [f64; 3], [f64; 3]),
    a: f64,
    b: f64,
    got: &Option<Vec<f64>>,
) -> Result<(), String> {
    let ok = |r: f64| r.is_finite() && r > scx_num::math::EFF_ZERO;
    let want = (ok(a) && ok(b)).then(|| {
        let mut v: Vec<f64> = [axes.0, axes.1, axes.2].iter().flatten().copied().collect();
        v.extend([a, b]);
        v
    });
    if *got == want {
        Ok(())
    } else {
        Err(format!("the definition gives {want:?}"))
    }
}

/// `Circle::new` where the pin builds what is no circle: `create_canonical_circle` refuses
/// a NaN radius or one not above `EFF_ZERO`, but builds an infinite one. Truth:
/// [`conic_answer`].
/// `bug:curve-built-from-no-direction`.
pub fn curve_circle_new() -> PinDefect<(ConicIn,), Option<Vec<f64>>> {
    PinDefect {
        reason: "the pin builds a circle of infinite radius",
        applies: Applies::Disagreeing,
        check: |(c,), r| conic_answer(axes3(c), c.a, c.a, r),
    }
}

/// `Ellipse::new` where the pin builds what is no ellipse: `Ellipse::new` checks no radius,
/// so zero, negative, infinite and NaN radii build. Truth: [`conic_answer`].
/// `bug:curve-built-from-no-direction`.
pub fn curve_ellipse_new() -> PinDefect<(ConicIn,), Option<Vec<f64>>> {
    PinDefect {
        reason: "the pin's Ellipse::new builds any radii",
        applies: Applies::Disagreeing,
        check: |(c,), r| conic_answer(axes3(c), c.a, c.b, r),
    }
}

/// `Circle2::new`, as [`curve_circle_new`].
/// `bug:curve-built-from-no-direction`.
pub fn curve_circle2_new() -> PinDefect<(ConicIn,), Option<Vec<f64>>> {
    PinDefect {
        reason: "as curve_circle_new",
        applies: Applies::Disagreeing,
        check: |(c,), r| conic_answer(axes2(c), c.a, c.a, r),
    }
}

/// `Ellipse2::new`, as [`curve_ellipse_new`].
/// `bug:curve-built-from-no-direction`.
pub fn curve_ellipse2_new() -> PinDefect<(ConicIn,), Option<Vec<f64>>> {
    PinDefect {
        reason: "as curve_ellipse_new",
        applies: Applies::Disagreeing,
        check: |(c,), r| conic_answer(axes2(c), c.a, c.b, r),
    }
}

/// A conic's point and derivatives against the double-double truth at the radian angle,
/// each coordinate within 6 roundings of its terms' size (`|o| + |a x| + |b y|`). For a
/// non-finite angle every coordinate is NaN.
fn conic_jet_answer<const N: usize>(
    axes: ([f64; 3], [f64; 3], [f64; 3]),
    a: f64,
    b: f64,
    t: f64,
    got: &[[f64; N]],
) -> Result<(), String> {
    if !t.is_finite() {
        return if got.iter().flatten().all(|x| x.is_nan()) {
            Ok(())
        } else {
            Err(format!("not NaN at t = {t}: {got:?}"))
        };
    }
    let (o, x, y) = axes;
    let r = analytic::Ellipse {
        frame: analytic::Frame {
            origin: o,
            x,
            y,
            z: [0.0, 0.0, 1.0],
        },
        semi_x: a,
        semi_y: b,
    };
    let want = r.derivs(t, 3);
    for (k, v) in got.iter().enumerate() {
        for i in 0..N {
            let w = want[k][i];
            let o_i = if k == 0 { o[i].abs() } else { 0.0 };
            let scale = o_i + (a * x[i]).abs() + (b * y[i]).abs();
            let err = (Dd::new(v[i]) - w).abs().hi;
            if err > 6.0 * U * scale + f64::MIN_POSITIVE {
                return Err(format!(
                    "C^({k})[{i}] = {} off the truth {w:?} by {err}",
                    v[i]
                ));
            }
        }
    }
    Ok(())
}

/// A conic's point or jet where the pin is off the truth: the pin evaluates at the angle in
/// degrees, `t 180 / pi` rounded and folded into `[0, 360]`, then `* pi / 180` again, two
/// roundings of the angle that grow with `|t|` and its derivatives carry `(pi / 180)^k` rounded per factor. A coordinate that cancels
/// near zero differs past the relative tolerance too. scx takes `sin_cos` of the radian
/// angle itself. Truth: [`conic_jet_answer`].
/// `bug:conic-evaluation-through-degrees`.
const CONIC_STEP: &str = "the pin's degree round trip of the angle";

macro_rules! conic_defects {
    ($($name:ident: $r:ty, $axes:ident, $circle:expr, $wrap:expr;)*) => {$(
        #[doc = concat!("`", stringify!($name), "`: see [`CONIC_STEP`].")]
        pub fn $name() -> PinDefect<(GoodConic, Angle), $r> {
            PinDefect {
                reason: CONIC_STEP,
                applies: Applies::Disagreeing,
                check: |(c, t), r| {
                    let c = &c.0;
                    let b = if $circle { c.a } else { c.b };
                    conic_jet_answer($axes(c), c.a, b, t.0, $wrap(r))
                },
            }
        }
    )*};
}

fn one<const N: usize>(r: &[f64; N]) -> &[[f64; N]] {
    core::slice::from_ref(r)
}

fn all<const N: usize>(r: &Vec<[f64; N]>) -> &[[f64; N]] {
    r
}

conic_defects! {
    curve_circle_point: [f64; 3], axes3, true, one;
    curve_circle_jet: Vec<[f64; 3]>, axes3, true, all;
    curve_ellipse_point: [f64; 3], axes3, false, one;
    curve_ellipse_jet: Vec<[f64; 3]>, axes3, false, all;
    curve_circle2_point: [f64; 2], axes2, true, one;
    curve_circle2_jet: Vec<[f64; 2]>, axes2, true, all;
    curve_ellipse2_point: [f64; 2], axes2, false, one;
    curve_ellipse2_jet: Vec<[f64; 2]>, axes2, false, all;
}

// ---- scx-curve queries (`t_curve_query`) -----------------------------------------------------

use crate::t_curve_query::{NurbsAt, OnConic};

/// The limiting direction from `side` by its definition: the first derivative `C^(k)` that
/// does not vanish, signed `(-1)^(k-1)` from below; `None` when all vanish. A derivative
/// vanishes when it is shorter than `1.1 EFF_ZERO (1 + max|C(u)|)`, the contract's floor, so
/// a first derivative of `1e-18` (a tripled point a hair past the knot, a weight of `1e-12`)
/// counts as zero. The exact derivatives are the testkit's, rounded once. The tolerance is
/// `1e-9`: a derivative past the first of a rational curve loses digits to the spread of its
/// weights (`1e-11` at a spread of `1e6`).
fn tangent_answer(a: &NurbsAt, from_left: bool, got: &Option<[f64; 3]>) -> Result<(), String> {
    let side = if from_left {
        tk::Side::Above
    } else {
        tk::Side::Below
    };
    let c = a.0.curve.exact().map_err(|e| format!("{e:?}"))?;
    let d = c.derivs(a.0.u, side, 8).map_err(|e| format!("{e:?}"))?;
    let max = d[0].rounded.iter().fold(0.0_f64, |m, x| m.max(x.abs()));
    let floor = 1.1 * scx_num::math::EFF_ZERO * (1.0 + max);
    let first = d
        .iter()
        .enumerate()
        .skip(1)
        .find(|(_, e)| e.rounded.iter().map(|x| x * x).sum::<f64>() >= floor * floor);
    let want = first.and_then(|(k, e)| {
        let flip = side == tk::Side::Below && k % 2 == 0;
        let v = e.rounded.map(|x| if flip { -x } else { x });
        let v = scx_num::vector3d::Vec3::from(v);
        (v / v.max_dimension())
            .normalized()
            .map(|u| u.as_vec().to_array())
    });
    let ok = match (got, &want) {
        (Some(g), Some(w)) => (0..3).all(|i| (g[i] - w[i]).abs() <= 1e-9),
        (None, None) => true,
        _ => false,
    };
    if ok {
        Ok(())
    } else {
        Err(format!("the limiting direction is {want:?}"))
    }
}

/// `Curve::jet` on a NURBS curve where the pin's derivatives carry rounding the curve does
/// not: the pin sums a point's derivatives about the coordinate origin, so each term is of the
/// points' distance from the origin over the knot gaps and their rounding stays in the sum;
/// scx sums them about a local control point (the basis derivatives sum to zero, so the value
/// is the same), and a coordinate the local points share comes out exactly zero. Truth: every
/// order within a few rounding units of the exact derivative.
/// `bug:rounding-of-spline-derivatives`.
pub fn curve_nurbs_jet() -> PinDefect<(NurbsAt, bool), Vec<[f64; 3]>> {
    PinDefect {
        reason: "the pin sums a point's derivatives about the origin, carrying its rounding",
        applies: Applies::Disagreeing,
        check: |(a, from_left), r| jet_answer(a, *from_left, r),
    }
}

fn jet_answer(a: &NurbsAt, from_left: bool, got: &[[f64; 3]]) -> Result<(), String> {
    let side = if from_left {
        tk::Side::Above
    } else {
        tk::Side::Below
    };
    let c = a.0.curve.exact().map_err(|e| format!("{e:?}"))?;
    let d = c
        .derivs(a.0.u, side, got.len().saturating_sub(1))
        .map_err(|e| format!("{e:?}"))?;
    if d.len() < got.len() {
        return Err(format!(
            "{} exact orders for {} answers",
            d.len(),
            got.len()
        ));
    }
    for (k, (g, e)) in got.iter().zip(&d).enumerate() {
        let w = e.rounded;
        let scale = w.iter().fold(1.0_f64, |m, x| m.max(x.abs()));
        if (0..3).any(|i| (g[i] - w[i]).abs() > 4.0 * f64::EPSILON * scale) {
            return Err(format!("order {k} is exactly {w:?}"));
        }
    }
    Ok(())
}

/// `Curve::tangent_dir` on a NURBS curve where the pin's `non_zero_tangents` pointed the wrong
/// way or nowhere: where the first derivative vanishes the pin takes the second, negated
/// past the middle of the domain whichever side is asked, so a cusp at a double knot inside
/// the domain's first half runs backwards from below and one past the middle backwards from
/// above; where the second vanishes too (a tripled control point) the pin keeps the zero
/// first derivative. scx reads the side and goes on to the first derivative that does not
/// vanish. Truth: [`tangent_answer`]. The pin's #33582 (pin 0711cd35e3) reads the side and the
/// later derivatives too, which leaves 4 of the 17 inputs differing.
/// `bug:spline-tangent-backwards-at-cusp`.
pub fn curve_nurbs_tangent() -> PinDefect<(NurbsAt, bool), Option<[f64; 3]>> {
    PinDefect {
        reason: "the pin's zero-tangent fallback",
        applies: Applies::Disagreeing,
        check: |(a, from_left), r| tangent_answer(a, *from_left, r),
    }
}

/// An ellipse's foot of a point on it where the pin's angle differs: the two angles name the
/// same point a turn apart at the seam, or differ by `atan2`'s rounding on a thin ellipse.
/// Truth: the point at scx's angle is the query, within 64 roundings of the ellipse's size.
/// `bug:ellipse-parameter-at-seam`.
pub fn curve_ellipse_invert_on() -> PinDefect<(GoodConic, OnConic), f64> {
    PinDefect {
        reason: "the seam's turn, and atan2's rounding",
        applies: Applies::Disagreeing,
        check: |(c, t), r| {
            let e = crate::t_curve_query::x::ellipse(c);
            let q = crate::t_curve_query::x::on_ellipse(c, t.0);
            let p = e.point(*r).to_array();
            let size = c.0.o.iter().fold(0.0_f64, |m, x| m.max(x.abs())) + c.0.a.max(c.0.b);
            let d = (0..3).map(|i| (p[i] - q[i]).abs()).fold(0.0, f64::max);
            if d <= 64.0 * U * size {
                Ok(())
            } else {
                Err(format!("the point at {r} is {d} from the query"))
            }
        },
    }
}

use crate::berns::BernR;

/// One call's roots: the places and whether every root was isolated.
pub(crate) type RootsOut = (Vec<f64>, bool);

/// `t_bern::bern_roots`'s four calls.
type FourRoots = (RootsOut, RootsOut, RootsOut, RootsOut);

/// Exact de Casteljau of `c` at the local parameter `t`.
fn casteljau_rat(c: &[Rat], t: &Rat) -> Rat {
    let s = &Rat::one() - t;
    let mut b = c.to_vec();
    while b.len() > 1 {
        b = b.windows(2).map(|w| &(&s * &w[0]) + &(t * &w[1])).collect();
    }
    b.first().cloned().unwrap_or_else(Rat::zero)
}

/// The local parameter of the global place `g` on `[lo, hi]`, exactly.
fn local_t(lo: &Rat, hi: &Rat, g: f64) -> Result<Rat, String> {
    (&rat(g)? - lo)
        .checked_div(&(hi - lo))
        .ok_or_else(|| "an empty interval".to_string())
}

/// The polynomial with Bernstein coefficients `c` on `[lo, hi]`, exactly, at `g`: its sign.
fn bern_sign(c: &[Rat], lo: &Rat, hi: &Rat, g: f64) -> Result<i32, String> {
    Ok(casteljau_rat(c, &local_t(lo, hi, g)?).signum())
}

/// Whether every place within `k` doubles of `g` lies inside the f64 evaluator's error band
/// around a root of `c` on `[lo, hi]`, where de Casteljau's computed sign cannot be trusted
/// and no double is more correct than another. `k` is `g`'s distance from an exact sign
/// change, so the root lies within `d`, the wider side of those `k` doubles.
///
/// The band is the a-priori bound of f64 de Casteljau (Mainar and Peña): degree `n` takes
/// `n` levels of two products and a sum, and `1 - t` rounds once more, so the computed value
/// is within `γ_{3n} Σ|b_i| B_i(t)` of the exact one, `γ_m = m u / (1 - m u)`, `u = 2^-53`.
/// Divided by the exact slope `|f'(t)|` it is a width in `t`. Mapped out by
/// `lo + (hi - lo) t` it widens by `|hi - lo|` and gains the map's own rounding,
/// `u (|g| + 2|g - lo|)`. A zero slope gives no band, and the place is then held to the
/// distance rule alone.
fn in_error_band(c: &[Rat], lo: f64, hi: f64, g: f64, k: i64) -> Result<bool, String> {
    let n = c.len().saturating_sub(1);
    if n == 0 {
        return Ok(false);
    }
    let (rl, rh) = (rat(lo)?, rat(hi)?);
    let t = local_t(&rl, &rh, g)?;
    let diffs: Vec<Rat> = c.windows(2).map(|w| &w[1] - &w[0]).collect();
    let degree = Rat::from(i64::try_from(n).map_err(|e| e.to_string())?);
    let slope = (&casteljau_rat(&diffs, &t) * &degree).abs();
    if slope.is_zero() {
        return Ok(false);
    }
    let abs: Vec<Rat> = c.iter().map(Rat::abs).collect();
    let u = rat(f64::EPSILON / 2.0)?;
    let mu = &u * &Rat::from(i64::try_from(3 * n).map_err(|e| e.to_string())?);
    let gamma = mu.checked_div(&(&Rat::one() - &mu)).ok_or("no γ")?;
    let width_t = (&gamma * &casteljau_rat(&abs, &t))
        .checked_div(&slope)
        .ok_or("no slope")?;
    let rg = rat(g)?;
    let map = &u * &(&rg.abs() + &(&rg - &rl).abs().scale(1));
    let band = &(&width_t * &(&rh - &rl).abs()) + &map;
    let d = [ulps_from(g, -k), ulps_from(g, k)]
        .into_iter()
        .filter(|x| x.is_finite())
        .map(|x| rat(x).map(|r| (&r - &rg).abs()))
        .collect::<Result<Vec<_>, _>>()?
        .into_iter()
        .fold(
            Rat::zero(),
            |a, b| if (&b - &a).signum() > 0 { b } else { a },
        );
    Ok((&band - &d).signum() >= 0)
}

/// `g` moved `k` doubles up (`k` negative: down), by the order of the doubles.
fn ulps_from(g: f64, k: i64) -> f64 {
    let key = |x: f64| {
        let b = x.to_bits() as i64;
        if b < 0 { i64::MIN - b } else { b }
    };
    let b = key(g).saturating_add(k);
    f64::from_bits((if b < 0 { i64::MIN - b } else { b }) as u64)
}

/// The fewest doubles `k` from `g` within which the exact polynomial changes sign (0 where
/// `g` is an exact zero), searched in `[lo, hi]` up to `2^40`; `None` past that.
pub(crate) fn ulps_to_root(c: &[Rat], lo: f64, hi: f64, g: f64) -> Result<Option<i64>, String> {
    let (rl, rh) = (rat(lo)?, rat(hi)?);
    let s0 = bern_sign(c, &rl, &rh, g)?;
    if s0 == 0 {
        return Ok(Some(0));
    }
    let changes = |k: i64| -> Result<bool, String> {
        for x in [ulps_from(g, -k), ulps_from(g, k)] {
            if x.is_finite()
                && x >= lo.min(hi)
                && x <= lo.max(hi)
                && bern_sign(c, &rl, &rh, x)? != s0
            {
                return Ok(true);
            }
        }
        Ok(false)
    };
    let mut k = 1_i64;
    while !changes(k)? {
        k *= 2;
        if k > 1 << 40 {
            return Ok(None);
        }
    }
    let (mut a, mut b) = (k / 2, k);
    while b - a > 1 {
        let m = a + (b - a) / 2;
        if changes(m)? { b = m } else { a = m }
    }
    Ok(Some(b))
}

/// The pin's roots with each place once, in increasing order. The pin reports a root that
/// lies on a split point once for each halving level that ends there, and ahead of the roots
/// of the piece it ends (a piece reports its zero ends, so the halves of a piece report the
/// split point again); the places it reports for a piece it leaves undecided are the piece's
/// ends, shared with the next. A root is one place: a place repeated is dropped, where the
/// polynomial is exactly zero there (the root reported again), where the interval is a single point, or where it is an end of a
/// piece left undecided (`isolated` false, the end shared by two pieces).
fn once_each(c: &[f64], lo: f64, hi: f64, p: &RootsOut) -> Result<RootsOut, String> {
    let mut places = p.0.clone();
    places.sort_by(f64::total_cmp);
    if lo > hi {
        places.reverse();
    }
    let mut out: Vec<f64> = Vec::with_capacity(places.len());
    for g in places {
        if !g.is_nan() && out.last().map(|l| l.to_bits()) == Some(g.to_bits()) {
            let a_root = || -> Result<bool, String> {
                let exact: Vec<Rat> = c.iter().map(|&v| rat(v)).collect::<Result<_, _>>()?;
                Ok(bern_sign(&exact, &rat(lo)?, &rat(hi)?, g)? == 0)
            };
            if !p.1 || lo == hi || a_root()? {
                continue;
            }
        }
        out.push(g);
    }
    Ok((out, p.1))
}

/// scx's roots of `c` on `[lo, hi]` against the pin's: the same number of places, the same
/// `isolated`, and every place that differs either at least as near an exact sign change of
/// the polynomial (in doubles) as the pin's, or inside the f64 evaluator's error band around
/// that root ([`in_error_band`]): there the computed sign is noise, so both answers are
/// equally correct.
pub(crate) fn roots_no_worse(
    c: &[f64],
    lo: f64,
    hi: f64,
    x: &RootsOut,
    p: &RootsOut,
) -> Result<(), String> {
    // the truth: each root once, in increasing order (NaN places have no order)
    if !(hi - lo).is_finite() || lo.abs().max(hi.abs()) > f64::MAX / 4.0 {
        // no span the halvings and the map keep finite, no roots to compare: each place is NaN, infinite or inside the interval
        let inside = |g: f64| !g.is_finite() || (lo.min(hi)..=lo.max(hi)).contains(&g);
        return if x.1 == p.1 && x.0.iter().copied().all(inside) {
            Ok(())
        } else {
            Err(format!(
                "a non-finite span gives places inside it; scx has {x:?}"
            ))
        };
    }
    let forward = |a: f64, b: f64| if lo <= hi { a < b } else { a > b };
    if x.0.iter().all(|g| !g.is_nan()) && x.0.windows(2).any(|w| !forward(w[0], w[1])) {
        return Err(format!("scx's places are not strictly increasing: {x:?}"));
    }
    let once = once_each(c, lo, hi, p)?;
    let p = &once;
    if x.0.len() != p.0.len() || x.1 != p.1 {
        return Err(format!("the shape moved: the pin has {p:?}"));
    }
    let mut exact: Vec<Rat> = Vec::new();
    for (&g, &w) in x.0.iter().zip(&p.0) {
        if g.to_bits() == w.to_bits() {
            continue;
        }
        if exact.is_empty() {
            exact = c.iter().map(|&v| rat(v)).collect::<Result<_, _>>()?;
        }
        let far = |k: Option<i64>| k.unwrap_or(i64::MAX);
        let (kx, kp) = (
            ulps_to_root(&exact, lo, hi, g)?,
            ulps_to_root(&exact, lo, hi, w)?,
        );
        if kx.is_none() && kp.is_none() {
            return Err(format!("neither {g} nor the pin's {w} is near a root"));
        }
        let banded = match kx {
            Some(k) => in_error_band(&exact, lo, hi, g, k)?,
            None => false,
        };
        if far(kx) > far(kp) && !banded {
            return Err(format!(
                "{g} is {kx:?} doubles from a root, the pin's {w} {kp:?}"
            ));
        }
    }
    Ok(())
}

/// `bernstein_roots` where a simple root is refined (`t_bern::bern_roots`): the pin bisects
/// an isolated root from the whole piece for at most 64 halvings, which stop short of
/// rounding for a root within about `5e-4` of the piece's start (the bracket is then still
/// `2^-64` of the piece wide). scx refines it by Newton's method, certifies the sign change
/// four doubles either side and bisects that to rounding. Where Newton's method gives up it
/// bisects the whole piece, and goes on past the pin's 64 halvings until two neighbouring doubles
/// are left (64 again for coefficients that are not finite, which have no root to come nearer to).
/// The check: the same places but for those, the same `isolated`, and every place that moved
/// at least as near (in doubles) an exact sign change of the input polynomial as the pin's,
/// or inside the f64 evaluator's error band around it ([`roots_no_worse`]).
/// `bug:bernstein-roots-inexact-and-repeated`.
pub fn bern_roots() -> PinDefect<(List<f64>, f64, f64), FourRoots> {
    PinDefect {
        reason: "the pin's 64 halvings stop short of rounding near a piece's start",
        applies: Applies::Disagreeing,
        check: |(c, lo, hi), r| {
            let limits = [(48, 4096), (3, 2), (0, 4096), (48, 0)];
            for (x, (depth, work)) in [&r.0, &r.1, &r.2, &r.3].into_iter().zip(limits) {
                let p = crate::berns::s::roots(&c.0, *lo, *hi, depth, work);
                roots_no_worse(&c.0, *lo, *hi, x, &p)?;
            }
            Ok(())
        },
    }
}

/// `bernstein_roots` over the known products of `(s - r)` (`t_bern::bern_roots_known`): a
/// root that lies on a split point, which the pin reports once for each halving level that
/// ends there and ahead of the roots of the piece it ends. scx
/// reports a split point once,
/// between its halves' places, and the ends of the whole interval once. The check: scx's
/// places are strictly increasing, and equal the pin's once each ([`once_each`]) but for places
/// no further from an exact sign change than the pin's ([`roots_no_worse`]).
/// `bug:bernstein-roots-inexact-and-repeated`.
pub fn bern_roots_known() -> PinDefect<(usize,), (RootsOut, RootsOut, RootsOut)> {
    PinDefect {
        reason: "the pin reports a root on a split point once per halving level, out of order",
        applies: Applies::Disagreeing,
        check: |(k,), r| {
            let cs = crate::t_bern::truth::known_cases();
            let (c, _) = &cs[k % cs.len()];
            let calls = [
                (0.0, 1.0, 48, 4096),
                (0.0, 1.0, 12, 64),
                (1.0, 3.0, 48, 4096),
            ];
            for (x, (lo, hi, depth, work)) in [&r.0, &r.1, &r.2].into_iter().zip(calls) {
                let w = crate::berns::s::roots(c, lo, hi, depth, work);
                roots_no_worse(c, lo, hi, x, &w)?;
            }
            Ok(())
        },
    }
}

/// `bernstein_roots` over the recipes' coefficients (`t_bern::bern_roots_shapes`): the same
/// defect as [`bern_roots`], and the same check.
/// `bug:bernstein-roots-inexact-and-repeated`.
pub fn bern_roots_shapes() -> PinDefect<(BernR, usize), (RootsOut, RootsOut, RootsOut)> {
    PinDefect {
        reason: "the pin's 64 halvings stop short of rounding near a piece's start",
        applies: Applies::Disagreeing,
        check: |(p, d), r| {
            let c = &p.0.2;
            let deep = u32::try_from(*d).unwrap_or(u32::MAX);
            let calls = [
                (0.0, 1.0, 48, 4096),
                (-2.0, 0.5, 48, 4096),
                (0.0, 1.0, deep, *d),
            ];
            for (x, (lo, hi, depth, work)) in [&r.0, &r.1, &r.2].into_iter().zip(calls) {
                let w = crate::berns::s::roots(c, lo, hi, depth, work);
                roots_no_worse(c, lo, hi, x, &w)?;
            }
            Ok(())
        },
    }
}

// ---- scx-nurbs-surface evaluation ----

use crate::t_nurbs_surface_eval::{At as SurfaceAt, JetAt, Sides, Tri, batch, grid_points};

/// The largest coordinate of the control points, at least 1.
fn net_scale(r: &Raw) -> f64 {
    r.points
        .iter()
        .flatten()
        .fold(1.0_f64, |m, x| m.max(x.abs()))
}

fn tk_sides(s: Sides) -> (tk::Side, tk::Side) {
    (tk_side(s.0[0]), tk_side(s.0[1]))
}

/// Where `a`'s data is not a surface or its parameter is not finite: `Some` of whether scx's
/// answer is right (it must refuse); `None` where scx must answer.
fn eval_refused(a: &SurfaceAt, scx_answered: bool) -> Option<Result<(), String>> {
    let why = not_a_surface(&a.raw)
        .or_else(|| (!a.uv.iter().all(|t| t.is_finite())).then(|| "a parameter".to_owned()));
    match (why, scx_answered) {
        (Some(why), true) => Some(Err(format!("scx evaluated what is not one: {why}"))),
        (Some(_), false) => Some(Ok(())),
        (None, false) => Some(Err(format!("scx refused {} at {:?}", a.raw.edit, a.uv))),
        (None, true) => None,
    }
}

/// The exact partials `S^(k,l)`, `k + l < order + 1`, row by row (`k` outer).
fn exact_tri(a: &SurfaceAt, order: usize) -> Result<Tri, String> {
    let t = a.raw.data().exact().map_err(|e| format!("{e:?}"))?;
    let d = t
        .derivs((a.uv[0], a.uv[1]), tk_sides(a.sides), order)
        .map_err(|e| format!("{e:?}"))?;
    (0..=order)
        .flat_map(|k| (0..=order - k).map(move |l| (k, l)))
        .map(|(k, l)| {
            d.get(k, l)
                .map(|e| e.rounded)
                .ok_or_else(|| format!("no exact ({k},{l})"))
        })
        .collect()
}

/// `Σ |N_i(u) N_j(v)| w_ij |P_ij| / |w(u, v)|` (`w = 1` for a polynomial surface): the scale
/// of what the point's sums cancel, from scx's own basis (only a tolerance depends on it). Inside
/// the domain, where every `N` is non-negative, it is at most the net's scale; outside, the
/// end pieces' bases alternate in sign and it grows. The net's scale where a basis fails.
fn abs_scale(a: &SurfaceAt) -> f64 {
    use scx_nurbs::{Approach, KnotVector};
    let r = &a.raw;
    let side = |above: bool| {
        if above {
            Approach::Above
        } else {
            Approach::Below
        }
    };
    let basis = |p: usize, k: &[f64], t: f64, above: bool| {
        let b = KnotVector::new(p, k.to_vec())
            .ok()?
            .basis(t, side(above))
            .ok()?;
        Some((b.first(), b.values().to_vec()))
    };
    let scale = || {
        let (fu, nu) = basis(r.degrees.0, &r.knots_u, a.uv[0], a.sides.0[0])?;
        let (fv, nv) = basis(r.degrees.1, &r.knots_v, a.uv[1], a.sides.0[1])?;
        let (mut num, mut den) = (0.0_f64, 0.0_f64);
        for (i, bu) in nu.iter().enumerate() {
            for (j, bv) in nv.iter().enumerate() {
                let at = (fu + i) * r.cols + fv + j;
                let w = r
                    .weights
                    .as_ref()
                    .map_or(Some(1.0), |w| w.get(at).copied())?;
                let p = r
                    .points
                    .get(at)?
                    .iter()
                    .fold(0.0_f64, |m, x| m.max(x.abs()));
                num += (bu * bv).abs() * w.abs() * p;
                den += bu * bv * w;
            }
        }
        Some(num / den.abs()).filter(|x| x.is_finite())
    };
    scale().unwrap_or_else(|| net_scale(r))
}

/// Whether `a`'s parameter is outside the surface's domain in either direction.
fn outside(a: &SurfaceAt) -> bool {
    let r = &a.raw;
    let out = |k: &[f64], p: usize, t: f64| {
        let n = k.len().saturating_sub(p + 1);
        matches!((k.get(p), k.get(n)), (Some(&lo), Some(&hi)) if t < lo || t > hi)
    };
    out(&r.knots_u, r.degrees.0, a.uv[0]) || out(&r.knots_v, r.degrees.1, a.uv[1])
}

/// The rounding a tensor-product point may carry, of the largest of the net's scale, the
/// exact point's and [`abs_scale`]: `4 eps` per basis function summed in either direction
/// (`m = p + q + 2` of them), and `m² eps` outside the domain, where each of the `p` levels of
/// the basis recursion multiplies by ratios above one and the rounding of every level grows.
fn point_tol(a: &SurfaceAt, exact: &[[f64; 3]]) -> f64 {
    let (p, q) = a.raw.degrees;
    let m = (p + q + 2) as f64;
    let terms = if outside(a) { m.max(4.0) * m } else { 4.0 * m };
    let scale = exact
        .iter()
        .flatten()
        .fold(net_scale(&a.raw).max(abs_scale(a)), |m, x| m.max(x.abs()));
    terms * f64::EPSILON * scale
}

/// The point check: within [`point_tol`] of the exact point, and no further than the pin's.
fn surface_point_check(
    a: &SurfaceAt,
    got: Option<[f64; 3]>,
    pin: Option<[f64; 3]>,
) -> Result<(), String> {
    if let Some(refused) = eval_refused(a, got.is_some()) {
        return refused;
    }
    let want = exact_tri(a, 0)?;
    let got = got.ok_or("scx refused")?;
    let tol = point_tol(a, &want);
    closest(
        "point",
        &[got],
        pin.as_ref().map(std::slice::from_ref),
        &want,
        tol,
    )
}

/// `NurbsSurface::point` where scx and the pin disagree: surfaces the pin does not build
/// (degrees 18 to 31, the testkit's near-zero weights outside `[1e-3, 100]`; see
/// [`nurbs_surface_new`]), and the corners of the domain, which the pin's `basis_eval`
/// refuses from the side past the end. The check: refused exactly when the data is not a
/// surface or a parameter is not finite, else within [`point_tol`] of the exact point and no
/// further than the pin's.
/// `bug:spline-limits-narrower`.
pub fn nurbs_surface_point() -> PinDefect<(SurfaceAt,), Option<[f64; 3]>> {
    PinDefect {
        reason: "the pin refuses high-degree and wide-weight surfaces and the domain's ends",
        applies: Applies::Disagreeing,
        check: |(a,), r| surface_point_check(a, *r, None),
    }
}

/// The exact partials `w^(i,j)` of the weight function, `i + j <= order`, row by row; all
/// but `w^(0,0) = 1` zero for a polynomial surface.
fn exact_weight_tri(a: &SurfaceAt, order: usize) -> Result<Vec<f64>, String> {
    let pairs = (0..=order).flat_map(|k| (0..=order - k).map(move |l| (k, l)));
    let Some(w) = &a.raw.weights else {
        return Ok(pairs.map(|ij| f64::from(u8::from(ij == (0, 0)))).collect());
    };
    let r = &a.raw;
    let data = scx_testkit::data::SurfaceData::<1> {
        degrees: r.degrees,
        knots_u: r.knots_u.clone(),
        knots_v: r.knots_v.clone(),
        points: w.iter().map(|&w| [w]).collect(),
        weights: None,
    };
    let t = data.exact().map_err(|e| format!("{e:?}"))?;
    let d = t
        .derivs((a.uv[0], a.uv[1]), tk_sides(a.sides), order)
        .map_err(|e| format!("{e:?}"))?;
    pairs
        .map(|(k, l)| {
            d.get(k, l)
                .map(|e| e.rounded[0])
                .ok_or_else(|| format!("no exact w ({k},{l})"))
        })
        .collect()
}

/// The binomial `C(n, k)`, `k <= n`.
fn choose(n: usize, k: usize) -> f64 {
    (0..k).fold(1.0, |c, i| c * (n - i) as f64 / (i + 1) as f64)
}

/// The jet check for the triangle `k + l <= N`: each partial of scx's within `E(k,l)` of the
/// exact one, and each total order no further than the pin's.
///
/// `E` is the first-order error the quotient rule (A4.4) carries. With `n = k + l`,
/// `t_n = 1e-12 10^n` (the polynomial surfaces' allowance: the homogeneous sums of order `n`
/// round by about that much of their scale) and `c(i,j) = C(k,i) C(l,j) |w^(i,j)| / |w|`
/// from the exact weight jet:
///
/// `E(k,l) = t_n (s_n + Σ_{(i,j) ≠ 0} c(i,j) |S^(k-i,l-j)|) + Σ_{(i,j) ≠ 0} c(i,j) E(k-i,l-j)`,
///
/// where `s_n` is the largest of the net's scale and the order's exact coordinates: the
/// rounding of `A^(k,l)` and of the terms the rule subtracts, then every lower partial's error
/// as the rule passes it on. A polynomial surface has `c = 0`, so `E = t_n s_n`; a surface
/// with weights near zero (`c` large where `w` is small) is ill conditioned, and `E` grows
/// with it as the arithmetic must.
fn surface_jet_check<const N: usize>(a: &SurfaceAt, got: &Option<Tri>) -> Result<(), String> {
    if let Some(refused) = eval_refused(a, got.is_some()) {
        return refused;
    }
    let want = exact_tri(a, N)?;
    let wt = exact_weight_tri(a, N)?;
    let got = got.as_ref().ok_or("scx refused")?;
    let pin: Option<Tri> = None; // the live pin's jet, gone with it (80 QK12b)
    let pairs: Vec<(usize, usize)> = (0..=N)
        .flat_map(|k| (0..=N - k).map(move |l| (k, l)))
        .collect();
    let index = |i: usize, j: usize| pairs.iter().position(|&ij| ij == (i, j));
    let mag = |v: &[f64; 3]| v.iter().fold(0.0_f64, |m, x| m.max(x.abs()));
    let order_scale: Vec<f64> = (0..=N)
        .map(|n| {
            pairs
                .iter()
                .zip(&want)
                .filter(|((k, l), _)| k + l == n)
                .fold(net_scale(&a.raw), |m, (_, v)| m.max(mag(v)))
        })
        .collect();
    let w00 = wt[0].abs();
    let mut err = vec![0.0_f64; pairs.len()];
    for (at, &(k, l)) in pairs.iter().enumerate() {
        let n = k + l;
        let t = 1e-12 * [1.0, 1e1, 1e2, 1e3, 1e4, 1e5][n];
        let (mut terms, mut passed) = (order_scale[n], 0.0);
        for i in 0..=k {
            for j in 0..=l {
                if (i, j) == (0, 0) {
                    continue;
                }
                let (Some(wi), Some(si)) = (index(i, j), index(k - i, l - j)) else {
                    continue;
                };
                let c = choose(k, i) * choose(l, j) * wt[wi].abs() / w00;
                terms += c * mag(&want[si]);
                passed += c * err[si];
            }
        }
        err[at] = t * terms + passed;
    }
    for n in 0..=N {
        let idx: Vec<usize> = (0..pairs.len())
            .filter(|&i| pairs[i].0 + pairs[i].1 == n)
            .collect();
        for &i in &idx {
            let e = max_diff(&got[i..=i], &want[i..=i]);
            // a NaN distance fails
            if !matches!(
                e.partial_cmp(&err[i]),
                Some(std::cmp::Ordering::Less | std::cmp::Ordering::Equal)
            ) {
                let (k, l) = pairs[i];
                return Err(format!(
                    "({k},{l}): {e:e} from the truth (tolerance {:e})",
                    err[i]
                ));
            }
        }
        let pick = |v: &[[f64; 3]]| idx.iter().map(|&i| v[i]).collect::<Vec<_>>();
        let tol = idx.iter().fold(0.0_f64, |m, &i| m.max(err[i]));
        let p = pin.as_ref().map(|p| pick(p));
        closest(
            &format!("order {n}"),
            &pick(got),
            p.as_deref(),
            &pick(&want),
            tol,
        )?;
    }
    Ok(())
}

/// `NurbsSurface::jet::<2>` where scx and the pin disagree: the pin's refusals as
/// [`nurbs_surface_point`], and rational surfaces, where scx takes the quotient rule once over
/// the homogeneous partials (A4.4) and the pin per control point through rational basis
/// derivatives: the two round a cancelling partial differently. The check: each partial
/// within the quotient rule's error bound of the exact one (`surface_jet_check`), and each
/// order no further than the pin's.
/// `bug:spline-limits-narrower`.
pub fn nurbs_surface_jet() -> PinDefect<(JetAt<7>,), Option<Tri>> {
    PinDefect {
        reason: "the pin's refusals as nurbs_surface_point; rational partials rounded differently",
        applies: Applies::Disagreeing,
        check: |(a,), r| surface_jet_check::<2>(&a.0, r),
    }
}

/// [`nurbs_surface_jet`] for `jet::<4>`.
/// `bug:spline-limits-narrower`.
pub fn nurbs_surface_jet4() -> PinDefect<(JetAt<4>,), Option<Tri>> {
    PinDefect {
        reason: "as nurbs_surface_jet",
        applies: Applies::Disagreeing,
        check: |(a,), r| surface_jet_check::<4>(&a.0, r),
    }
}

/// `NurbsSurface::eval_many` where scx and the pin disagree, for the pin's refusals as
/// [`nurbs_surface_point`]. The check: scx's batch is its `point` at each parameter bit for
/// bit, so refused whole when one of them is refused, and not answered where the data is not
/// a surface or a parameter is not finite. The points themselves are judged against the truth by
/// [`nurbs_surface_point`] (the batch's first is the pool's parameter); judging every one again
/// here would triple the test's time.
/// `bug:spline-limits-narrower`.
pub fn nurbs_surface_eval_many() -> PinDefect<(SurfaceAt,), Option<Vec<[f64; 3]>>> {
    PinDefect {
        reason: "as nurbs_surface_point",
        applies: Applies::Disagreeing,
        check: |(a,), r| batch_is_point_each(a, &batch(a), r),
    }
}

/// `NurbsSurface::eval_grid` where scx and the pin disagree, checked as
/// [`nurbs_surface_eval_many`] over the grid's points row by row.
/// `bug:spline-limits-narrower`.
pub fn nurbs_surface_eval_grid() -> PinDefect<(SurfaceAt,), Option<Vec<[f64; 3]>>> {
    PinDefect {
        reason: "as nurbs_surface_point",
        applies: Applies::Disagreeing,
        check: |(a,), r| batch_is_point_each(a, &grid_points(a), r),
    }
}

/// The check of [`nurbs_surface_eval_many`]: `r` is scx's `point` at each of `uvs`.
fn batch_is_point_each(
    a: &SurfaceAt,
    uvs: &[[f64; 2]],
    r: &Option<Vec<[f64; 3]>>,
) -> Result<(), String> {
    let each: Option<Vec<[f64; 3]>> = uvs
        .iter()
        .copied()
        .map(|uv| {
            let at = SurfaceAt {
                raw: a.raw.clone(),
                uv,
                sides: a.sides,
            };
            crate::t_nurbs_surface_eval::x::point(&at)
        })
        .collect();
    let bits = |v: &Option<Vec<[f64; 3]>>| {
        v.as_ref()
            .map(|v| v.iter().flatten().map(|x| x.to_bits()).collect::<Vec<_>>())
    };
    if bits(r) != bits(&each) {
        return Err(format!("the batch {r:?} is not point at each, {each:?}"));
    }
    // a refused batch is right when a point of it is (the point test judges that);
    // an answered one must have no point that is not one
    let wrong = uvs.iter().copied().find_map(|uv| {
        let at = SurfaceAt {
            raw: a.raw.clone(),
            uv,
            sides: a.sides,
        };
        eval_refused(&at, true).filter(|_| r.is_some())
    });
    wrong.unwrap_or(Ok(()))
}

/// `NurbsSurface::partials_over` and `partials_over_piece` against the truth and the pin
/// (research 73 §30, SM12b). scx sums the homogeneous partials and the Taylor form one
/// direction at a time (the pin multiplies out every product of the two directions'
/// factors) and drops the exactly zero Taylor terms of a point-wide direction; a polynomial
/// surface also skips the weight function and the quotient (NS4). So the bits are not the
/// pin's on any surface, rational or polynomial; the comparison is loosened on purpose from
/// equality to:
///
/// - **the truth held**: every scx interval holds the exact partial (`scx-testkit`,
///   rationals) at the box's lower corner, its upper corner (both on the box's own side) and
///   its middle (`partials_over`), or at the lower corner (`partials_over_piece`, whose piece
///   is the surface only on its own span); `About::Point` moves the order-0 entry;
/// - **inside the pin's up to rounding**: in exact interval arithmetic the factored sums lie
///   inside the expanded ones (multiplication is associative and subdistributive), so each
///   scx interval lies inside the pin's but for its own outward rounding, which is about
///   the pin's: at most half the pin interval's width (all of which is rounding where a sum
///   cancels) plus `2^-40` of its magnitude, never further out.
///
/// Where the pin refuses (its weight function not proved positive) any answer that holds
/// the truth passes; scx refusing a box the pin encloses fails.
fn enclose_inside(
    b: &crate::t_nurbs_surface_enclose::BoxAt,
    got: &Option<crate::t_nurbs_surface_enclose::Enc>,
    pin: Option<crate::t_nurbs_surface_enclose::Enc>,
    n: usize,
    piece: bool,
) -> Result<(), String> {
    // the pin's enclosure is no longer called live (80 QK12b): a disagreeing refusal is scx's
    // refusal of a box the pin enclosed, and the "inside the pin's" clause is skipped
    let Some(got) = got else {
        return Err("scx refused a box the pin encloses".into());
    };
    enclose_holds_truth(b, got, n, piece)?;
    let Some(pin) = pin else {
        return Ok(());
    };
    if got.len() != pin.len() {
        return Err(format!("{} partials, the pin's {}", got.len(), pin.len()));
    }
    for (k, (g, s)) in got.iter().zip(&pin).enumerate() {
        for e in 0..3 {
            let (gl, gh, sl, sh) = (g[2 * e], g[2 * e + 1], s[2 * e], s[2 * e + 1]);
            let slack = (sh - sl) / 2.0 + sl.abs().max(sh.abs()) * (f64::EPSILON * 4096.0) + 1e-290;
            if !(sl - slack <= gl && gh <= sh + slack) {
                return Err(format!(
                    "partial {k} [{e}]: [{gl}, {gh}] not inside the pin's [{sl}, {sh}] up to rounding"
                ));
            }
        }
    }
    Ok(())
}

/// The exact partials at the box's corners and middle (the lower corner only for a piece)
/// lie in scx's intervals.
fn enclose_holds_truth(
    b: &crate::t_nurbs_surface_enclose::BoxAt,
    got: &crate::t_nurbs_surface_enclose::Enc,
    n: usize,
    piece: bool,
) -> Result<(), String> {
    let r = &b.raw;
    let data = scx_testkit::data::SurfaceData {
        degrees: r.degrees,
        knots_u: r.knots_u.clone(),
        knots_v: r.knots_v.clone(),
        points: r.points.clone(),
        weights: r.weights.clone(),
    };
    let t = data
        .exact()
        .map_err(|e| format!("the exact surface: {e:?}"))?;
    let [[ul, uh], [vl, vh]] = b.uv;
    let (umax, vmax) = (
        r.knots_u[r.knots_u.len() - r.degrees.0 - 1],
        r.knots_v[r.knots_v.len() - r.degrees.1 - 1],
    );
    // The box's own side: below at its upper end (or the domain's), above elsewhere.
    let side = |x: f64, lo: f64, hi: f64, max: f64| {
        if (x == hi && lo < hi) || x == max {
            tk::Side::Below
        } else {
            tk::Side::Above
        }
    };
    let mut at = vec![(ul, vl)];
    if !piece {
        at.extend([(uh, vh), (0.5 * (ul + uh), 0.5 * (vl + vh))]);
    }
    let off = b.about.unwrap_or([0.0; 3]);
    for (x, y) in at {
        let want = t
            .derivs((x, y), (side(x, ul, uh, umax), side(y, vl, vh, vmax)), n)
            .map_err(|e| format!("the exact partials at ({x}, {y}): {e:?}"))?;
        let mut k = 0;
        for a in 0..=n {
            for bb in 0..=n - a {
                let w = &want
                    .get(a, bb)
                    .ok_or("the exact partials: a missing order")?
                    .exact;
                let g = got.get(k).ok_or("too few partials")?;
                k += 1;
                for e in 0..3 {
                    let we = if (a, bb) == (0, 0) {
                        &w[e] - &Rat::from_f64(off[e]).ok_or("the about point")?
                    } else {
                        w[e].clone()
                    };
                    let (lo, hi) = (g[2 * e], g[2 * e + 1]);
                    let held = Rat::from_f64(lo).is_none_or(|lo| lo <= we)
                        && Rat::from_f64(hi).is_none_or(|hi| we <= hi)
                        && !(lo.is_nan() || hi.is_nan());
                    if !held {
                        return Err(format!(
                            "({x}, {y}) partial ({a},{bb})[{e}]: [{lo}, {hi}] misses the exact {}",
                            we.to_f64()
                        ));
                    }
                }
            }
        }
    }
    Ok(())
}

type EncDefect = PinDefect<
    (crate::t_nurbs_surface_enclose::BoxAt,),
    Option<crate::t_nurbs_surface_enclose::Enc>,
>;

/// [`enclose_inside`] for `partials_over::<2>`.
/// `bug:rounding-of-spline-derivatives`.
pub fn nurbs_surface_enclose_over() -> EncDefect {
    PinDefect {
        reason: "separable sums (and no quotient on a polynomial surface): the truth held, inside the pin's up to rounding",
        applies: Applies::Disagreeing,
        check: |(b,), r| enclose_inside(b, r, None, 2, false),
    }
}

/// [`enclose_inside`] for `partials_over::<4>`.
/// `bug:rounding-of-spline-derivatives`.
pub fn nurbs_surface_enclose_over4() -> EncDefect {
    PinDefect {
        reason: "as nurbs_surface_enclose_over",
        applies: Applies::Disagreeing,
        check: |(b,), r| enclose_inside(b, r, None, 4, false),
    }
}

/// [`enclose_inside`] for `partials_over::<0>`.
/// `bug:rounding-of-spline-derivatives`.
pub fn nurbs_surface_enclose_point() -> EncDefect {
    PinDefect {
        reason: "as nurbs_surface_enclose_over",
        applies: Applies::Disagreeing,
        check: |(b,), r| enclose_inside(b, r, None, 0, false),
    }
}

/// [`enclose_inside`] for `partials_over_piece::<1>`.
/// `bug:rounding-of-spline-derivatives`.
pub fn nurbs_surface_enclose_piece() -> EncDefect {
    PinDefect {
        reason: "as nurbs_surface_enclose_over",
        applies: Applies::Disagreeing,
        check: |(b,), r| enclose_inside(b, r, None, 1, true),
    }
}

// ---- scx-ssi --------------------------------------------------------------------------------

/// `section_by_plane` against `Surface::intersect_with_plane` (`t_ssi`): the inputs where
/// the two answers differ past the tolerance, each judged against the exact section (testkit
/// T5) by `t_ssi::truth::check`. They fall in these classes:
///
/// - Two planes over the same place: the pin answers general; scx answers coincident,
///   with every corner of each square within the snap of the other plane.
/// - Plane and cone through the apex, steeper than the generators: the pin answers
///   general; scx answers the two generator lines, which lie on both surfaces.
/// - Plane and cone touching only at an apex outside the extent: the pin answers a
///   tangent point that is off the cone's extent; scx answers empty.
/// - Plane and cylinder or cone cutting an arc that crosses the turn's start:
///   the pin cuts the arc in two at the seam; scx answers it as one piece. The truth sees
///   one connected curve, and the pieces may not meet end to end.
/// - Plane missing a bounded cylinder or cone or a torus: the pin answers general;
///   scx answers empty from the rims' hull or the torus's support, and every point of the
///   surface's grid is off the plane by more than the snap.
/// - Plane and cone cutting a hyperbola whose branch on the nappe misses the extent:
///   the pin answers general; scx clips the branch to nothing and answers empty.
/// - Plane and cone cutting a hyperbola: the pin answers
///   general; scx answers the branch on the nappe, clipped to the extent.
/// - Plane and cone parallel to a generator, a parabola: the
///   pin answers general; scx answers the parabola, clipped.
/// - Plane aimed along a generator but off the apex: the pin answers general; scx
///   answers empty, the parabola on the other nappe or outside the extent.
///
/// `bug:plane-cone-touch-off-the-cone`, `bug:section-answered-in-another-form`.
pub fn ssi_section_by_plane() -> PinDefect<(crate::t_ssi::Case,), crate::t_ssi::Print> {
    PinDefect {
        reason: "the pin leaves closed forms (parabolas and hyperbolas among them) to the general intersector, splits pieces at a seam, or answers outside the extent",
        applies: Applies::Disagreeing,
        check: |(c,), _| crate::t_ssi::truth::check(c),
    }
}

/// The sphere and coaxial pairs of `analytic::intersect` against the pin's
/// `intersect_with_sphere` and `intersect_with_cone` (`t_ssi_coaxial`): the inputs where the
/// two answers differ past the tolerance, each judged against the exact section (testkit
/// T5) by `t_ssi_coaxial::truth::check`. They fall in these classes:
///
/// - Two cones on one axis, or a cylinder and a cone: the pin answers general; scx answers
///   the circle where the meridians cross, empty where they do not meet within
///   both heights, or coincident (two cones of one apex and angle).
/// - Two cylinders of one radius over shared heights: the pin answers coincident or
///   tangent arcs and lines along the overlap; scx answers coincident.
/// - A sphere and a cylinder of its radius: the pin answers the equator as a crossing
///   circle; scx answers it tangent, as the truth does (the surfaces share their normal
///   there).
///
/// `bug:coaxial-surfaces-misclassified`, `bug:section-answered-in-another-form`.
pub fn ssi_coaxial() -> PinDefect<(crate::t_ssi_coaxial::Case,), crate::t_ssi::Print> {
    PinDefect {
        reason: "the pin leaves coaxial and coincident pairs to the general intersector",
        applies: Applies::Disagreeing,
        check: |(c,), _| crate::t_ssi_coaxial::truth::check(c),
    }
}

// ---- the step-4 recipes (t_slice) --------------------------------------------------------

/// The pin's contradictions of truth on the T12 recipes (`t_slice`). Each selects recipes by
/// their inputs and checks on the pin's first run that the recorded contradiction is still
/// the one it shows:
///
/// - Outcome: a block with an extent in `(0, c]` is refused by truth (72 §6.1: an edge no
///   longer than the resolution merges its ends); the pin builds one, its floor being
///   `SM_EFF_ZERO`, not the resolution.
/// - Manifold: a part less itself is the empty body; the pin builds it (no faces, edges or
///   vertices) but its own `is_manifold_solid` says no.
/// - Topology: two operands with parallel planes `(0, c]` apart; the merged points rule
///   makes one patch of them and the pin keeps them apart (more patches than truth).
/// - Classification: the pin puts some of T10's certain points on the wrong side, every one
///   of them within `1.5 sqrt(3) c` of the boundary (in T10's band at 1.5 times the
///   width): points `2c` off a face, which the resolution leaves outside, the pin answers
///   inside (and a few the reverse).
///
/// - Topology and area: a ball subtracted from inside a block, touching a face within the
///   resolution; the wall between the ball's void and the outside is thinner than the
///   resolution at the touch and absent there, a mouth (PF2787); the pin keeps the point
///   contact (two shells where the face touches the ball, the whole of both areas).
///
/// `bug:point-in-solid-wrong-near-boundary`,
/// `bug:resolution-sized-features`,
/// `bug:body-minus-itself-is-invalid-empty`,
/// `bug:sub-resolution-wall-pinched-to-four-fins`.
pub fn slice() -> Vec<crate::t_slice::SliceDefect> {
    use crate::t_slice::{
        Check, PinOutcome, RES, SliceDefect, ball_pinched_on_a_plane, misplaced, near_coplanar,
    };
    use scx_testkit::recipe::{Op, Outcome, Shape};
    vec![
        SliceDefect {
            reason: "the pin builds a block with an extent at or below the resolution",
            check: Check::Outcome,
            applies: |r| {
                r.steps.is_empty()
                    && matches!(&r.base.shape, Shape::Block { size }
                        if size.iter().any(|&a| a > 0.0 && a <= RES))
            },
            holds: |_, _, run| match run.outcome {
                PinOutcome::Body => Ok(()),
                _ => Err(format!("the pin answers {:?}", run.outcome)),
            },
        },
        SliceDefect {
            reason: "the pin's empty body (a part less itself) fails its own manifold check",
            check: Check::Manifold,
            applies: |r| matches!(r.steps.as_slice(), [s] if s.op == Op::Difference && s.tool == r.base),
            holds: |_, _, run| {
                let f = run.facts.as_ref().ok_or("no body")?;
                let fev = f.topo.as_ref().map(|t| t.fev).map_err(Clone::clone)?;
                if fev == [0, 0, 0] && f.manifold == Ok(false) {
                    Ok(())
                } else {
                    Err(format!("fev {fev:?}, manifold {:?}", f.manifold))
                }
            },
        },
        SliceDefect {
            reason: "the pin keeps parallel faces less than c apart as separate patches",
            check: Check::Topology,
            applies: near_coplanar,
            holds: |r, _, run| {
                let want = match &r.outcome {
                    Outcome::Built(t) => t.patch_count().ok_or("no stated patches")?,
                    o => return Err(format!("truth {o:?}")),
                };
                let f = run.facts.as_ref().ok_or("no body")?;
                let got: u32 = f
                    .topo
                    .as_ref()
                    .map_err(Clone::clone)?
                    .patches
                    .values()
                    .sum();
                if got > want {
                    Ok(())
                } else {
                    Err(format!("pin patches {got}, truth {want}"))
                }
            },
        },
        SliceDefect {
            reason: "the pin keeps a ball's touch on a plane from inside as a point contact",
            check: Check::Topology,
            applies: ball_pinched_on_a_plane,
            holds: |r, _, run| {
                let want = match &r.outcome {
                    Outcome::Built(t) => t.shells,
                    o => return Err(format!("truth {o:?}")),
                };
                let f = run.facts.as_ref().ok_or("no body")?;
                let got = f.topo.as_ref().map_err(Clone::clone)?.shells;
                if got > want {
                    Ok(())
                } else {
                    Err(format!("pin shells {got}, truth {want}"))
                }
            },
        },
        SliceDefect {
            reason: "the pin keeps the area a ball's mouth on a plane opens",
            check: Check::Area,
            applies: ball_pinched_on_a_plane,
            holds: |r, _, run| {
                let want = r.truth.as_ref().and_then(|t| t.area).ok_or("no area")?;
                let got = *run
                    .facts
                    .as_ref()
                    .ok_or("no body")?
                    .area
                    .as_ref()
                    .map_err(Clone::clone)?;
                if got > want {
                    Ok(())
                } else {
                    Err(format!("pin area {got}, truth {want}"))
                }
            },
        },
        SliceDefect {
            reason: "the pin misplaces certain points within 1.5 sqrt(3) c of the boundary",
            check: Check::Classification,
            applies: |r| !matches!(r.outcome, Outcome::Refused(_)),
            holds: |_, pts, run| {
                let f = run.facts.as_ref().ok_or("no body")?;
                let m = misplaced(pts, &f.sides);
                if m.count > 0 && m.reach <= 1.5 {
                    Ok(())
                } else {
                    Err(format!("{} misplaced, reach {} c", m.count, m.reach))
                }
            },
        },
    ]
}

// ---------------------------------------------------------------------------------------
// The step-7 outcome difftest (`t_slice7`, 75 §13.48)

/// A pin answer that contradicts truth in `t_slice7`: the case and the quantity it covers, and
/// why the pin is wrong. An entry that covers no finding fails the run, so a fix to the pin
/// (or to the case) removes it.
pub struct PinDefect7 {
    pub case: &'static str,
    pub what: &'static str,
    pub reason: &'static str,
}

/// A quantity where the pin's answer is its own contract, not a defect, and not asked of it:
/// `pin_gives` is the value it gives, checked on every run.
pub struct ByDesign7 {
    pub case: &'static str,
    pub what: &'static str,
    pub pin_gives: f64,
    pub reason: &'static str,
}

/// A place where scx contradicts truth in `t_slice7` and is known to: the case, a text its
/// failure shows, and the task that closes it. An entry that no longer holds fails the run.
pub struct ScxGap7 {
    pub case: &'static str,
    pub shows: &'static str,
    pub reason: &'static str,
}

/// scx's known gaps.
pub fn slice7_scx_gaps() -> Vec<ScxGap7> {
    vec![]
}

/// The pin's contradictions of truth, found by `t_slice7`.
pub fn slice7() -> Vec<PinDefect7> {
    vec![]
}

/// The pin's contradictions of truth, found by `t_local` (research 78 LO10).
pub fn local() -> Vec<PinDefect7> {
    vec![]
}

/// What differs by design.
pub fn slice7_by_design() -> Vec<ByDesign7> {
    vec![]
}

/// `ring::wide` (`sm_Wide`) of a lower end `+inf` or an upper end `-inf`: an end that
/// overflowed (`sinh` of `[711, 712]`), a real value past `f64::MAX`.
///
/// The pin computes `inf - (inf * 1e-15 + 1e-300)`, a NaN, so the interval holds nothing
/// and every containment test on it fails; an exclusion test (`0` not in `F(X)`) then
/// passes where it must not. scx gives that end `f64::MAX` (`f64::MIN` for the upper end),
/// which the true value lies past, and widens a finite end as the pin does (research 79
/// TE0).
/// `bug:interval-overflow-passes-exclusion`.
pub fn r_wide() -> PinDefect<(f64, f64), scx_num::interval::Ivl> {
    PinDefect {
        reason: "the pin's widened end of an overflowed value is inf - inf, a NaN",
        applies: Applies::Inputs(|(a, b)| {
            !a.is_nan() && !b.is_nan() && (*a == f64::INFINITY || *b == f64::NEG_INFINITY)
        }),
        check: |(a, b), r| {
            let lo = if *a == f64::INFINITY {
                f64::MAX
            } else {
                a - (a.abs() * 1.0e-15 + 1.0e-300)
            };
            let hi = if *b == f64::NEG_INFINITY {
                f64::MIN
            } else {
                b + (b.abs() * 1.0e-15 + 1.0e-300)
            };
            if r.lo.to_bits() == lo.to_bits() && r.hi.to_bits() == hi.to_bits() {
                Ok(())
            } else {
                Err(format!(
                    "want [{lo:e}, {hi:e}], an overflowed end at f64::MAX; got {r:?}"
                ))
            }
        },
    }
}

// ---------------------------------------------------------------------------------------
// The sheet-metal outcome difftest (`t_sheet`, research 78 SH7)

/// The pin's contradictions of truth, found by `t_sheet`: the case and the quantity, as
/// `PinDefect7`. An entry that covers no finding fails the run.
pub fn sheet() -> Vec<PinDefect7> {
    vec![]
}

/// The pin's contradictions of truth, found by `t_taper`: the case and the quantity, as
/// `PinDefect7`. An entry that covers no finding fails the run.
pub fn taper() -> Vec<PinDefect7> {
    // Walls that meet below the end and a section that goes on (research 88,
    // make-primitives slice 3): the pin refuses both;
    // scx builds each with its closed-form volume. Refusals, not wrong solids. The pin
    // builds `chamfer-vanishes` at its truth since #30187 (walls that meet exactly at the
    // far end close there), so it left this list at the re-pin to 1dd23931a8, and
    // `rounded-corner-two-events` since #38211, off the list at the re-pin to 0b976da3bc.
    let refused = "the pin refuses walls that meet below the end (DraftCornerRefused WallCloses); scx goes on in stages";
    vec![
        PinDefect7 {
            case: "dumbbell-to-the-apexes",
            what: "volume",
            reason: refused,
        },
        PinDefect7 {
            case: "dumbbell-past-the-neck",
            what: "volume",
            reason: refused,
        },
    ]
}

// ---- TV3b: the four truth-test defects scx fixed (research 83 §8) ------------------------

type E1Ops = Option<((bool, f64, f64, f64), (scx_num::extent1d::Inversion, bool))>;

/// A point interval asked for the parameter of a finite value: `0/0` at its point, which the pin's
/// `denom < |numer| * SM_EFF_ZERO` lets through as NaN, and `x/0` off it where
/// `|numer| * SM_EFF_ZERO` underflows to 0, which it lets through as ±inf. scx answers no
/// parameter (TV3b). The check: no parameter, its own point contained, and the rest of the
/// answer the point's.
/// `bug:non-finite-input-answered`.
pub fn e1_point_inversion() -> PinDefect<([f64; 2], f64), E1Ops> {
    PinDefect {
        reason: "the pin's inversion of a point interval divides by its zero length: NaN at its point, ±inf off it below SM_EFF_ZERO",
        applies: Applies::Inputs(|&(a, v)| {
            a[0] == a[1] && v.is_finite() && crate::facade::x::e1(a).is_some()
        }),
        check: |&(a, v), r| {
            let ((_, clamp, eval, dist), (inv, _)) = r.as_ref().ok_or("scx takes this interval")?;
            if inv.parameter.is_some() {
                return Err(format!("{inv:?}: a point interval has no parameter"));
            }
            if v == a[0] && !inv.contained {
                return Err(format!("{inv:?}: its own point is contained"));
            }
            if *clamp != a[0] || *eval != a[0] || *dist != (v - a[0]).abs() {
                return Err(format!(
                    "clamp {clamp}, evaluate {eval}, distance {dist} at {v}"
                ));
            }
            Ok(())
        },
    }
}

fn e2_refused(r: &scx_num::Result<scx_num::vector2d::Point2>) -> Result<(), String> {
    match r {
        Err(e)
            if matches!(
                e.failure(),
                Some(scx_num::error::NumFailure::PointOutsideExtent { .. })
            ) =>
        {
            Ok(())
        }
        other => Err(format!("{other:?}: a point outside is refused")),
    }
}

type E2Tol = Option<(
    (bool, (bool, f64), (bool, scx_num::vector2d::Vec2)),
    (u32, scx_num::Result<scx_num::vector2d::Point2>),
)>;

/// `bug:point-outside-box-called-inside`. Since #33809 the pin's boundary test asks for the
/// other coordinate within the side's span, but where the tolerance is as large as the
/// coordinates (1e20 and up) its inversion still accepts a point its own containment test
/// refuses, and refuses one inside to tolerance of a box of no width. scx's inversion takes
/// exactly the points its containment test does.
pub fn e2_point_tol() -> PinDefect<([f64; 4], [f64; 2], f64), E2Tol> {
    PinDefect {
        reason: "the pin's inversion and its containment test disagree where the tolerance is as large as the coordinates",
        applies: Applies::Disagreeing,
        check: |_, r| {
            let ((inside, _, _), (_, inv)) = r.as_ref().ok_or("scx takes this extent")?;
            match (inside, inv) {
                (true, Ok(_)) => Ok(()),
                (false, _) => e2_refused(inv),
                (true, Err(e)) => Err(format!("a point inside is refused: {e:?}")),
            }
        },
    }
}

type PbQ = Option<(bool, [scx_num::extent1d::ExtentPointType; 3], f64)>;

/// The distance from `p` to the box `r` by projected coordinate descent on its basis
/// coordinates (an upper bound: every iterate is a point of the box), and the largest
/// distance outside one plane with the box on its inner side (a lower bound): each face's, and
/// the box's supporting plane square to the way from the last iterate to `p`.
fn pb_distance_bounds(r: &BoxR, p: V) -> Option<(f64, f64)> {
    let b = r.b.map(|v| {
        let l = len3(v);
        scale3(v, 1.0 / l)
    });
    let det = dot3(b[0], cross3(b[1], b[2]));
    if !det.is_finite() || det.abs() < 1e-12 {
        return None;
    }
    let lo = r.i.map(|i| i[0].min(i[1]));
    let hi = r.i.map(|i| i[0].max(i[1]));
    // the faces: normal of the plane a_k = const is b_i x b_j, outward by the sign
    let mut lower: f64 = 0.0;
    for k in 0..3 {
        let (i, j) = ((k + 1) % 3, (k + 2) % 3);
        let n = cross3(b[i], b[j]);
        let n = scale3(n, det.signum() / len3(n));
        // a_k = dot(x, n) / dot(b_k, n)
        let bk = dot3(b[k], n);
        let pk = dot3(p, n);
        lower = lower.max(lo[k] * bk - pk).max(pk - hi[k] * bk);
    }
    let mut a: [f64; 3] = [0, 1, 2].map(|k| 0.5 * (lo[k] + hi[k]));
    let at = |a: &[f64; 3]| {
        add3(
            scale3(b[0], a[0]),
            add3(scale3(b[1], a[1]), scale3(b[2], a[2])),
        )
    };
    for _ in 0..200_000 {
        let mut moved: f64 = 0.0;
        for k in 0..3 {
            let rr = sub3(p, at(&a));
            let next = (a[k] + dot3(rr, b[k])).clamp(lo[k], hi[k]);
            moved = moved.max((next - a[k]).abs());
            a[k] = next;
        }
        if moved == 0.0 {
            break;
        }
    }
    let way = sub3(p, at(&a));
    let upper = len3(way);
    if upper > 0.0 {
        let n = scale3(way, 1.0 / upper);
        let reach: f64 = (0..3)
            .map(|k| {
                let bn = dot3(b[k], n);
                (lo[k] * bn).max(hi[k] * bn)
            })
            .sum();
        lower = lower.max(dot3(p, n) - reach);
    }
    Some((lower, upper))
}

/// Where [`pb_point_queries`]'s inputs land: the pin's distance true to the check's slack, the
/// pin's overflow on a skew box (the true distance in f64's range, and past it) and on a square
/// one, and the pin's three answers to a point not finite. scx's distance is true in all but the
/// last three.
pub const PB_NEAR: &str = "the pin's distance is within the check's absolute slack";
pub const PB_SKEW_OVERFLOW: &str = "a far point's distance is f64::MAX in the pin, on a skew box";
pub const PB_SKEW_PAST_RANGE: &str = "a distance past f64's range, so scx's infinity is right, is f64::MAX in the pin, on a skew box";
pub const PB_SQUARE_OVERFLOW: &str =
    "a far point's distance is infinite in the pin, on a square box";
pub const PB_NOT_FINITE_0: &str = "a point not finite: scx NaN, the pin 0";
pub const PB_NOT_FINITE_MAX: &str = "a point not finite: scx NaN, the pin f64::MAX";
pub const PB_NOT_FINITE_INF: &str = "a point not finite: scx NaN, the pin infinity";

/// `PseudoBox::distance_to_point` is the exact distance (TV3b). So is the pin's since
/// 4ea5c83307 (#33910), to rounding, but for a point so far off that the square of its distance
/// overflows: there it answers `f64::MAX` on a skew box, and infinity from an edge or corner of
/// a square one. The check: containment and
/// classification agree with the pin; scx's distance is the true one, as [`pb_distance_bounds`]
/// brackets it with neither kernel's code; and the pin's is too, or is the overflow of its kind of
/// box. `t_pbox::pb_point_queries_differ_in_these_counts` holds how many inputs land where.
/// `bug:distance-to-skew-box-assumes-square`.
pub fn pb_point_queries() -> crate::harness::RecBetter<(BoxR, V, f64), PbQ> {
    crate::harness::RecBetter {
        reason: "the pin's distance from a box to a far point overflows",
        check: |(r, p, _), x, pin| pb_point_verdict(r, *p, x.as_ref(), pin),
    }
}

/// [`pb_point_queries`]'s verdict on one input.
pub fn pb_point_verdict(
    r: &BoxR,
    p: V,
    x: Option<&(bool, [scx_num::extent1d::ExtentPointType; 3], f64)>,
    pin: &crate::harness::Out,
) -> Result<crate::harness::Verdict, String> {
    use crate::harness::{Item, Verdict, want};
    let Some(x) = x else {
        return if *pin == want(None::<(bool, [scx_num::extent1d::ExtentPointType; 3], f64)>) {
            Err("neither takes this box, so nothing differs".into())
        } else {
            Err("both or neither take this box".into())
        };
    };
    let ox = want(Some((x.0, x.1, 0.0_f64)));
    let n = ox.bits.len();
    if pin.text != ox.text || pin.bits.len() != n || n == 0 || ox.bits[..n - 1] != pin.bits[..n - 1]
    {
        return Err("containment or classification differs, or only one takes the box".into());
    }
    // The pin's answer is its fingerprint: the same shape as scx's, the distance last.
    let pin_d = match pin.bits.last() {
        Some(Item::F(b)) => f64::from_bits(*b),
        _ => return Err("the pin's answer holds no distance".into()),
    };
    if !finite(&p) {
        // scx's NaN is by intent (`distance_to_point`'s doc); the pin gives a number
        if !x.2.is_nan() {
            return Err(format!("distance {} of a point not finite", x.2));
        }
        return if pin_d == 0.0 {
            Ok(Verdict::Labelled(PB_NOT_FINITE_0))
        } else if pin_d == f64::MAX {
            Ok(Verdict::Labelled(PB_NOT_FINITE_MAX))
        } else if pin_d == f64::INFINITY {
            Ok(Verdict::Labelled(PB_NOT_FINITE_INF))
        } else {
            Err(format!("a point not finite: scx NaN, the pin {pin_d}"))
        };
    }
    // The truth is neither kernel's: `pb_distance_bounds`, this test's own bracket. For a
    // far point it is taken on the box and point scaled by 2^-600 (exact), so that no
    // square or sum in it overflows; `s` is the scale of every length below.
    let far = r.i.iter().flatten().chain(&p).any(|c| c.abs() > 1e150);
    let s = if far {
        f64::from_bits(0x1A70_0000_0000_0000)
    } else {
        1.0
    };
    let scaled = BoxR {
        b: r.b,
        i: r.i.map(|i| i.map(|c| c * s)),
    };
    let q = p.map(|c| c * s);
    let (lower, upper) = pb_distance_bounds(&scaled, q).ok_or("the basis spans a box")?;
    let slack = 1e-9 * (s + upper + biggest(&q));
    let near = 1e-7 * (s + upper);
    // The distance is proved past f64's range: the lower bound is, by more than its rounding. (An
    // upper bound there shows nothing.)
    let past_range = lower > f64::MAX * s * (1.0 + 1e-9);
    let is_true = |d: f64| {
        if d == f64::INFINITY {
            return past_range;
        }
        let d = d * s;
        d >= lower - slack && d <= upper + slack && (upper - d).abs() <= near
    };
    let d = x.2;
    if !is_true(d) {
        return Err(format!(
            "distance {d}, bounds [{lower:e}, {upper:e}] / {s:e}"
        ));
    }
    if is_true(pin_d) {
        return Ok(Verdict::Labelled(PB_NEAR));
    }
    // The overflowed square is infinite: so is the distance to an edge or corner of a square
    // box, while a skew one's search over its faces starts at f64::MAX, which no infinity
    // betters. scx's distance is in the bracket by here; only the pin's is excused.
    let [u, v, w] = r.b.map(direction);
    let square = [dot3(u, v), dot3(v, w), dot3(w, u)]
        .iter()
        .all(|c| c.abs() < 1e-12);
    let least = lower / s;
    if far && least * least == f64::INFINITY {
        if square && pin_d == f64::INFINITY {
            return Ok(Verdict::Labelled(PB_SQUARE_OVERFLOW));
        }
        if !square && pin_d == f64::MAX {
            return Ok(Verdict::Labelled(if past_range {
                PB_SKEW_PAST_RANGE
            } else {
                PB_SKEW_OVERFLOW
            }));
        }
    }
    Err(format!(
        "the pin's distance {pin_d:e}, scx's {d:e}, the true one from {least:e} to {:e}, square \
         box {square}: not that box's overflow",
        upper / s
    ))
}

/// The least base area of any box about `z` holding `pts`: the least-area rectangle has a
/// side along a hull edge, and every hull edge is the direction of a pair of points.
fn ps_least_base_area(pts: &[V], z: V) -> f64 {
    let z = direction(z);
    let t = if z[0].abs() < 0.6 {
        [1.0, 0.0, 0.0]
    } else {
        [0.0, 1.0, 0.0]
    };
    let u = direction(cross3(z, t));
    let v = cross3(z, u);
    let flat: Vec<(f64, f64)> = pts.iter().map(|&q| (dot3(q, u), dot3(q, v))).collect();
    let mut best = f64::INFINITY;
    for a in &flat {
        for c in &flat {
            let (dx, dy) = (c.0 - a.0, c.1 - a.1);
            let l = (dx * dx + dy * dy).sqrt();
            if l.is_nan() || l <= 0.0 {
                continue;
            }
            let (ex, ey) = (dx / l, dy / l);
            let span = |f: &dyn Fn(&(f64, f64)) -> f64| {
                let (lo, hi) = flat
                    .iter()
                    .map(f)
                    .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), x| {
                        (lo.min(x), hi.max(x))
                    });
                hi - lo
            };
            best = best.min(span(&|q| q.0 * ex + q.1 * ey) * span(&|q| q.1 * ex - q.0 * ey));
        }
    }
    if best.is_finite() { best } else { 0.0 }
}

/// scx's tight box (TV3b) is the least-area box about `z` (rotating calipers): it holds
/// every point, its third vector is `z`, and its base area is the least over every pair
/// direction. The pin's five rotations and hull-edge turn land near it, not on it.
fn ps_tight_least(pts: &Pts, b: &Option<XBox>, z: Option<V>) -> Result<(), String> {
    let Some((v, iv)) = b else {
        return if pts.0.is_empty() {
            Ok(())
        } else {
            Err("scx boxes these points".into())
        };
    };
    if let Some(z) = z {
        let w = direction(z);
        let c = dot3(v[2].to_array(), w);
        if (c.abs() - 1.0).abs() > 1e-12 {
            return Err(format!("{:?} is not along {w:?}", v[2]));
        }
    }
    let size = pts.0.iter().fold(1.0_f64, |m, q| m.max(biggest(q)));
    let tol = 1e-9 * size;
    let basis = scx_algo::pseudo_box::BoxBasis::new(v[0], v[1], v[2]).ok_or("a basis")?;
    let bx = scx_algo::pseudo_box::PseudoBox::new(basis, *iv);
    for q in &pts.0 {
        if !bx.contains_point(scx_num::vector3d::Point3::new(q[0], q[1], q[2]), tol) {
            return Err(format!("the box misses {q:?}"));
        }
    }
    let area = iv[0].length() * iv[1].length();
    let least = ps_least_base_area(&pts.0, v[2].to_array());
    if (area - least).abs() > 1e-9 * (1.0 + size * size) {
        return Err(format!("base area {area}, least {least}"));
    }
    Ok(())
}

/// scx's whole set answer where the tight box is what moved: the type is
/// scx's plane fit's (compared with the pin's in `gu_best_fit_plane`), the centroid is the
/// mean, the box the hull, and the tight box [`ps_tight_least`].
fn ps_set_truth(pts: &Pts, tol: f64, out: &SetOut) -> Result<(), String> {
    use crate::t_gutil::{xdir, xtype};
    let (kind, c, normal, aab, tight) = out;
    let xp: Vec<scx_num::vector3d::Point3> = pts
        .0
        .iter()
        .map(|q| scx_num::vector3d::Point3::new(q[0], q[1], q[2]))
        .collect();
    let f = scx_algo::geom::fit::best_fit_plane(&xp, tol.abs()).map_err(|e| format!("{e:?}"))?;
    let fit: FitOut = (
        xtype(f.set_type),
        f.point,
        xdir(f.direction),
        f.max_plane_gap,
        f.max_centroid_gap,
    );
    if *kind != fit.0 {
        return Err(format!("the set is {kind}, its fit {}", fit.0));
    }
    let n = pts.0.len().max(1) as f64;
    let mean = pts
        .0
        .iter()
        .fold([0.0; 3], |s, q| add3(s, scale3(*q, 1.0 / n)));
    let size = pts.0.iter().fold(1.0_f64, |m, q| m.max(biggest(q)));
    if len3(sub3(c.to_array(), mean)) > 1e-12 * size {
        return Err(format!("centroid {c:?}, mean {mean:?}"));
    }
    if let Some((lo, hi)) = aab {
        for q in &pts.0 {
            if (0..3).any(|k| q[k] < lo[k] || q[k] > hi[k]) {
                return Err(format!("the box misses {q:?}"));
            }
        }
    }
    // a linear set's box is about its frame's z, not the normal: judged about its own
    let _ = normal;
    ps_tight_least(pts, tight, None)
}

/// `e3_pair`'s result: the two distances, and the cone's axis and half angle.
pub type E3Pair = Option<((f64, f64), Option<([f64; 3], f64)>)>;

/// The cone of directions between overlapping boxes whose centres are a small distance
/// apart: the pin compares the offset's squared length with a length, so every offset
/// under `1e-6 sqrt(scale)` reads as none and the axis is `+z`. The check: the distances
/// agree with the pin; both half angles are `PI`; the pin's axis is `+z`; scx's is the unit
/// vector from `a`'s centre to `b`'s.
/// `bug:axis-of-two-close-boxes-lost`.
pub fn e3_pair() -> crate::harness::RecBetter<([f64; 6], [f64; 6]), E3Pair> {
    crate::harness::RecBetter {
        reason: "the pin reads a small centre offset of overlapping boxes as none",
        check: |(a, b), x, pin| {
            use crate::harness::{Verdict, want};
            let Some(x) = x else {
                return Err("both or neither take these boxes".into());
            };
            let Some((xa, xt)) = x.1 else {
                return Err("both or neither give a cone".into());
            };
            // The pin: the same distances, and the overlap cone with the axis `+z`.
            let pin_is = want(Some((x.0, Some(([0.0_f64, 0.0, 1.0], PI)))));
            if *pin != pin_is {
                return Err(format!("not the overlap case: scx {xt}, pin {pin:?}"));
            }
            if xt != PI {
                return Err(format!("not the overlap case: scx {xt}"));
            }
            let d: [f64; 3] =
                std::array::from_fn(|i| (b[i] + b[i + 3]) / 2.0 - (a[i] + a[i + 3]) / 2.0);
            let len = d.iter().map(|v| v * v).sum::<f64>().sqrt();
            if len.is_nan() || len <= 0.0 {
                return Err("the centres coincide".into());
            }
            let off = (0..3)
                .map(|i| (xa[i] - d[i] / len).abs())
                .fold(0.0, f64::max);
            if off > 1e-6 {
                return Err(format!("axis {xa:?}, centres {d:?}"));
            }
            Ok(Verdict::Better(format!(
                "the axis between centres {len:e} apart"
            )))
        },
    }
}

/// A point set's centroid and mean radius where a distance from the centroid squares past
/// `f64::MAX`: the pin measures with `sqrt(dx*dx + dy*dy)`, which overflows, and refuses; scx
/// measures with the correctly rounded `hypot` (PF1607, research 95 D1), whose answer is
/// finite. The check: the pin's way is not finite there; scx answers, with the centroid of
/// the plain sums (the pin's) and the mean distance within
/// [`BOUND`](crate::t_hypot_truth::BOUND) ulps of the double-double truth.
pub fn centroid_and_mean_radius()
-> PinDefect<(List<[f64; 2]>,), scx_num::error::Result<scx_num::math::PointSetSummary>> {
    PinDefect {
        reason: "the pin's distance squares past f64::MAX and it refuses; hypot does not",
        applies: Applies::Disagreeing,
        check: |(l,), r| {
            use scx_num::vector2d::Point2;
            let pts: Vec<Point2> = l.0.iter().map(|&p| Point2::new(p[0], p[1])).collect();
            let s = r.as_ref().map_err(|e| format!("scx refuses: {e:?}"))?;
            let n = pts.len() as f64;
            let (sx, sy) = pts.iter().fold((0.0, 0.0), |(x, y), p| (x + p.x, y + p.y));
            if s.centroid != Point2::new(sx / n, sy / n) {
                return Err(format!("centroid {:?} is not the sums'", s.centroid));
            }
            let (pin, truth) = crate::t_hypot_truth::mean_radius_ways(&pts, s.centroid);
            if pin.is_finite() {
                return Err(format!(
                    "the pin's way is finite ({pin}): not the overflow case"
                ));
            }
            let e = scx_testkit::dd::ulp_err(s.mean_distance, truth, 0);
            if e > crate::t_hypot_truth::BOUND {
                return Err(format!(
                    "mean distance {} is {e} ulps from the truth",
                    s.mean_distance
                ));
            }
            Ok(())
        },
    }
}

// ---- places that are whole periods from a value (`Extent1d::periodic_wrap` and its callers) ----

const PLACE_DRIFTS: &str = "the pin's place of a value many periods out is off by the rounding of the count times the period";

/// `x` exactly.
fn exact(x: f64) -> Result<Rat, String> {
    Rat::from_f64(x).ok_or_else(|| format!("{x} is not finite"))
}
/// What a place worked out from numbers of these sizes may be off by: the zero that ends snap
/// within, and the rounding of the sums.
fn place_slack(sizes: &[f64]) -> Result<Rat, String> {
    let big = sizes.iter().fold(0.0_f64, |m, x| m.max(x.abs()));
    exact(scx_num::math::EFF_ZERO + 4.0 * f64::EPSILON * big)
}
/// The least value that is whole periods from `v` and at least `from`, exactly.
fn first_place(v: &Rat, period: &Rat, from: &Rat) -> Option<Rat> {
    let period = period.abs();
    let turns = (from - v).checked_div(&period)?.ceil_at(0);
    Some(v + &(turns * period))
}
/// How far `x` is from the nearest value that is whole periods from `v`, exactly.
fn off_place(x: &Rat, v: &Rat, period: &Rat) -> Option<Rat> {
    let above = first_place(v, period, x)? - x;
    let below = period.abs() - &above;
    Some(above.min(below))
}
/// `x` is whole periods from `v`, to the rounding of `sizes`.
fn whole_periods(what: &str, x: f64, v: f64, period: f64, sizes: &[f64]) -> Result<(), String> {
    let off = off_place(&exact(x)?, &exact(v)?, &exact(period)?).ok_or("a period of 0")?;
    if off <= place_slack(sizes)? {
        Ok(())
    } else {
        Err(format!(
            "{what} {x} is {:e} from every place of {v} at period {period}",
            off.to_f64()
        ))
    }
}

/// `dist` is the distance from `end` to the nearest value that is whole periods from `v`, to the
/// rounding of `sizes`. Its sign is not read: upstream's is negative below the start.
fn near_place(
    what: &str,
    dist: f64,
    end: f64,
    v: f64,
    period: f64,
    sizes: &[f64],
) -> Result<(), String> {
    let off = off_place(&exact(end)?, &exact(v)?, &exact(period)?).ok_or("a period of 0")?;
    if (&off - &exact(dist)?.abs()).abs() <= place_slack(sizes)? {
        Ok(())
    } else {
        Err(format!("{what}: {dist}, not {}", off.to_f64()))
    }
}
/// The tolerance the periodic questions use for `tol`.
fn periodic_zero(tol: f64) -> f64 {
    if tol > 0.0 {
        tol
    } else {
        scx_num::math::EFF_ZERO_DEG
    }
}
/// Whether the interval `a`, grown by the tolerance, holds a value that is whole periods from `v`;
/// `None` where that hangs on less than the rounding.
fn holds_a_place(a: &[f64; 2], v: f64, period: f64, tol: f64) -> Result<Option<bool>, String> {
    let zero = exact(periodic_zero(tol))?;
    let slack = place_slack(&[a[0], a[1], period])?;
    let (v, period) = (exact(v)?, exact(period)?);
    let (min, max) = (exact(a[0])?, exact(a[1])?);
    let holds = |by: Rat| -> Result<bool, String> {
        let first = first_place(&v, &period, &(&min - &by)).ok_or("a period of 0")?;
        Ok(first <= &max + &by)
    };
    let (sure, may) = (holds(&zero - &slack)?, holds(&zero + &slack)?);
    Ok((sure == may).then_some(sure))
}
/// Where "not contained" stands, here and in the pin, though the interval can hold a place of `v`:
/// a period that is no more than the zero, or that does not change `v`, moves nothing.
fn may_miss(v: f64, period: f64) -> bool {
    period.abs() <= scx_num::math::EFF_ZERO || v + period == v
}
/// `place` is in the interval `a` grown by the tolerance, to the rounding.
fn within(place: f64, a: &[f64; 2], tol: f64) -> Result<(), String> {
    let zero = periodic_zero(tol);
    let by = exact(zero)? + place_slack(&[a[0], a[1], zero])?;
    let at = exact(place)?;
    if at < exact(a[0])? - &by || at > exact(a[1])? + &by {
        return Err(format!(
            "contained, and its place {place} is outside of {a:?}"
        ));
    }
    Ok(())
}
/// The inputs whose place the pin gets to the bit: `v` at most two periods from the start, and the
/// circle within sizes where a product of the period is told to less than the zero.
fn near_by(a: &[f64; 2], v: f64, period: f64) -> bool {
    let sizes = [a[0], a[1], a[0] - period, a[0] + period, v];
    sizes.iter().all(|x| x.abs() <= 512.0) && (v - a[0]).abs() <= 2.0 * period.abs()
}
/// Fails where `said` is not the answer `truth` settles.
fn settled(what: &str, said: bool, truth: Option<bool>) -> Result<(), String> {
    match truth {
        Some(t) if t != said => Err(format!("{what}: {said}, not {t}")),
        _ => Ok(()),
    }
}
/// The place of `v` in the interval `a` taken as one period, as `periodic_wrap` gives it.
fn wrapped(a: &[f64; 2], v: f64, got: f64) -> Result<(), String> {
    let zero = scx_num::math::EFF_ZERO;
    if a[1] - a[0] <= zero {
        // no length to turn by
        return if got == v {
            Ok(())
        } else {
            Err(format!("{got} is not {v}"))
        };
    }
    if got < a[0] - zero || got > a[1] + zero {
        return Err(format!("{got} is outside of {a:?}"));
    }
    whole_periods("the place", got, v, a[1] - a[0], a)
}

/// `Extent1d::periodic_wrap` of a value many lengths out is placed to the last bit.
/// `bug:periodic-place-drifts`.
pub fn e1_periodic_wrap() -> PinDefect<([f64; 2], f64), Option<f64>> {
    PinDefect {
        reason: PLACE_DRIFTS,
        applies: Applies::Disagreeing,
        check: |&(a, v), r| wrapped(&a, v, r.ok_or("scx takes this interval")?),
    }
}

/// An interval, a value, the period and the tolerance.
type PeriodicIn = ([f64; 2], f64, f64, f64);
type Contains = Option<(f64, scx_num::extent1d::PeriodicContainment)>;

/// The value `Extent1d::contains_periodic_value` reports is whole periods from the one it is given,
/// what it says of the interval agrees with that ([`may_miss`]), and the distances are those to the
/// ends round the circle, for an interval that is no longer than the period with the tolerance added.
/// `bug:periodic-place-drifts`.
pub fn e1_periodic_value() -> PinDefect<PeriodicIn, Contains> {
    PinDefect {
        reason: PLACE_DRIFTS,
        applies: Applies::Disagreeing,
        check: |&(a, v, p, t), r| {
            let (clamp, c) = r.as_ref().ok_or("scx takes this interval")?;
            let sizes = [a[0], a[1], p];
            whole_periods("the place", c.periodic_value, v, p, &sizes)?;
            if c.contained {
                within(c.periodic_value, &a, t)?;
            }
            if c.contained || !may_miss(v, p) {
                settled("contained", c.contained, holds_a_place(&a, v, p, t)?)?;
            }
            // the distances are held to the truth below
            let nearer = usize::from(c.dist_to_min >= c.dist_to_max);
            let want = if c.contained {
                c.periodic_value
            } else {
                a[nearer]
            };
            if *clamp != want {
                return Err(format!("clamped to {clamp}, not {want}"));
            }
            if a[1] - a[0] + periodic_zero(t) > p.abs() {
                return Ok(()); // the distances are of the place alone, not of the nearest one
            }
            for (end, dist) in [(a[0], c.dist_to_min), (a[1], c.dist_to_max)] {
                near_place("a distance", dist, end, v, p, &sizes)?;
            }
            Ok(())
        },
    }
}

/// The distance of `Extent1d::is_value_on_periodic_boundary` is that from the value to the nearer end
/// round the circle, for an interval that is no longer than the period with the tolerance added.
/// `bug:periodic-place-drifts`.
pub fn e1_periodic_boundary() -> PinDefect<PeriodicIn, Option<(bool, f64)>> {
    PinDefect {
        reason: PLACE_DRIFTS,
        applies: Applies::Disagreeing,
        check: |&(a, v, p, t), r| {
            let &(on, dist) = r.as_ref().ok_or("scx takes this interval")?;
            if on != (dist < t) {
                return Err(format!("{on} at a distance of {dist}"));
            }
            if a[1] - a[0] + periodic_zero(t) > p.abs() {
                return Ok(()); // the distance is of one place, not of the nearest one
            }
            let off = |end: f64| -> Result<Rat, String> {
                off_place(&exact(end)?, &exact(v)?, &exact(p)?)
                    .ok_or_else(|| "a period of 0".to_owned())
            };
            let nearer = off(a[0])?.min(off(a[1])?);
            // its sign is not read, as in `near_place`
            if (&nearer - &exact(dist)?.abs()).abs() <= place_slack(&[a[0], a[1], p])? {
                Ok(())
            } else {
                Err(format!("the distance: {dist}, not {}", nearer.to_f64()))
            }
        },
    }
}

/// Two intervals, the period and the tolerance.
type PeriodicPair = ([f64; 2], [f64; 2], f64, f64);

/// Two intervals are apart where neither holds a place of an end of the other.
/// `bug:periodic-place-drifts`.
pub fn e1_are_disjoint_periodic() -> PinDefect<PeriodicPair, Option<bool>> {
    PinDefect {
        reason: PLACE_DRIFTS,
        applies: Applies::Disagreeing,
        check: |&(a, b, p, t), r| {
            let apart = r.ok_or("scx takes these intervals")?;
            let mut truth = Some(true);
            for (e, v) in [(&a, b[0]), (&a, b[1]), (&b, a[0]), (&b, a[1])] {
                match holds_a_place(e, v, p, t)? {
                    Some(true) if apart && may_miss(v, p) => truth = None,
                    Some(true) => return settled("apart", apart, Some(false)),
                    None => truth = None,
                    Some(false) => {}
                }
            }
            settled("apart", apart, truth)
        },
    }
}

/// A box, a point, the two periods and the tolerance.
type PeriodicBox = ([f64; 4], [f64; 2], f64, f64, f64);
type BoxHolds = Option<(bool, scx_num::vector2d::Point2)>;

/// [`e1_periodic_value`] along each axis of a box.
/// `bug:periodic-place-drifts`.
pub fn e2_contains_periodic_point() -> PinDefect<PeriodicBox, BoxHolds> {
    PinDefect {
        reason: PLACE_DRIFTS,
        applies: Applies::Disagreeing,
        check: |&(a, q, u, v, t), r| {
            let (inside, place) = r.as_ref().ok_or("scx takes this box")?;
            let mut missed = false;
            let mut truth = Some(true);
            for (e, x, p, got) in [
                ([a[0], a[2]], q[0], u, place.x),
                ([a[1], a[3]], q[1], v, place.y),
            ] {
                let held = if p == 0.0 {
                    let zero = periodic_zero(t);
                    if got != x {
                        return Err(format!(
                            "{got}: a coordinate that is not periodic stays {x}"
                        ));
                    }
                    Some(e[0] - zero <= x && x <= e[1] + zero)
                } else if x.is_finite() && p.is_finite() {
                    whole_periods("the place", got, x, p, &[e[0], e[1], p])?;
                    if *inside {
                        within(got, &e, t)?;
                    }
                    missed |= may_miss(x, p);
                    holds_a_place(&e, x, p, t)?
                } else {
                    // no place to hold it to: the box does not hold it
                    Some(false)
                };
                truth = match (truth, held) {
                    (Some(false), _) | (_, Some(false)) => Some(false),
                    (Some(true), Some(true)) => Some(true),
                    _ => None,
                };
            }
            if missed && !inside {
                return Ok(());
            }
            settled("inside", *inside, truth)
        },
    }
}

type ClampIn = ([f64; 2], [f64; 2], List<f64>, Option<bool>, bool);
type Clamped = Option<(scx_num::Result<bool>, Vec<f64>, Vec<u64>)>;

/// `ExtentNd::clamp_vector` of periodic values: each wrapped by the length of its interval.
/// `bug:periodic-place-drifts`.
pub fn end_clamp_vector() -> PinDefect<ClampIn, Clamped> {
    PinDefect {
        reason: PLACE_DRIFTS,
        applies: Applies::Disagreeing,
        check: |(a, b, vals, per, _), r| {
            let (moved, out, counts) = r.as_ref().ok_or("scx takes these intervals")?;
            if *per != Some(true) || *answer(moved)? || counts.iter().any(|&c| c != 0) {
                return Err(format!(
                    "{moved:?}, {counts:?}: a wrapped value is not a clamped one"
                ));
            }
            let (&[x, y], [v, w, ..]) = (out.as_slice(), vals.0.as_slice()) else {
                return Err(format!("{out:?}: a value for each interval"));
            };
            wrapped(a, *v, x)?;
            wrapped(b, *w, y)
        },
    }
}

/// `b` is a point of the circle, and whole periods from the start of `a`.
fn point_at_start(a: &[f64; 2], b: &[f64; 2], period: f64) -> bool {
    let off = || {
        let slack = place_slack(&[a[0], a[1], b[0], period]).ok()?;
        let off = off_place(&exact(a[0]).ok()?, &exact(b[0]).ok()?, &exact(period).ok()?)?;
        Some(off <= slack)
    };
    b[1] - b[0] <= scx_num::math::EFF_ZERO && off() == Some(true)
}
/// Above this, [`common_pieces`] reads some of the pieces.
const MANY_PIECES: usize = 500;
/// `pieces` against the values that `a` holds of the copies of `b` by whole periods, the period's
/// sign without meaning: each piece is in both, no part is there twice, and together they are as
/// long as the overlaps. All of `a` where `b` is the circle. Of very many pieces some are read: each
/// of those is a whole copy, or a part of one at an end of `a`, and as many stand in order as `b`
/// has copies that meet `a`.
fn common_pieces(
    a: &[f64; 2],
    b: &[f64; 2],
    period: f64,
    pieces: &[scx_num::extent1d::Extent1d],
) -> Result<(), String> {
    let slack = place_slack(&[a[0], a[1], period])?;
    let (a0, a1, b1, turn) = (
        exact(a[0])?,
        exact(a[1])?,
        exact(b[1])?,
        exact(period)?.abs(),
    );
    if turn.is_zero() {
        return Err("a period of 0".to_owned());
    }
    let length = &b1 - &exact(b[0])?;
    // By the exact length, told as closed, or a turn as it is stored: one end is the other a turn
    // on, rounded. The size of ends far out alone is no part of it: an interval in the gap that one
    // just short of a turn leaves meets nothing.
    let p = period.abs();
    let stored = (b[0] + p == b[1] || b[1] - p == b[0]) && &turn - &length <= &turn * &exact(1e-6)?;
    let circle = length >= turn || scx_num::tol::are_same(b[1] - b[0], p) || stored;
    let copy = |from: &Rat| first_place(&b1, &turn, from).ok_or("a period of 0");
    let mut got = Rat::zero();
    let mut ends = Vec::new();
    let many = pieces.len() > MANY_PIECES;
    if many {
        // the first copy that ends in `a` or past it, and the copies from there that start in `a`
        let start = &copy(&a0)? - &length;
        let met = (&a1 - &start).checked_div(&turn).ok_or("a period of 0")?;
        if pieces.windows(2).any(|w| w[0].max() > w[1].min()) {
            return Err("the pieces are not in order".to_owned());
        }
        // (one more or less at each end, by the zero)
        if (met.to_f64().floor() + 1.0 - pieces.len() as f64).abs() > 2.0 {
            return Err(format!("{} pieces, not {:e}", pieces.len(), met.to_f64()));
        }
    }
    let step = pieces.len().div_ceil(MANY_PIECES).max(1);
    for (i, e) in pieces.iter().enumerate().step_by(step) {
        let (x, y) = (exact(e.min())?, exact(e.max())?);
        let inner = i > 1 && i + 2 < pieces.len();
        if many && inner && (&(&y - &x) - &length).abs() > slack.scale(2) {
            return Err(format!("{e:?} is not a whole copy of {b:?}"));
        }
        if x < &a0 - &slack || y > &a1 + &slack {
            return Err(format!("{e:?} is not in {a:?}"));
        }
        if !circle && copy(&(&y - &slack))? - &length > &x + &slack {
            return Err(format!("{e:?} is in no copy of {b:?}"));
        }
        got = got + (&y - &x);
        ends.push((x, y));
    }
    ends.sort();
    if ends.windows(2).any(|w| w[0].1 > &w[1].0 + &slack) {
        return Err(format!("{pieces:?} hold a part twice"));
    }
    let mut want = Rat::zero();
    if circle {
        if pieces.is_empty() {
            return Err(format!("{b:?} is the circle, and meets {a:?}"));
        }
        want = &a1 - &a0;
    } else {
        // the first copy that ends in `a` or past it
        let mut end = copy(&(&a0 + &slack))?;
        if pieces.is_empty() && &end - &length <= &a1 - &slack {
            return Err(format!("{b:?} has a copy that meets {a:?}"));
        }
        if many {
            return Ok(());
        }
        while &end - &length < a1 {
            let from = (&end - &length).max(a0.clone());
            want = want + (end.clone().min(a1.clone()) - from);
            end = end + &turn;
        }
    }
    if (&got - &want).abs() <= slack.scale(3) {
        Ok(())
    } else {
        Err(format!(
            "{:e} in common, not {:e}",
            got.to_f64(),
            want.to_f64()
        ))
    }
}

/// An interval in the gap that one just short of a turn leaves, far out, meets nothing: neither the
/// check nor scx gives it back, at both seam modes and both signs of the period.
#[test]
fn a_gap_far_out_is_no_part_of_the_circle() {
    let h = 1.0 / (1_u64 << 20) as f64;
    for scale in [1.0, 1.0 / 1024.0] {
        let out = 4_294_967_296.0;
        let (a, b) = (
            [0.25 * h * scale, 0.5 * h * scale],
            [(out + h) * scale, (out + 1.0) * scale],
        );
        let ext = |e: [f64; 2]| scx_num::extent1d::Extent1d::new(e[0], e[1]).unwrap();
        for period in [scale, -scale] {
            assert!(common_pieces(&a, &b, period, &[ext(a)]).is_err());
            assert_eq!(common_pieces(&a, &b, period, &[]), Ok(()));
            for at in [
                scx_num::extent1d::AtSeam::Join,
                scx_num::extent1d::AtSeam::Split,
            ] {
                let got = ext(a).intersect_periodic(&ext(b), period, at).unwrap();
                assert!(got.is_empty(), "{got:?}");
            }
        }
    }
}

/// How far a rounded angle may be from the true one: a few units of `π`'s last place.
const ANGLE_SLACK: f64 = 1e-14;
/// The true angle between `a` and `b`, from their directions, whatever their lengths: `None`
/// where one has none.
fn true_angle(a: V, b: V) -> Option<f64> {
    let (u, w) = (dir3(a)?, dir3(b)?);
    Some(scx_num::fmath::atan2(len3(cross3(u, w)), dot3(u, w)))
}
/// One of the lengths is in the band where the rounded zero test may fall either way.
fn near_no_lengths(vs: &[V]) -> bool {
    vs.iter().any(|v| finite(v) && near_no_length(len3(*v)))
}
type AngleR = scx_num::Result<f64>;
/// `r` against the true angle `t`, `turn` apart being the same answer.
fn angle_close(r: &AngleR, t: Option<f64>, slack: f64, turn: f64) -> Result<(), String> {
    match (r, t) {
        (Err(scx_num::NumError::InvalidInput { .. }), None) => Ok(()),
        (Ok(x), Some(t)) => {
            let off = (x - t).abs();
            if off <= slack || (turn - off).abs() <= slack {
                Ok(())
            } else {
                Err(format!("the angle {x:e} is not the true {t:e}"))
            }
        }
        _ => Err(format!("the true angle is {t:?}, not {r:?}")),
    }
}
/// `Vec3::angle_between`, and the plane's, where the pin's squares or products leave the range
/// or a component is not finite: it answers 0, π/2 or NaN. The check: the angle of the two
/// directions, and an error exactly where one has none.
/// `bug:angle-of-extreme-vector`.
pub fn v3_angle_between() -> PinDefect<(V, V), AngleR> {
    PinDefect {
        reason: "the pin's products of an extreme vector leave the range",
        applies: Applies::Disagreeing,
        check: |&(a, b), r| {
            if near_no_lengths(&[a, b]) {
                return Ok(());
            }
            angle_close(r, true_angle(a, b), ANGLE_SLACK, f64::INFINITY)
        },
    }
}
const fn flat(a: [f64; 2]) -> V {
    [a[0], a[1], 0.0]
}
/// [`v3_angle_between`] in the plane. `bug:angle-of-extreme-vector`.
pub fn v2_angle_between() -> PinDefect<([f64; 2], [f64; 2]), AngleR> {
    PinDefect {
        reason: "the pin's products of an extreme vector leave the range",
        applies: Applies::Disagreeing,
        check: |&(a, b), r| (v3_angle_between().check)(&(flat(a), flat(b)), r),
    }
}
/// `Vec2::ccw_angle_between` as [`v2_angle_between`], in `[0, 2π)`: a clockwise turn whose cross
/// product is within the scaled zero is 0 or π, here and in the pin.
/// `bug:angle-of-extreme-vector`.
pub fn v2_ccw_angle_between() -> PinDefect<([f64; 2], [f64; 2]), AngleR> {
    PinDefect {
        reason: "the pin's products of an extreme vector leave the range",
        applies: Applies::Disagreeing,
        check: |&(a, b), r| {
            let (a, b) = (flat(a), flat(b));
            if near_no_lengths(&[a, b]) {
                return Ok(());
            }
            let t = true_angle(a, b).map(|t| {
                let (u, w) = (direction(a), direction(b));
                let sine = u[0] * w[1] - u[1] * w[0];
                let zero = 3.0 * NO_LENGTH * (1.0 + biggest(&a).max(biggest(&b)));
                let small = len3(a) * sine.abs() * len3(b) <= zero;
                let snapped = r.as_ref().ok().filter(|&&x| x == 0.0 || x == PI);
                if sine >= 0.0 {
                    t
                } else if let Some(&x) = snapped
                    && small
                {
                    x
                } else {
                    2.0 * PI - t
                }
            });
            angle_close(r, t, ANGLE_SLACK, 2.0 * PI)
        },
    }
}
/// The part of `s` across the unit vector `u`, over `s`'s length.
fn across(u: V, s: V) -> V {
    let d = direction(s);
    cross3(cross3(u, d), u)
}
/// The true turn about `n` from `s` to `e`, and the slack of its rounding: 0 where one of them runs
/// along `n`, as the pin's rule is. `None` where that is not told, or there is no turn.
fn true_turn(n: V, s: V, e: V) -> Option<(f64, f64)> {
    if !(finite(&n) && finite(&s) && finite(&e)) {
        return None;
    }
    let ln = len3(n);
    if ln == 0.0 || len3(s) == 0.0 || len3(e) == 0.0 {
        return Some((0.0, 0.0));
    }
    let u = direction(n);
    let (p, q) = (across(u, s), across(u, e));
    let (lp, lq) = (len3(p), len3(q));
    // |n|² |s| sin, in an order that leaves the range only where it is large
    let sizes = [ln * lp * len3(s) * ln, ln * lq * len3(e) * ln];
    if sizes.iter().any(|x| (x - 1e-11).abs() <= 1e-13) {
        return None;
    }
    if sizes.iter().any(|x| *x < 1e-11) {
        return Some((0.0, 0.0));
    }
    let turn = scx_num::fmath::atan2(dot3(cross3(p, q), u), dot3(p, q));
    Some((turn, ANGLE_SLACK * (1.0 + 1.0 / lp + 1.0 / lq)))
}
/// `Vec3::ccw_angle_between(start, end)` about an axis, as [`v3_angle_between`]. The check: the
/// signed turn between the parts across the axis; an error exactly for a vector not finite.
/// `bug:angle-of-extreme-vector`.
pub fn v3_ccw_angle_between() -> PinDefect<(V, V, V), AngleR> {
    PinDefect {
        reason: "the pin's products of an extreme vector leave the range",
        applies: Applies::Disagreeing,
        check: |&(n, s, e), r| match r {
            Err(scx_num::NumError::InvalidInput { .. })
                if !(finite(&n) && finite(&s) && finite(&e)) =>
            {
                Ok(())
            }
            _ if !(finite(&n) && finite(&s) && finite(&e)) => Err(format!("no turn, not {r:?}")),
            _ => match true_turn(n, s, e) {
                Some((t, slack)) => angle_close(r, Some(t), slack, 2.0 * PI),
                None => Ok(()),
            },
        },
    }
}
/// `Vec3::square_turn(normal, line)`: the turn about the vector from `normal` to its cross product
/// with `line`, taken to a half turn, as [`v3_ccw_angle_between`]. `bug:angle-of-extreme-vector`.
pub fn v3_square_turn() -> PinDefect<(V, V, V), AngleR> {
    PinDefect {
        reason: "the pin's products of an extreme vector leave the range",
        applies: Applies::Disagreeing,
        check: |&(n, a, l), r| {
            let all = finite(&n) && finite(&a) && finite(&l);
            if !all || biggest(&n) == 0.0 || biggest(&a) == 0.0 || biggest(&l) == 0.0 {
                return angle_close(r, None, 0.0, 0.0);
            }
            let u = direction(n);
            let target = cross3(u, direction(l));
            let sines = [len3(across(u, a)), len3(target)];
            if let Err(scx_num::NumError::InvalidInput { .. }) = r {
                let along = sines.iter().any(|s| s * len3(n) <= 2e-11);
                return if along {
                    Ok(())
                } else {
                    Err(format!("the turn is told, not {r:?}"))
                };
            }
            let (p, q) = (across(u, a), across(u, target));
            let turn = scx_num::fmath::atan2(dot3(cross3(p, q), u), dot3(p, q));
            let slack = ANGLE_SLACK * (1.0 + sines.iter().map(|s| 1.0 / s).sum::<f64>());
            angle_close(r, Some(turn), slack, PI)
        },
    }
}
/// Whether an angle test's answer `got` is right: `off` is the true distance from what it asks
/// for, `None` where a vector has no direction, and `max` its limit in radians.
fn angle_test(what: &str, got: bool, off: Option<f64>, max: f64) -> Result<(), String> {
    let want = off.is_some_and(|off| off < max);
    if got == want || off.is_some_and(|off| (off - max).abs() <= 2.0 * ANGLE_SLACK) {
        Ok(())
    } else {
        Err(format!(
            "{what}: {got}, but {off:?} from it with the limit {max:e}"
        ))
    }
}
/// How far two vectors are from one line, and from square.
fn off_line(a: V, b: V) -> Option<f64> {
    true_angle(a, b).map(|t| t.min(PI - t))
}
fn off_square(a: V, b: V) -> Option<f64> {
    true_angle(a, b).map(|t| (t - PI / 2.0).abs())
}
/// `Vec3::is_parallel_to`, as [`v3_angle_between`]. `bug:angle-of-extreme-vector`.
pub fn v3_is_parallel_to() -> PinDefect<(V, V, f64), bool> {
    PinDefect {
        reason: "the pin's products of an extreme vector leave the range",
        applies: Applies::Disagreeing,
        check: |&(a, b, t), &r| {
            if near_no_lengths(&[a, b]) {
                return Ok(());
            }
            angle_test("parallel", r, off_line(a, b), t.to_radians())
        },
    }
}
/// `Vec3::is_perpendicular_to`, as [`v3_angle_between`]. `bug:angle-of-extreme-vector`.
pub fn v3_is_perpendicular_to() -> PinDefect<(V, V, f64), bool> {
    PinDefect {
        reason: "the pin's products of an extreme vector leave the range",
        applies: Applies::Disagreeing,
        check: |&(a, b, t), &r| {
            if near_no_lengths(&[a, b]) {
                return Ok(());
            }
            angle_test("square", r, off_square(a, b), t.to_radians())
        },
    }
}
/// `Vec3::alignment` (0 neither, 1 the same way, 2 opposite), as [`v3_angle_between`].
/// `bug:angle-of-extreme-vector`.
pub fn v3_alignment() -> PinDefect<(V, V, f64), u32> {
    PinDefect {
        reason: "the pin's products of an extreme vector leave the range",
        applies: Applies::Disagreeing,
        check: |&(a, b, t), &r| {
            if near_no_lengths(&[a, b]) {
                return Ok(());
            }
            angle_test("aligned", r != 0, off_line(a, b), t.to_radians())?;
            let opposite = true_angle(a, b).is_some_and(|t| t > PI / 2.0);
            if r == 0 || (r == 2) == opposite || off_square(a, b).is_some_and(|x| x <= ANGLE_SLACK)
            {
                Ok(())
            } else {
                Err(format!("sense {r}, opposite: {opposite}"))
            }
        },
    }
}
/// `tol::are_parallel` and `are_perpendicular`, as [`v3_angle_between`].
/// `bug:angle-of-extreme-vector`.
pub fn are_parallel_perpendicular() -> PinDefect<(V, V, Option<f64>), (bool, bool)> {
    PinDefect {
        reason: "the pin's products of an extreme vector leave the range",
        applies: Applies::Disagreeing,
        check: |&(a, b, t), &(parallel, square)| {
            if near_no_lengths(&[a, b]) {
                return Ok(());
            }
            let t = t.unwrap_or(scx_num::consts::PARALLEL_ANGLE_RAD);
            angle_test("parallel", parallel, off_line(a, b), t)?;
            angle_test("square", square, off_square(a, b), t)
        },
    }
}
/// `Vec3::is_inside_sector(bound1, binormal1, bound2)`, as [`v3_ccw_angle_between`]: false for a
/// vector not finite, else whether the turn from `bound1` to the vector is within the sector's.
/// `bug:angle-of-extreme-vector`.
pub fn v3_is_inside_sector() -> PinDefect<(V, V, V, V), bool> {
    PinDefect {
        reason: "the pin's products of an extreme vector leave the range",
        applies: Applies::Disagreeing,
        check: |&(v, b1, bn, b2), &r| {
            if ![v, b1, bn, b2].iter().all(|x| finite(x)) {
                return if r {
                    Err("a vector not finite is in no sector".to_owned())
                } else {
                    Ok(())
                };
            }
            let up = [0.0, 0.0, 1.0];
            let n = if biggest(&b1) == 0.0 || biggest(&bn) == 0.0 {
                up
            } else {
                let c = cross3(direction(b1), direction(bn));
                let l = len3(b1) * len3(c) * len3(bn);
                if near_no_length(l) {
                    return Ok(());
                }
                if l < NO_LENGTH { up } else { direction(c) }
            };
            let (Some((sector, s1)), Some((turn, s2))) =
                (true_turn(n, b1, b2), true_turn(n, b1, v))
            else {
                return Ok(());
            };
            let slack = 2e-12 + s1 + s2;
            let near = |x: f64, to: f64| (x - to).abs() <= slack;
            // at a boundary the rounding decides, and between no sector and a whole turn
            if near(turn, 0.0)
                || near(sector, 0.0)
                || near(turn, sector)
                || near((turn - sector).abs(), 2.0 * PI)
            {
                return Ok(());
            }
            let up = |x: f64| if x < 0.0 { x + 2.0 * PI } else { x };
            if near(turn.abs(), PI) && near(sector.abs(), PI) {
                return Ok(());
            }
            let want = up(turn) < up(sector);
            if r == want {
                Ok(())
            } else {
                Err(format!("turn {turn:e} in {sector:e}: {r}"))
            }
        },
    }
}

/// The parameters where the line `p + t d` is in the box `a` with each face moved out by `by` of
/// it (in for a negative one), exactly. `None` where it misses.
fn exact_clip(a: &[f64; 6], p: &V, d: &V, by: [f64; 3]) -> Result<Option<(Rat, Rat)>, String> {
    let mut at: Option<(Rat, Rat)> = None;
    for i in 0..3 {
        let (p, d, by) = (exact(p[i])?, exact(d[i])?, exact(by[i])?);
        let (lo, hi) = (&exact(a[i])? - &by, &exact(a[i + 3])? + &by);
        if lo > hi {
            return Ok(None);
        }
        if d == Rat::zero() {
            if p < lo || p > hi {
                return Ok(None);
            }
            continue;
        }
        let cut = |end: &Rat| {
            (end - &p)
                .checked_div(&d)
                .ok_or_else(|| "no direction".to_owned())
        };
        let (x, y) = (cut(&lo)?, cut(&hi)?);
        let (x, y) = if x <= y { (x, y) } else { (y, x) };
        at = Some(match at {
            None => (x, y),
            Some((s, e)) => (if x > s { x } else { s }, if y < e { y } else { e }),
        });
    }
    Ok(at.filter(|(s, e)| s <= e))
}
/// What a clip's faces may be off by: the zero at the box's own size, and the rounding of the
/// line's coordinates.
fn clip_slack(a: &[f64; 6], p: &V) -> [f64; 3] {
    [0, 1, 2].map(|i| {
        let side = a[i].abs().max(a[i + 3].abs());
        3.0 * NO_LENGTH * (1.0 + side) + 16.0 * GU_U * (p[i].abs() + side)
    })
}
/// A line's clip by a box, `(count, parameters)`, against the exact one: a hit only of the box
/// grown by [`clip_slack`], a miss only of the box shrunk by it, a passage's ends between the
/// two, a touch only where the shrunk box is passed in a point; an error only for an undefined
/// line or a parameter past the range.
fn clip_close(a: &[f64; 6], p: &V, d: &V, got: Option<(u32, &[f64])>) -> Result<(), String> {
    if !finite(p) || !finite(d) || len3(*d) < NO_LENGTH || near_no_length(len3(*d)) {
        return if got.is_none() || near_no_length(len3(*d)) {
            Ok(())
        } else {
            Err(format!("an undefined line is refused, not {got:?}"))
        };
    }
    let by = clip_slack(a, p);
    let (wide, tight) = (
        exact_clip(a, p, d, by)?,
        exact_clip(a, p, d, by.map(|x| -x))?,
    );
    let within = |t: f64| -> Result<bool, String> {
        let t = exact(t)?;
        Ok(wide.as_ref().is_some_and(|(s, e)| *s <= t && t <= *e))
    };
    let Some((count, at)) = got else {
        let far = exact(0.999 * f64::MAX)?;
        let past = |c: &Option<(Rat, Rat)>| {
            c.as_ref()
                .is_some_and(|(s, e)| s.abs() > far || e.abs() > far)
        };
        return if past(&wide) {
            Ok(())
        } else {
            Err("a clip in range is not refused".to_owned())
        };
    };
    let ok = match (count, at) {
        (0, _) => tight.is_none(),
        (1, ts) => {
            let long = tight
                .as_ref()
                .is_some_and(|(s, e)| exact(NO_LENGTH / biggest(d)).is_ok_and(|zero| e - s > zero));
            let on = ts.first().map_or(Ok(true), |&t| within(t))?;
            wide.is_some() && !long && on
        }
        (_, &[enter, exit]) => {
            let (s, e) = (exact(enter)?, exact(exit)?);
            let holds = tight.as_ref().is_none_or(|(x, y)| s <= *x && *y <= e);
            within(enter)? && within(exit)? && holds
        }
        _ => wide.is_some(),
    };
    if ok {
        Ok(())
    } else {
        Err(format!("{count} at {at:?}: the exact clip differs"))
    }
}
/// `Extent3d::intersect_line`. The pin clips an undefined line (`bug:non-finite-input-answered`),
/// and tests a parallel line and a graze in the direction's units with the longest coordinate's
/// zero: it misses boxes that the line meets, and meets some that it passes.
/// `bug:line-clip-in-direction-units`.
pub fn e3_intersect_line()
-> PinDefect<([f64; 6], V, V), Option<scx_num::Result<scx_num::extent3d::LineHit>>> {
    use scx_num::extent3d::LineHit;
    PinDefect {
        reason: "the pin clips an undefined line, and measures a graze in the direction's units",
        applies: Applies::Disagreeing,
        check: |(a, p, d), r| match r {
            None => Ok(()),
            Some(Err(_)) => clip_close(a, p, d, None),
            Some(Ok(LineHit::Miss)) => clip_close(a, p, d, Some((0, &[]))),
            Some(Ok(LineHit::Touch { t })) => clip_close(a, p, d, Some((1, &[*t]))),
            Some(Ok(LineHit::Through { enter, exit })) => {
                clip_close(a, p, d, Some((2, &[*enter, *exit])))
            }
        },
    }
}

/// The count of [`e3_intersect_line`]. `bug:line-clip-in-direction-units`.
pub fn e3_line_hit_count() -> PinDefect<([f64; 6], V, V), Option<scx_num::Result<u32>>> {
    PinDefect {
        reason: "the pin clips an undefined line, and measures a graze in the direction's units",
        applies: Applies::Disagreeing,
        check: |(a, p, d), r| match r {
            None => Ok(()),
            Some(r) => clip_close(a, p, d, r.as_ref().ok().map(|&n| (n, [].as_slice()))),
        },
    }
}

/// A box, a point, a direction and a tolerance.
type BoxLineTol = ([f64; 6], V, V, f64);
/// `Extent3d::contains_line_seg` and `meets_ray`. The pin's ray against the padded box rounds its
/// crossings to nearest, so that a ray through the box is told to miss it, and its subtraction of
/// opposite coordinates overflows. The check: true for a ray that meets the box itself, false for
/// one that misses the box grown by twice the padding, unless a distance to the box or
/// its place on the ray leaves the range. `bug:line-clip-in-direction-units`.
pub fn e3_line_tol() -> PinDefect<BoxLineTol, Option<(bool, bool)>> {
    PinDefect {
        reason: "the pin's ray test rounds to nearest and overflows",
        applies: Applies::Disagreeing,
        check: |(a, p, d, tol), r| {
            let Some((held, met)) = *r else { return Ok(()) };
            let on = |q: &V| (0..3).all(|i| q[i] >= a[i] - tol && q[i] <= a[i + 3] + tol);
            if held != (on(p) || on(d)) {
                return Err(format!("an end of the segment is in the box: {held}"));
            }
            if !finite(p) || !finite(d) {
                return if met {
                    Ok(())
                } else {
                    Err("not told is met".to_owned())
                };
            }
            // (a line of no direction is a point: it meets the box or not by its slabs)
            if biggest(d) == 0.0 {
                return Ok(());
            }
            let diagonal = len3([a[3] - a[0], a[4] - a[1], a[5] - a[2]]);
            let grown = if tol.is_finite() { 10.0 * tol } else { 0.0 };
            let pad = 2.0 * (diagonal * 1e-6).max(grown).max(1e-4);
            let ahead = |by: [f64; 3]| -> Result<bool, String> {
                Ok(exact_clip(a, p, d, by)?.is_some_and(|(_, e)| e >= Rat::zero()))
            };
            if !met && ahead([0.0; 3])? {
                return Err("the ray meets the box".to_owned());
            }
            let by =
                [0, 1, 2].map(|i| pad + 16.0 * GU_U * (p[i].abs() + a[i].abs() + a[i + 3].abs()));
            let told = (0..3).all(|i| {
                let reach = (p[i].abs() + a[i].abs().max(a[i + 3].abs()) + pad).next_up();
                reach.is_finite() && (d[i] == 0.0 || (reach / d[i]).is_finite())
            });
            if met && told && finite(&by) && !ahead(by)? {
                return Err("the ray misses the padded box".to_owned());
            }
            Ok(())
        },
    }
}
