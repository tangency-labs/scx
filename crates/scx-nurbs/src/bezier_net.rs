// Written for solidcorex. Apache-2.0.
//! Bezier spans with certified error bounds: the homogeneous points `(w P, w)` of a B-spline's
//! spans, read off by blossoming ([`spans`]: each Bezier point is the blossom
//! `f(a^(p - k), b^k)` of the span `[a, b]`, by de Boor's levels), and the nets of one or two
//! parameters they make, halved and split by de Casteljau's levels ([`halved`],
//! [`split_at`]). Every coefficient carries its own bound of its distance from the exact one
//! ([`Hb`]): a step at a knot is exact, and a step is taken from its nearer end, so a tiny
//! weight's coefficient keeps a tiny error beside a large one.
//!
//! The curve certificates of `scx-curve` and the patches of `scx-nurbs-surface`
//! (`scx_nurbs_surface::bezier`, with the inversion and the certificates of `scx-surface` on
//! them) read the same spans.

//!
//! Every function takes any input without a panic, and reserves no more than the net it is
//! given needs. A call whose sizes, knots or parameters do not fit each other gets no points
//! ([`spans`], [`blossoms`], [`blossom_in_place`], [`halved`], [`halved_by`], [`split_at`]) or
//! points that are not numbers ([`lerp`]), never a bound. What is the caller's to see to is that a
//! bound handed in ([`Hb`]) is one.

use core::cmp::Ordering;

/// A homogeneous point `(w x, w y, w z, w)`.
pub type H = [f64; 4];

/// A homogeneous point as computed, with a bound of each coordinate's error.
pub type Hb = (H, H);

/// `x (1 + 4 eps)` and a little more: an error bound rounded up, underflow included.
pub fn up(x: f64) -> f64 {
    x * (1.0 + 4.0 * f64::EPSILON) + 4.0 * f64::MIN_POSITIVE
}

fn knot(t: &[f64], i: usize) -> f64 {
    t.get(i).copied().unwrap_or(f64::NAN)
}

/// The coordinate `k` of a homogeneous point.
pub fn at(h: &H, k: usize) -> f64 {
    h.get(k).copied().unwrap_or(f64::NAN)
}

/// How far a fraction computed below the least normal number, nought included, can be from its
/// own value, which is then no more than that number and its rounding.
pub const SMALL_SHARE: f64 = 2.0 * f64::MIN_POSITIVE;

/// The blossom step at `x` between the knots `tj < tk`: `(1 - s) a + s b` with
/// `s = (x - tj) / (tk - tj)`, and its error.
///
/// It is computed from the nearer end, `a + s (b - a)` or `b + r (a - b)` with
/// `r = (tk - x) / (tk - tj)` taken from the knots itself, so the small fraction carries its
/// own `3 eps` relative error and the result stays accurate where it is tiny beside a large
/// end (a tiny weight beside a clustered knot). The error is the inputs' errors mixed as the
/// values are (`r e_a + s e_b`, with `8 eps` to spare for the rounding of `r` and `s`) and
/// the rounding of the fraction, the difference, the product and the sum, under
/// `5 eps t |b - a| + eps |out|` for the fraction `t` used, taken as
/// `6 eps (t |b - a| + |out|)`; rounded up. `x` lies in `[tj, tk]`, so `r` and `s` are in
/// `[0, 1]`.
///
/// Those relative errors are of normal numbers (t2 1264T). Knots further apart than the
/// largest number are read halved, which leaves the fractions as they are. A fraction below
/// the least normal number, or gone to nought, for an `x` between the knots is within
/// [`SMALL_SHARE`] of its own value, and what that much of the step and of the inputs' errors
/// comes to is added: nothing beside like ends, and past a tiny weight beside a huge one, so
/// that such a cut certifies nothing.
///
/// Outside its premise (`tj < tk` and `x` between them) the point and its error are NaN.
pub fn lerp(a: &Hb, b: &Hb, x: f64, tj: f64, tk: f64) -> Hb {
    if tj < tk && tj <= x && x <= tk {
        step(a, b, x, tj, tk)
    } else {
        ([f64::NAN; 4], [f64::NAN; 4])
    }
}

/// [`lerp`] where its premise holds.
fn step(a: &Hb, b: &Hb, x: f64, tj: f64, tk: f64) -> Hb {
    let shares = |x: f64, tj: f64, tk: f64| ((x - tj) / (tk - tj), (tk - x) / (tk - tj));
    let (s, r) = if (tk - tj).is_finite() {
        shares(x, tj, tk)
    } else {
        shares(0.5 * x, 0.5 * tj, 0.5 * tk)
    };
    let small = tj < x && x < tk && s.min(r) < f64::MIN_POSITIVE;
    let mut out = ([0.0; 4], [0.0; 4]);
    for k in 0..4 {
        let (va, vb) = (at(&a.0, k), at(&b.0, k));
        let (v, t) = if s <= r {
            (va + s * (vb - va), s)
        } else {
            (vb + r * (va - vb), r)
        };
        let mixed = r * at(&a.1, k) + s * at(&b.1, k);
        let mut e = mixed * (1.0 + 8.0 * f64::EPSILON)
            + 6.0 * f64::EPSILON * (t * (vb - va).abs() + v.abs());
        if small {
            e += SMALL_SHARE * ((vb - va).abs() + at(&a.1, k) + at(&b.1, k));
        }
        if let (Some(slot), Some(err)) = (out.0.get_mut(k), out.1.get_mut(k)) {
            *slot = v;
            *err = up(e);
        }
    }
    out
}

/// The midpoint `(a + b) / 2` and its error: the mean of the errors and one rounding of
/// the sum (the halving is exact), as `eps |m|`, rounded up.
pub fn mid(a: &Hb, b: &Hb) -> Hb {
    let mut out = ([0.0; 4], [0.0; 4]);
    for k in 0..4 {
        let m = 0.5 * (at(&a.0, k) + at(&b.0, k));
        let e = 0.5 * (at(&a.1, k) + at(&b.1, k)) + f64::EPSILON * m.abs();
        if let (Some(slot), Some(err)) = (out.0.get_mut(k), out.1.get_mut(k)) {
            *slot = m;
            *err = up(e);
        }
    }
    out
}

/// The Bezier points of each span of the B-spline of degree `p` on knots `t` with points
/// `c`: `(a, b, points)` for every span `[a, b]` of positive length, in order. None where `c`
/// has no `p + 1` points, or the knots do not reach the last span or go down somewhere.
pub fn spans(t: &[f64], p: usize, c: &[Hb]) -> Vec<(f64, f64, Vec<Hb>)> {
    let mut out = Vec::new();
    // The knots read: up to `t[n - 1 + p]`, and the last span's end.
    if p >= c.len() || !t.get(..c.len() + p.max(1)).is_some_and(rising) {
        return out;
    }
    // De Boor's levels, one buffer for every blossom.
    let mut d: Vec<Hb> = Vec::with_capacity(p + 1);
    for s in p..c.len() {
        let (a, b) = (knot(t, s), knot(t, s + 1));
        if a.partial_cmp(&b) != Some(Ordering::Less) {
            continue;
        }
        let Some(window) = c.get(s - p..=s) else {
            continue;
        };
        let mut points = window.to_vec();
        blossomed(t, p, &mut points, s, (a, b), &mut d);
        out.push((a, b, points));
    }
    out
}

/// The Bezier points over `[a, b]` of the span `s` (`t[s] <= a < b <= t[s + 1]`) of the
/// B-spline of degree `p` on knots `t`, its points `window` (`c[s - p..=s]`): the blossoms
/// `f(a^(p - k), b^k)`, by de Boor's levels, sharing those at `a`. Each step is [`lerp`]'s, its
/// fraction's rounding counted, so the points are those of the exact polynomial over the
/// exact `[a, b]`, each within its bound. `d` is room for the levels, its content of no
/// matter.
///
/// `s` is an index into `t` alone: a derivative's window of `p + 1` points sits on the knots of
/// the curve it comes from at `s = p + 1`. No points where the window is not `p + 1` of them,
/// `s` is under `p`, `t` ends before `t[s + p]` or goes down from `t[s - p]` to there, or
/// `[a, b]` is not in the span.
pub fn blossoms(
    t: &[f64],
    p: usize,
    window: &[Hb],
    s: usize,
    (a, b): (f64, f64),
    d: &mut Vec<Hb>,
) -> Vec<Hb> {
    let mut points = window.to_vec();
    match blossom_in_place(t, p, &mut points, s, (a, b), d) {
        Some(()) => points,
        None => Vec::new(),
    }
}

/// [`blossoms`] written over the window they are made of: `points` holds the window's `p + 1`
/// points and then the Bezier points, bit for bit the same. So the lines of a net are blossomed
/// in one list. `None` where [`blossoms`] has no points, and `points` is then left as it was.
#[must_use = "the points are still the window's where there are no blossoms"]
pub fn blossom_in_place(
    t: &[f64],
    p: usize,
    points: &mut [Hb],
    s: usize,
    (a, b): (f64, f64),
    d: &mut Vec<Hb>,
) -> Option<()> {
    if points.len().checked_sub(1)? != p {
        return None;
    }
    let read = t.get(s.checked_sub(p)?..=s.checked_add(p.max(1))?)?;
    let (from, to) = (*t.get(s)?, *t.get(s + 1)?);
    if !(rising(read) && from <= a && a < b && b <= to) {
        return None;
    }
    blossomed(t, p, points, s, (a, b), d);
    Some(())
}

/// Whether no knot is below the one before it, or not a number.
fn rising(t: &[f64]) -> bool {
    t.windows(2).all(|w| matches!(w, [a, b] if a <= b))
}

/// [`blossom_in_place`] of a window, span and `[a, b]` that fit.
fn blossomed(
    t: &[f64],
    p: usize,
    points: &mut [Hb],
    s: usize,
    (a, b): (f64, f64),
    d: &mut Vec<Hb>,
) {
    // Level r combines adjacent entries from left to right, writing over the left one.
    // Its live row starts at knot index s - p + r instead of keeping the dead prefix.
    let level = |row: &mut [Hb], r: usize, x: f64| {
        for i in 0..=p - r {
            let j = s - p + r + i;
            let (tj, tk) = (knot(t, j), knot(t, j + p + 1 - r));
            // At a knot keep the point itself, including its error.
            if x == tj || tk <= tj {
                continue;
            }
            let Some(&right) = row.get(i + 1) else {
                continue;
            };
            if let Some(left) = row.get_mut(i) {
                *left = if x == tk {
                    right
                } else {
                    step(left, &right, x, tj, tk)
                };
            }
        }
    };
    // After r levels at a, finish point p - r with the remaining levels at b in d.
    // One more level at a frees its slot and serves every point still to its left.
    let mut live = points;
    for r in 0..p {
        d.clear();
        d.extend_from_slice(live);
        for k in r + 1..=p {
            level(d, k, b);
        }
        level(live, r + 1, a);
        let Some((slot, rest)) = live.split_last_mut() else {
            break;
        };
        *slot = d.first().copied().unwrap_or(([f64::NAN; 4], [f64::NAN; 4]));
        live = rest;
    }
}

/// A net of degrees `(du, dv)`, `(du + 1) x (dv + 1)` points, row `i` along `u`, halved in `u`
/// (`along_u`) or in `v`. Both parts are empty where the net has another number of points.
pub fn halved(net: &[Hb], degrees: (usize, usize), along_u: bool) -> (Vec<Hb>, Vec<Hb>) {
    halved_by(net, degrees, along_u, mid)
}

/// A net split in `u` (`along_u`) or in `v`, `step` making each level's points. Both parts are
/// empty as [`halved`]'s.
pub fn halved_by(
    net: &[Hb],
    degrees: (usize, usize),
    along_u: bool,
    step: impl Fn(&Hb, &Hb) -> Hb,
) -> (Vec<Hb>, Vec<Hb>) {
    if !whole(net, degrees) {
        return (Vec::new(), Vec::new());
    }
    if degrees == (3, 3)
        && let Ok(net) = <&[Hb; 16]>::try_from(net)
    {
        return halved_bicubic(net, along_u, step);
    }
    split_net(net, degrees, along_u, step)
}

/// Whether `net` holds the `(du + 1) x (dv + 1)` points of its degrees.
fn whole(net: &[Hb], (du, dv): (usize, usize)) -> bool {
    let sides = du.checked_add(1).zip(dv.checked_add(1));
    sides.and_then(|(u, v)| u.checked_mul(v)) == Some(net.len())
}

/// [`halved_by`] of a bicubic net: each line's de Casteljau levels written out, the same
/// points as [`split_net`] makes, so the same parts bit for bit
/// (row SD157: the patches a NURBS inversion halves are bicubic, and the general levels'
/// buffer and lookups were most of a halving's work).
fn halved_bicubic(
    net: &[Hb; 16],
    along_u: bool,
    step: impl Fn(&Hb, &Hb) -> Hb,
) -> (Vec<Hb>, Vec<Hb>) {
    let (mut lower, mut upper) = (*net, *net);
    let put = |part: &mut [Hb; 16], k: usize, x: Hb| {
        if let Some(slot) = part.get_mut(k) {
            *slot = x;
        }
    };
    for line in 0..4 {
        let idx = |t: usize| if along_u { t * 4 + line } else { line * 4 + t };
        let p = |t: usize| {
            net.get(idx(t))
                .copied()
                .unwrap_or(([f64::NAN; 4], [f64::NAN; 4]))
        };
        let (p0, p1, p2, p3) = (p(0), p(1), p(2), p(3));
        let (a, b, c) = (step(&p0, &p1), step(&p1, &p2), step(&p2, &p3));
        let (d, e) = (step(&a, &b), step(&b, &c));
        let f = step(&d, &e);
        for (k, x) in [(0, p0), (1, a), (2, d), (3, f)] {
            put(&mut lower, idx(k), x);
        }
        for (k, x) in [(3, p3), (2, c), (1, e), (0, f)] {
            put(&mut upper, idx(k), x);
        }
    }
    (lower.to_vec(), upper.to_vec())
}

/// A net of degrees `(du, dv)` over `lo..hi` in `u` (`along_u`) or in `v`, split there at the
/// parameter `t` between them: each part's net is the surface over the exact `lo..t` and
/// `t..hi`, its error included. The step takes its fraction from the parameters ([`lerp`]),
/// so the fraction's rounding is charged; a fraction rounded before it is not, where the
/// step is taken from the far end (row PF8274). Both parts are empty as [`halved`]'s, and where
/// `t` is not between `lo < hi`.
pub fn split_at(
    net: &[Hb],
    degrees: (usize, usize),
    along_u: bool,
    t: f64,
    (lo, hi): (f64, f64),
) -> (Vec<Hb>, Vec<Hb>) {
    if !(whole(net, degrees) && lo < hi && lo <= t && t <= hi) {
        return (Vec::new(), Vec::new());
    }
    split_net(net, degrees, along_u, |a, b| step(a, b, t, lo, hi))
}

/// A net of degrees `(du, dv)` split in `u` (`along_u`) or in `v`, each line by de
/// Casteljau's levels, each level's points made by `step` from the level before. The levels
/// are made in place in one buffer for every line (row SD157: a vector per level and per
/// line was a tenth of a NURBS inversion's work); the parts are the first and the last point
/// of each level, the same points as a level made whole. The net is [`whole`].
fn split_net(
    net: &[Hb],
    (du, dv): (usize, usize),
    along_u: bool,
    step: impl Fn(&Hb, &Hb) -> Hb,
) -> (Vec<Hb>, Vec<Hb>) {
    let (mut lower, mut upper) = (net.to_vec(), net.to_vec());
    let (lines, len) = if along_u {
        (dv + 1, du + 1)
    } else {
        (du + 1, dv + 1)
    };
    let mut level: Vec<Hb> = Vec::with_capacity(len);
    for line in 0..lines {
        let idx = |t: usize| {
            if along_u {
                t * (dv + 1) + line
            } else {
                line * (dv + 1) + t
            }
        };
        level.clear();
        level.extend((0..len).filter_map(|t| net.get(idx(t)).copied()));
        let n = level.len();
        for r in 0..n {
            if r > 0 {
                for j in 0..n - r {
                    if let (Some(a), Some(b)) = (level.get(j), level.get(j + 1)) {
                        let m = step(a, b);
                        if let Some(slot) = level.get_mut(j) {
                            *slot = m;
                        }
                    }
                }
            }
            // Level `r` holds `n - r` points: its first is the lower part's point `r`, its
            // last the upper part's point `n - 1 - r`.
            let last = n - 1 - r;
            if let (Some(&x), Some(l)) = (level.first(), lower.get_mut(idx(r))) {
                *l = x;
            }
            if let (Some(&y), Some(u)) = (level.get(last), upper.get_mut(idx(last))) {
                *u = y;
            }
        }
    }
    (lower, upper)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::indexing_slicing, clippy::float_cmp)]

    use super::*;

    /// Compare every homogeneous coordinate and its rounding bound with a fresh de Boor
    /// triangle per point, including the shifted knot index of a derivative patch.
    #[test]
    fn shared_levels_match_separate_blossoms() {
        for degree in [0_u16, 1, 2, 3, 4, 11, 12] {
            let p = usize::from(degree);
            let window: Vec<Hb> = (0..=degree)
                .map(|i| {
                    let x = f64::from(i) - 3.5;
                    (
                        [x, x * x, -0.0, 1.0 / (x.abs() + 1.0)],
                        [x.abs() * f64::EPSILON; 4],
                    )
                })
                .collect();
            let mut d = Vec::new();
            for s in [p, p + 1] {
                for step in [0.0, 0.25] {
                    let offsets = (0..=degree + 1).take(s + 1).map(|i| step * f64::from(i));
                    let mut t: Vec<_> = offsets.clone().rev().map(|x| -2.0 - x).collect();
                    t.extend(offsets.map(|x| 4.0 + x));
                    for (a, b) in [(-2.0, 4.0), (-2.0, 0.1), (0.2, 4.0), (-0.3, 0.7)] {
                        let got = blossoms(&t, p, &window, s, (a, b), &mut d);
                        assert_eq!(got.len(), p + 1);
                        let mut over = window.clone();
                        assert!(blossom_in_place(&t, p, &mut over, s, (a, b), &mut d).is_some());
                        for (x, y) in over.iter().zip(&got) {
                            assert_eq!(x.0.map(f64::to_bits), y.0.map(f64::to_bits));
                            assert_eq!(x.1.map(f64::to_bits), y.1.map(f64::to_bits));
                        }
                        for (k, (point, error)) in got.iter().enumerate() {
                            let mut row = window.clone();
                            for r in 1..=p {
                                let x = if r <= p - k { a } else { b };
                                for j in (s - p + r..=s).rev() {
                                    let i = j - (s - p);
                                    let (lo, hi) = (t[j], t[j + p + 1 - r]);
                                    row[i] = if x == lo || hi <= lo {
                                        row[i - 1]
                                    } else if x == hi {
                                        row[i]
                                    } else {
                                        lerp(&row[i - 1], &row[i], x, lo, hi)
                                    };
                                }
                            }
                            assert_eq!(point.map(f64::to_bits), row[p].0.map(f64::to_bits));
                            assert_eq!(error.map(f64::to_bits), row[p].1.map(f64::to_bits));
                        }
                    }
                }
            }
        }
    }

    const NONE: (Vec<Hb>, Vec<Hb>) = (Vec::new(), Vec::new());

    /// The line from `(0, 0, 0)` to `(4, 0, 0)`, its points exact.
    fn line() -> Vec<Hb> {
        [0.0, 4.0].map(|x| ([x, 0.0, 0.0, 1.0], [0.0; 4])).to_vec()
    }

    /// A window, degree, span or interval that do not fit give no points, and the line's own do. In
    /// place the window is then left as it was.
    #[test]
    fn a_window_that_does_not_fit_has_no_blossoms() {
        let (t, c, mut d) = ([0.0, 0.0, 1.0, 1.0], line(), Vec::new());
        let mut read = |t: &[f64], p, c: &[Hb], s, on| {
            let mut over = c.to_vec();
            let got = blossoms(t, p, c, s, on, &mut d);
            match blossom_in_place(t, p, &mut over, s, on, &mut d) {
                Some(()) => assert_eq!(over, got),
                None => assert!(got.is_empty() && over == c),
            }
            got
        };
        assert_eq!(read(&t, 1, &c, 1, (0.0, 1.0)), c);
        let half = read(&t, 1, &c, 1, (0.0, 0.5));
        assert_eq!(
            half.iter().map(|(h, _)| h[0]).collect::<Vec<_>>(),
            [0.0, 2.0]
        );
        // A derivative's one point on its curve's knots.
        assert_eq!(read(&t, 0, &c[..1], 1, (0.0, 1.0)), c[..1]);
        for (p, s) in [
            (1, 0),
            (1, 2),
            (1, 3),
            (1, usize::MAX),
            (0, 1),
            (2, 2),
            (usize::MAX, 1),
        ] {
            assert!(read(&t, p, &c, s, (0.0, 1.0)).is_empty(), "{p} {s}");
        }
        for on in [
            (-0.1, 1.0),
            (0.0, 1.1),
            (0.5, 0.5),
            (1.0, 0.0),
            (f64::NAN, 1.0),
        ] {
            assert!(read(&t, 1, &c, 1, on).is_empty(), "{on:?}");
        }
        assert!(
            read(&[0.0, 0.0, 1.0, 0.5], 1, &c, 1, (0.0, 1.0)).len() == 2,
            "t[3] is not read"
        );
        assert!(read(&[0.5, 0.0, 1.0, 1.0], 1, &c, 1, (0.0, 1.0)).is_empty());
        assert!(read(&t, usize::MAX, &[], usize::MAX, (0.0, 1.0)).is_empty());
    }

    /// Spans of a degree the points or knots do not carry are none, and no room is taken for them.
    #[test]
    fn points_and_knots_that_do_not_fit_have_no_spans() {
        let (t, c) = ([0.0, 0.0, 1.0, 1.0], line());
        assert_eq!(spans(&t, 1, &c), [(0.0, 1.0, c.clone())]);
        for p in [2, usize::MAX] {
            assert!(spans(&t, p, &c).is_empty());
            assert!(spans(&t, p, &[]).is_empty());
        }
        assert!(spans(&t[..2], 1, &c).is_empty());
        assert!(spans(&[], 0, &c).is_empty());
        assert!(spans(&[1.0, 0.0, 1.0, 1.0], 1, &c).is_empty());
        assert!(spans(&[0.0, 0.0, f64::NAN, 1.0], 1, &c).is_empty());
    }

    /// A net of another number of points than its degrees say is not split, by any of the three.
    #[test]
    fn a_net_that_does_not_fit_its_degrees_is_not_split() {
        let c = line();
        let middle = ([2.0, 0.0, 0.0, 1.0], [0.0; 4]);
        for (along_u, degrees) in [(true, (1, 0)), (false, (0, 1))] {
            let (a, b) = halved(&c, degrees, along_u);
            assert_eq!((a[0], b[1]), (c[0], c[1]));
            assert_eq!((a[1].0, b[0].0), (middle.0, middle.0));
            assert_eq!(halved_by(&c, degrees, along_u, mid), (a, b));
            let (a, b) = split_at(&c, degrees, along_u, 3.0, (2.0, 6.0));
            assert_eq!((a[1].0[0], b[0].0[0]), (1.0, 1.0));
        }
        let max = usize::MAX;
        for along_u in [true, false] {
            for degrees in [
                (max, 0),
                (0, max),
                (max, max),
                (max - 1, 1),
                (max / 4, 0),
                (3, 3),
                (1, 0),
            ] {
                for net in [&[][..], &c[..1]] {
                    assert_eq!(halved(net, degrees, along_u), NONE, "{degrees:?}");
                    assert_eq!(halved_by(net, degrees, along_u, mid), NONE);
                    assert_eq!(split_at(net, degrees, along_u, 0.5, (0.0, 1.0)), NONE);
                }
            }
            for (t, on) in [
                (-0.1, (0.0, 1.0)),
                (1.1, (0.0, 1.0)),
                (0.5, (0.5, 0.5)),
                (f64::NAN, (0.0, 1.0)),
            ] {
                assert_eq!(split_at(&c, (1, 0), along_u, t, on), NONE);
            }
        }
    }

    /// A step outside its two knots is no point.
    #[test]
    fn a_step_outside_its_knots_is_not_a_number() {
        let c = line();
        assert_eq!(lerp(&c[0], &c[1], 0.25, 0.0, 1.0).0[0], 1.0);
        for (x, tj, tk) in [
            (1.5, 0.0, 1.0),
            (-0.5, 0.0, 1.0),
            (0.0, 0.0, 0.0),
            (0.5, 1.0, 0.0),
        ] {
            let (h, e) = lerp(&c[0], &c[1], x, tj, tk);
            assert!(h.iter().chain(&e).all(|v| v.is_nan()));
        }
    }
}
