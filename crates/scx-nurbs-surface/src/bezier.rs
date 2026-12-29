// Written for solidcorex. Apache-2.0.
//! A NURBS surface's Bézier patches with certified error bounds: each knot span pair's
//! homogeneous points `(w P, w)`, read off the B-spline by blossoming (each Bézier point is
//! the blossom `f(a^(p - k), b^k)` of the span `[a, b]`, by de Boor's levels), in `u` and
//! then in `v`. Unclamped knots need nothing more. Every coefficient carries its own bound
//! of its distance from the exact one: a step at a knot is exact, and a step is taken from
//! its nearer end, so a tiny weight's coefficient keeps a tiny error beside a large one.
//!
//! The patches feed the certified hulls ([`crate::hull`]) and, in `scx-surface`, the point
//! inversion's branch and bound and the certificates.

use core::cmp::Ordering;

use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::interval::{Ivl, norm3_upper};
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;

use crate::{NurbsSurface, ParamAxis};

/// A homogeneous point `(w x, w y, w z, w)`.
pub type H = [f64; 4];

/// One Bezier patch: its uv rectangle, its homogeneous points with their error bounds
/// (`(p + 1) x (q + 1)`, row `i` along `u`).
#[derive(Clone, Debug)]
pub struct Patch {
    /// The low corner of the uv rectangle.
    pub lo: Point2,
    /// The high corner of the uv rectangle.
    pub hi: Point2,
    /// The degrees `(p, q)` in `u` and `v`.
    pub degrees: (usize, usize),
    /// The homogeneous points with their error bounds, index `i (q + 1) + j`.
    pub net: Vec<Hb>,
}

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
pub fn lerp(a: &Hb, b: &Hb, x: f64, tj: f64, tk: f64) -> Hb {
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
/// `c`: `(a, b, points)` for every span `[a, b]` of positive length, in order.
pub fn spans(t: &[f64], p: usize, c: &[Hb]) -> Vec<(f64, f64, Vec<Hb>)> {
    let mut out = Vec::new();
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
        out.push((a, b, blossoms(t, p, window, s, (a, b), &mut d)));
    }
    out
}

/// The Bezier points over `[a, b]` of the span `s` (`t[s] <= a < b <= t[s + 1]`) of the
/// B-spline of degree `p` on knots `t`, its points `window` (`c[s - p..=s]`): the blossoms
/// `f(a^(p - k), b^k)`, by de Boor's levels, sharing those at `a`. Each step is [`lerp`]'s, its
/// fraction's rounding counted, so the points are those of the exact polynomial over the
/// exact `[a, b]`, each within its bound.
fn blossoms(
    t: &[f64],
    p: usize,
    window: &[Hb],
    s: usize,
    (a, b): (f64, f64),
    d: &mut Vec<Hb>,
) -> Vec<Hb> {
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
                    lerp(left, &right, x, tj, tk)
                };
            }
        }
    };
    // After r levels at a, finish point p - r with the remaining levels at b in d.
    // One more level at a frees its slot and serves every point still to its left.
    let mut out = window.to_vec();
    let mut live = out.as_mut_slice();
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
    out
}

/// Every Bezier patch of `n`, `u` spans outer.
pub fn patches(n: &NurbsSurface<3>) -> Vec<Patch> {
    let (p, q) = (n.degree(ParamAxis::U), n.degree(ParamAxis::V));
    let (tu, tv) = (n.knots(ParamAxis::U), n.knots(ParamAxis::V));
    let points = n.points();
    let nv = points.ncols();
    // The weighted points are the net's own (exact) data: no error yet.
    let hom: Vec<Hb> = match (n.weighted_points(), n.weights()) {
        (Some(wp), Some(w)) => wp
            .points()
            .iter()
            .zip(w.points())
            .map(|(a, &w)| ([a[0], a[1], a[2], w], [0.0; 4]))
            .collect(),
        _ => points
            .points()
            .iter()
            .map(|a| ([a[0], a[1], a[2], 1.0], [0.0; 4]))
            .collect(),
    };
    // Along u, column by column: per u span, its (p + 1) x nv points.
    let columns: Vec<Vec<(f64, f64, Vec<Hb>)>> = (0..nv)
        .map(|j| {
            let col: Vec<Hb> = hom.iter().skip(j).step_by(nv.max(1)).copied().collect();
            spans(tu, p, &col)
        })
        .collect();
    let u_spans = columns.first().map_or(0, Vec::len);
    let mut out = Vec::new();
    for su in 0..u_spans {
        let Some(&(ua, ub, _)) = columns.first().and_then(|c| c.get(su)) else {
            continue;
        };
        // Along v, Bezier row by row: per v span, its q + 1 points.
        let rows: Vec<Vec<(f64, f64, Vec<Hb>)>> = (0..=p)
            .map(|k| {
                let row: Vec<Hb> = columns
                    .iter()
                    .map(|c| {
                        c.get(su)
                            .and_then(|s| s.2.get(k))
                            .copied()
                            .unwrap_or(([f64::NAN; 4], [f64::NAN; 4]))
                    })
                    .collect();
                spans(tv, q, &row)
            })
            .collect();
        let v_spans = rows.first().map_or(0, Vec::len);
        for sv in 0..v_spans {
            let Some(&(va, vb, _)) = rows.first().and_then(|r| r.get(sv)) else {
                continue;
            };
            let bounded: Vec<Hb> = rows
                .iter()
                .flat_map(|r| r.get(sv).map_or_else(Vec::new, |s| s.2.clone()))
                .collect();
            let euclid = bounded
                .iter()
                .map(|(h, _)| Point3::new(h[0] / h[3], h[1] / h[3], h[2] / h[3]));
            // A patch without a finite box (a weight's quotient past the range) is left out.
            if Extent3d::hull(euclid).is_none() {
                continue;
            }
            out.push(Patch {
                lo: Point2::new(ua, va),
                hi: Point2::new(ub, vb),
                degrees: (p, q),
                net: bounded,
            });
        }
    }
    out
}

/// The patch of `n` over the span pair `(su, sv)` (`knots_u[su] < knots_u[su + 1]`, the
/// same in `v`), bit for bit [`patches`]'s: its window of the net blossomed alone, on the
/// same knots. `None` where [`patches`] has no such patch.
pub fn patch_at(n: &NurbsSurface<3>, su: usize, sv: usize) -> Option<Patch> {
    let (tu, tv) = (n.knots(ParamAxis::U), n.knots(ParamAxis::V));
    let (ua, ub) = (*tu.get(su)?, *tu.get(su + 1)?);
    let (va, vb) = (*tv.get(sv)?, *tv.get(sv + 1)?);
    if !(ua < ub && va < vb) {
        return None;
    }
    patch_on(n, su, sv, Point2::new(ua, va), Point2::new(ub, vb))
}

/// The patch of `n` over the box `lo..hi` inside the span pair `(su, sv)`
/// (`knots_u[su] <= lo.x < hi.x <= knots_u[su + 1]`, the same in `v`): the window of the net
/// blossomed at the box's ends, each point within its bound of the exact polynomial's over the
/// exact box ([`lerp`] counts the rounding of each fraction). Over the whole span it is
/// [`patch_at`]'s bit for bit. `None` for a box outside the span or with no width, or a patch
/// without a finite box.
pub fn patch_on(
    n: &NurbsSurface<3>,
    su: usize,
    sv: usize,
    lo: Point2,
    hi: Point2,
) -> Option<Patch> {
    let (p, q) = (n.degree(ParamAxis::U), n.degree(ParamAxis::V));
    let (tu, tv) = (n.knots(ParamAxis::U), n.knots(ParamAxis::V));
    let inside = |t: &[f64], s: usize, a: f64, b: f64| matches!((t.get(s), t.get(s + 1)), (Some(&t0), Some(&t1)) if t0 <= a && a < b && b <= t1);
    if !(inside(tu, su, lo.x, hi.x) && inside(tv, sv, lo.y, hi.y)) {
        return None;
    }
    let (tu, tv) = (tu.get(su.checked_sub(p)?..)?, tv.get(sv.checked_sub(q)?..)?);
    let hom = |i: usize, j: usize| -> Hb {
        match (n.weighted_points(), n.weights()) {
            (Some(wp), Some(w)) => {
                let (a, w) = (wp.get(i, j), w.get(i, j));
                a.zip(w).map_or(([f64::NAN; 4], [0.0; 4]), |(a, &w)| {
                    ([a[0], a[1], a[2], w], [0.0; 4])
                })
            }
            _ => n.points().get(i, j).map_or(([f64::NAN; 4], [0.0; 4]), |a| {
                ([a[0], a[1], a[2], 1.0], [0.0; 4])
            }),
        }
    };
    let mut d: Vec<Hb> = Vec::with_capacity(p.max(q) + 1);
    // Along u, the window's columns; then along v, its Bezier rows.
    let columns: Vec<Vec<Hb>> = (sv - q..=sv)
        .map(|j| {
            let col: Vec<Hb> = (su - p..=su).map(|i| hom(i, j)).collect();
            blossoms(tu, p, &col, p, (lo.x, hi.x), &mut d)
        })
        .collect();
    let bounded: Vec<Hb> = (0..=p)
        .flat_map(|k| {
            let row: Vec<Hb> = columns
                .iter()
                .map(|c| c.get(k).copied().unwrap_or(([f64::NAN; 4], [f64::NAN; 4])))
                .collect();
            blossoms(tv, q, &row, q, (lo.y, hi.y), &mut d)
        })
        .collect();
    let euclid = bounded
        .iter()
        .map(|(h, _)| Point3::new(h[0] / h[3], h[1] / h[3], h[2] / h[3]));
    Extent3d::hull(euclid)?;
    Some(Patch {
        lo,
        hi,
        degrees: (p, q),
        net: bounded,
    })
}

/// The patch of the homogeneous partial of `n` along `axis` (`(w S)_u` and `w_u` for `U`)
/// over the box `lo..hi` inside the span pair `(su, sv)`, as [`patch_on`] reads the points:
/// the window's hodograph (`p (P_k - P_(k-1)) / (t_(k+p) - t_k)`, each difference's and
/// factor's rounding counted), blossomed at the box's ends. Each coefficient's bound is
/// relative to the partial's own size, not the points': over a piece far narrower than its
/// span the differences of [`patch_on`]'s coefficients lose to their rounding what this keeps.
/// Its degree along `axis` is one less (a partial of degree 0 is the zero patch of degree 0).
/// `None` as [`patch_on`].
pub fn patch_deriv_on(
    n: &NurbsSurface<3>,
    axis: ParamAxis,
    (su, sv): (usize, usize),
    lo: Point2,
    hi: Point2,
) -> Option<Patch> {
    let (p, q) = (n.degree(ParamAxis::U), n.degree(ParamAxis::V));
    let base = patch_on(n, su, sv, lo, hi)?;
    let along_u = axis == ParamAxis::U;
    let (deg, other) = if along_u { (p, q) } else { (q, p) };
    if deg == 0 {
        let degrees = if along_u { (0, q) } else { (p, 0) };
        let zeros = (degrees.0 + 1) * (degrees.1 + 1);
        return Some(Patch {
            degrees,
            net: vec![([0.0; 4], [0.0; 4]); zeros],
            ..base
        });
    }
    let (tu, tv) = (n.knots(ParamAxis::U), n.knots(ParamAxis::V));
    let (tu, tv) = (tu.get(su.checked_sub(p)?..)?, tv.get(sv.checked_sub(q)?..)?);
    let hom = |i: usize, j: usize| -> Hb {
        match (n.weighted_points(), n.weights()) {
            (Some(wp), Some(w)) => {
                let (a, w) = (wp.get(i, j), w.get(i, j));
                a.zip(w).map_or(([f64::NAN; 4], [0.0; 4]), |(a, &w)| {
                    ([a[0], a[1], a[2], w], [0.0; 4])
                })
            }
            _ => n.points().get(i, j).map_or(([f64::NAN; 4], [0.0; 4]), |a| {
                ([a[0], a[1], a[2], 1.0], [0.0; 4])
            }),
        }
    };
    // The window's point (k, l), k along `axis`, both from 0 at the window's start.
    let point = |k: usize, l: usize| {
        if along_u {
            hom(su - p + k, sv - q + l)
        } else {
            hom(su - p + l, sv - q + k)
        }
    };
    let (t, t_other, (a, b), (c, d)) = if along_u {
        (tu, tv, (lo.x, hi.x), (lo.y, hi.y))
    } else {
        (tv, tu, (lo.y, hi.y), (lo.x, hi.x))
    };
    let mut buf: Vec<Hb> = Vec::with_capacity(p.max(q) + 1);
    // Along `axis`, each line of the window: its hodograph, then blossomed at a and b.
    let lines: Vec<Vec<Hb>> = (0..=other)
        .map(|l| {
            let hodo: Vec<Hb> = (1..=deg)
                .map(|k| {
                    hodograph(
                        &point(k - 1, l),
                        &point(k, l),
                        deg,
                        knot(t, k),
                        knot(t, k + deg),
                    )
                })
                .collect();
            blossoms(t, deg - 1, &hodo, deg, (a, b), &mut buf)
        })
        .collect();
    // Across it, each line of Bezier points blossomed at c and d.
    let across: Vec<Vec<Hb>> = (0..deg)
        .map(|k| {
            let row: Vec<Hb> = lines
                .iter()
                .map(|line| {
                    line.get(k)
                        .copied()
                        .unwrap_or(([f64::NAN; 4], [f64::NAN; 4]))
                })
                .collect();
            blossoms(t_other, other, &row, other, (c, d), &mut buf)
        })
        .collect();
    // Row i along u: along `axis` = U that is `across[i]`; else the transpose.
    let net: Vec<Hb> = if along_u {
        across.into_iter().flatten().collect()
    } else {
        (0..=other)
            .flat_map(|i| {
                across.iter().map(move |col| {
                    col.get(i)
                        .copied()
                        .unwrap_or(([f64::NAN; 4], [f64::NAN; 4]))
                })
            })
            .collect()
    };
    let degrees = if along_u { (p - 1, q) } else { (p, q - 1) };
    Some(Patch {
        degrees,
        net,
        ..base
    })
}

/// `deg (b - a) / (tk - tj)` and its error: the inputs' errors scaled, and the rounding of
/// the difference, the knots' difference, the quotient and the product (`4 eps` of the
/// result), with room to spare as `6 eps`; rounded up. A factor below the least normal number,
/// or nought for knots further apart than the largest number, is within `deg` times
/// [`SMALL_SHARE`] of its own value: that much of the difference and of the errors is added.
fn hodograph(a: &Hb, b: &Hb, deg: usize, tj: f64, tk: f64) -> Hb {
    #[allow(clippy::cast_precision_loss)]
    let f = deg as f64 / (tk - tj);
    let mut out = ([0.0; 4], [0.0; 4]);
    for k in 0..4 {
        let step = at(&b.0, k) - at(&a.0, k);
        let v = f * step;
        let mut e = f.abs() * (at(&a.1, k) + at(&b.1, k)) * (1.0 + 8.0 * f64::EPSILON)
            + 6.0 * f64::EPSILON * v.abs();
        if f < f64::MIN_POSITIVE {
            #[allow(clippy::cast_precision_loss)]
            let lost = deg as f64 * SMALL_SHARE;
            e += lost * (step.abs() + at(&a.1, k) + at(&b.1, k));
        }
        if let (Some(slot), Some(err)) = (out.0.get_mut(k), out.1.get_mut(k)) {
            *slot = v;
            *err = up(e);
        }
    }
    out
}

/// The spans of `n` along `axis` that [`patches`] lists (each `s` with `t[s] < t[s + 1]`)
/// whose closed interval meets `[lo, hi]`, in order.
fn spans_meeting(n: &NurbsSurface<3>, axis: ParamAxis, lo: f64, hi: f64) -> Vec<usize> {
    let (t, p) = (n.knots(axis), n.degree(axis));
    let count = match axis {
        ParamAxis::U => n.points().nrows(),
        ParamAxis::V => n.points().ncols(),
    };
    (p..count)
        .filter(|&s| match (t.get(s), t.get(s + 1)) {
            (Some(&a), Some(&b)) => a < b && a <= hi && b >= lo,
            _ => false,
        })
        .collect()
}

/// The knot lines bounding the spans `ss` along `axis` (each span's start, then the last
/// one's end).
fn lines(n: &NurbsSurface<3>, axis: ParamAxis, ss: &[usize]) -> Option<Vec<f64>> {
    let t = n.knots(axis);
    let mut out = ss
        .iter()
        .map(|&s| t.get(s).copied())
        .collect::<Option<Vec<f64>>>()?;
    out.push(*t.get(ss.last()? + 1)?);
    Some(out)
}

/// Every span [`patches`] lists, along `u` and along `v` (the knot index `s` of each, as
/// [`patch_at`] takes it), with the knot lines of the grid they make: each span's start and
/// then the last one's end. `None` where an axis has no span.
pub(crate) fn span_grid(n: &NurbsSurface<3>) -> Option<[(Vec<usize>, Vec<f64>); 2]> {
    let along = |axis| {
        let ss = spans_meeting(n, axis, f64::NEG_INFINITY, f64::INFINITY);
        let ts = lines(n, axis, &ss)?;
        Some((ss, ts))
    };
    Some([along(ParamAxis::U)?, along(ParamAxis::V)?])
}

/// The patches of `n` over the spans that meet `uv` (closed), `u` spans outer, with the knot
/// lines of those spans along `u` and `v`; each patch bit for bit [`patches`]'s
/// ([`patch_at`]). `None` where no span meets `uv` or a patch meeting it is one [`patches`]
/// leaves out.
#[must_use]
pub fn patches_over(
    n: &NurbsSurface<3>,
    uv: &Extent2d,
) -> Option<(Vec<f64>, Vec<f64>, Vec<Patch>)> {
    let su = spans_meeting(n, ParamAxis::U, uv.x_min(), uv.x_max());
    let sv = spans_meeting(n, ParamAxis::V, uv.y_min(), uv.y_max());
    let (us, vs) = (lines(n, ParamAxis::U, &su)?, lines(n, ParamAxis::V, &sv)?);
    let patches = su
        .iter()
        .flat_map(|&a| sv.iter().map(move |&b| patch_at(n, a, b)))
        .collect::<Option<Vec<_>>>()?;
    Some((us, vs, patches))
}

/// The Bézier patches of `n` over `uv` alone, each over its span's part of `uv`, `u` spans
/// outer ([`patch_on`]): blossomed from the net's own points at `uv`'s own ends, so each point
/// is within its bound of the exact one, however little of a span is left. `None` where `uv`
/// reaches past the domain or has no width.
#[must_use]
pub fn patches_within(n: &NurbsSurface<3>, uv: &Extent2d) -> Option<Vec<Patch>> {
    if !uv.is_contained_by(&n.domain(), 0.0) {
        return None;
    }
    // Each span with a part of `lo..hi` of some width, and that part.
    let parts = |axis: ParamAxis, lo: f64, hi: f64| -> Vec<(usize, f64, f64)> {
        let t = n.knots(axis);
        spans_meeting(n, axis, lo, hi)
            .into_iter()
            .filter_map(|s| Some((s, t.get(s)?.max(lo), t.get(s + 1)?.min(hi))))
            .filter(|(_, a, b)| a < b)
            .collect()
    };
    let us = parts(ParamAxis::U, uv.x_min(), uv.x_max());
    let vs = parts(ParamAxis::V, uv.y_min(), uv.y_max());
    if us.is_empty() || vs.is_empty() {
        return None;
    }
    us.iter()
        .flat_map(|u| vs.iter().map(move |v| (u, v)))
        .map(|(&(su, a, b), &(sv, c, d))| patch_on(n, su, sv, Point2::new(a, c), Point2::new(b, d)))
        .collect()
}

/// Each span of `n` along `axis` with a part of `lo..hi` of some width, and that part, in order, as
/// [`patches_within`] reads them: what [`patch_on`] is asked with. `None` where there are more than
/// `most`: the walk looks up that many knots and one more, however many the net has.
#[must_use]
pub fn spans_within(
    n: &NurbsSurface<3>,
    axis: ParamAxis,
    lo: f64,
    hi: f64,
    most: usize,
) -> Option<Vec<(usize, f64, f64)>> {
    let t = n.knots(axis);
    let (first, last) = n.knot_vector(axis).ends();
    let (hi, mut from) = (hi.min(last), lo.max(first));
    let mut out = Vec::new();
    while from < hi {
        if out.len() >= most {
            return None;
        }
        // the first knot past `from`: a repeated knot is stepped over whole
        let next = t.partition_point(|&k| k <= from);
        let to = t.get(next)?.min(hi);
        out.push((next.checked_sub(1)?, from, to));
        from = to;
    }
    Some(out)
}

/// How far at most a point of `part`, a net taken for `n` over `uv` alone (its restriction there,
/// cut in floating point), lies from `n`'s own at the same parameters: proved, so what is proved
/// of `part` holds of `n` over `uv` but for this. `None` where the two do not have the same
/// spans over `uv`, or a weight is not proved positive.
///
/// Over one span both are quotients of the same Bernstein sums, of the points `X, W` of `n` and
/// `x, w` of `part`. A coordinate of the first less `s`, the second's, is the sum of `(X - x) -
/// s (W - w)` over the sum of `W`: no more than the most over the points of `|X - x| + |s| |W -
/// w|`, over the least `W`, and `|s|` is no more than the most `|x / w|`.
#[must_use]
pub fn restriction_error(
    n: &NurbsSurface<3>,
    uv: &Extent2d,
    part: &NurbsSurface<3>,
) -> Option<f64> {
    let (own, cut) = (patches_within(n, uv)?, patches(part));
    if own.len() != cut.len() {
        return None;
    }
    let held = |h: &Hb, k: usize| {
        let (x, e) = (at(&h.0, k), at(&h.1, k));
        Ivl::from(x) + Ivl::new(-e, e)
    };
    let mut most = 0.0_f64;
    for (a, b) in own.iter().zip(&cut) {
        if a.lo != b.lo || a.hi != b.hi || a.degrees != b.degrees || a.net.len() != b.net.len() {
            return None;
        }
        let mut least = f64::INFINITY;
        for h in a.net.iter().chain(&b.net) {
            let w = held(h, 3);
            // Not a number is skipped by `min` and `max`: nothing is proved with one.
            if !w.is_finite() || w.lo <= 0.0 {
                return None;
            }
            least = least.min(w.lo);
        }
        let mut off = [0.0_f64; 3];
        for (k, off) in off.iter_mut().enumerate() {
            let mut size = 0.0_f64;
            for h in &b.net {
                let q = held(h, k) / held(h, 3);
                if !q.is_finite() {
                    return None;
                }
                size = size.max(q.mag());
            }
            for (x, y) in a.net.iter().zip(&b.net) {
                let way = (held(x, k) - held(y, k)).mag();
                let lean = (held(x, 3) - held(y, 3)).mag();
                let d = (Ivl::from(way) + Ivl::from(size) * Ivl::from(lean)) / Ivl::from(least);
                if !d.is_finite() {
                    return None;
                }
                *off = off.max(d.hi);
            }
        }
        let d = norm3_upper(off);
        if !d.is_finite() {
            return None;
        }
        most = most.max(d);
    }
    Some(most)
}

/// Compare every homogeneous coordinate and its rounding bound with a fresh de Boor
/// triangle per point, including the shifted knot index of a derivative patch.
#[test]
#[allow(clippy::indexing_slicing)]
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
