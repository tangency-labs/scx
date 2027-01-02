// Written for solidcorex. Apache-2.0.
//! Ellipse arcs and cubic Béziers in a region: one parameter `s` in `[0, 1]` over every kind
//! of segment, enclosures of a piece of it rounded outward, and the region's decisions on
//! them by subdivision (research 78, task `TA3b`).
//!
//! A line is `a + s (b - a)`; an arc, a circle or an ellipse arc is
//! `c + A cos φ + B sin φ` with `φ = φ0 + s Δ` (an arc's `A` and `B` the band of radii its two
//! ends allow, as [`crate::contact`] reads it); a cubic is its Bernstein form. A piece's points
//! are enclosed by the natural interval form met with the mean-value form
//! `P(m) + (s - m) P'(s)`, so a box shrinks with the piece's length squared.
//!
//! An ellipse arc stands for the ellipse between the parameters of its two ends (each `φ`
//! rounded once from the given point, `atan2(y / b, x / a)` in the ellipse's axes): its
//! ends lie within the resolution of its curve, and the short bridge from each given end to
//! the curve is part of the loop. An arc's angles are widened by a few ulps, so its pieces
//! hold the arc between the exact directions of its ends.
//!
//! Two segments are apart when every pair of pieces is proved more than the resolution apart
//! or lies within a shared joint's neighbourhood, after subdivision; a pair still undecided
//! when both pieces are smaller than a sixteenth of the resolution, or when the work cap is
//! reached, is reported touching. A crossing is not told from a touch here (both refuse
//! the region). Two cubics, or a cubic and a line, enclose their pieces by the convex hull
//! of the pieces' control points instead (de Casteljau halving, PF4816): tighter across the
//! curve than the mean-value form, and a few interval operations a piece.

use core::f64::consts::TAU;

use scx_curve::arcs::Arcs;
use scx_num::certified::Verdict;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::interval::Ivl;
use scx_num::trig::Trig;
use scx_num::units::Resolution;
use scx_num::vector2d::{Point2, UnitVec2, Vec2};
use scx_num::vector3d::Vec3;
use scx_profile::{MAX_BEZIER_CTRL, sub_bezier};

use crate::cert::{IP, Iv, greater};
use crate::contact::{Contact, Shape, Zone};
use crate::error::{LoopId, SegmentRef};
use crate::region::Region;
use crate::segment::MAX_DERIVATIVE_ORDER;
use crate::segment::Segment;

/// The most pairs of pieces a contact looks at before it reports the pair touching.
pub(crate) const MAX_PIECE_PAIRS: usize = 1 << 16;

/// A segment over `s` in `[0, 1]`.
#[derive(Debug, Clone, Copy)]
pub(crate) enum Param {
    Line {
        a: IP,
        d: IP,
    },
    Conic {
        c: IP,
        ax: IP,
        bx: IP,
        phi0: Iv,
        sweep: Iv,
    },
    Cubic {
        p: [IP; 4],
    },
    /// A rational Bézier of degree `n` (a hyperbola arc, weights `1, mid, 1`) or a polynomial
    /// one (a Bézier of degree past 3, `mid` 1 and every weight 1):
    /// `sum w_i B_i p_i / sum w_i B_i`, its control points exact.
    Bernstein {
        n: usize,
        p: [Point2; MAX_BEZIER_CTRL],
        mid: f64,
    },
    /// `n` equal rational quadratic pieces ([`Segment::conic_pieces`], a closing-cut arc's
    /// rows, PF1722): piece `k` over `s` in `[k/n, (k + 1)/n]` is the conic of controls
    /// `p[2k..=2k + 2]`, weights `1, mid, 1`, at `n s - k`. The pieces are equal, so the
    /// curve is `C1` in `s`; an enclosure over several pieces is the hull of theirs.
    Pieces {
        n: usize,
        p: [Point2; MAX_BEZIER_CTRL],
        mid: f64,
    },
    /// An ellipse arc as its drafted wall's net runs (PF7703): `c + ax cos w + bx sin w`, `w` the
    /// quarter-arc angle ([`Arcs::turn`], one unit a quarter) of `from + s len`. Its pieces are
    /// the ellipse's quarters between its axes, wherever the arc starts and ends: rational
    /// quadratics, `C1` where they join.
    Quarters {
        c: IP,
        ax: IP,
        bx: IP,
        from: Iv,
        len: Iv,
    },
    /// One quarter of [`Self::Quarters`], from the ellipse's axis end `c + a` to `c + b`: the
    /// rational quadratic of controls `a`, `a + b`, `b` and weights `1, cos(pi/4), 1`, all taken
    /// about the centre, which only the point adds.
    Quarter {
        c: IP,
        a: IP,
        b: IP,
    },
}

/// The weighted control points `(p_i - p_0, w_i)` of a [`Param::Bernstein`] as enclosures, the
/// first `n + 1` of the array. Taken from the first of them, not from the origin: the enclosures of
/// `sum w_i B_i p_i` and of `sum w_i B_i` over a range know nothing of one another, so their
/// quotient is as wide as the range times the size of the `p_i`, and a curve far out would be
/// enclosed by its distance and not by its size (PF7039).
fn bernstein_terms(
    n: usize,
    p: &[Point2; MAX_BEZIER_CTRL],
    mid: f64,
) -> [(IP, Iv); MAX_BEZIER_CTRL] {
    let from = IP::exact(p[0]);
    let mut out = [(from.sub(from), Iv::exact(1.0)); MAX_BEZIER_CTRL];
    for (i, (slot, &q)) in out.iter_mut().zip(p).enumerate().take(n + 1) {
        *slot = (
            IP::exact(q).sub(from),
            Iv::exact(if i == 1 { mid } else { 1.0 }),
        );
    }
    out
}

/// [`bernstein_terms`] of a [`Param::Quarter`]: its controls from the first of them, `a`.
fn quarter_terms(a: IP, b: IP) -> [(IP, Iv); MAX_BEZIER_CTRL] {
    let (zero, one) = (Iv::exact(0.0), Iv::exact(1.0));
    let mut out = [(IP { x: zero, y: zero }, one); MAX_BEZIER_CTRL];
    out[1] = (b, Iv::exact(0.5).sqrt());
    out[2] = (b.sub(a), one);
    out
}

/// `dP/ds` at `s` of the rational Bézier of degree `n` with these weighted controls.
fn rational_deriv(n: usize, s: Iv, terms: &[(IP, Iv); MAX_BEZIER_CTRL]) -> IP {
    // P = N / D: P' = (N' - P D') / D, with N' and D' the degree n - 1 forms of
    // the differences of `w_i p_i` and of `w_i`, times n
    let (num, den) = bernstein(n, s, terms);
    let one = Iv::exact(1.0);
    let zero = Iv::exact(0.0);
    let point = num.scale(one.div(den));
    let mut diffs = [(point, one); MAX_BEZIER_CTRL];
    let mut wd = [(point, one); MAX_BEZIER_CTRL];
    for (k, pair) in terms.windows(2).enumerate().take(n) {
        if let ([(a, wa), (b, wb)], Some(d), Some(e)) = (pair, diffs.get_mut(k), wd.get_mut(k)) {
            *d = (b.scale(*wb).sub(a.scale(*wa)), one);
            *e = (
                IP {
                    x: *wb - *wa,
                    y: zero,
                },
                one,
            );
        }
    }
    let m = n.saturating_sub(1);
    let (dn, _) = bernstein(m, s, &diffs);
    let (dd, _) = bernstein(m, s, &wd);
    #[allow(clippy::cast_precision_loss)]
    let k = Iv::exact(n as f64);
    dn.sub(point.scale(dd.x)).scale(k.div(den))
}

/// `sum c_i B^n_i(s)` for the Bernstein basis of degree `n` at the enclosure `s`, `c` scalar
/// enclosures given as `x` and `y` pairs with a weight (the weight term alone is the last).
fn bernstein(n: usize, s: Iv, terms: &[(IP, Iv)]) -> (IP, Iv) {
    let t = Iv::exact(1.0) - s;
    let zero = Iv::exact(0.0);
    let mut sum = IP { x: zero, y: zero };
    let mut wsum = zero;
    let mut binom = 1.0_f64;
    for (i, &(q, w)) in terms.iter().enumerate().take(n + 1) {
        let mut b = Iv::exact(binom);
        for _ in 0..i {
            b = b * s;
        }
        for _ in i..n {
            b = b * t;
        }
        sum = sum.add(q.scale(w * b));
        wsum = wsum + w * b;
        // C(n, i + 1) from C(n, i): exact in a double for n up to 9
        #[allow(clippy::cast_precision_loss)]
        {
            binom = binom * (n - i) as f64 / (i + 1) as f64;
        }
    }
    (sum, wsum)
}

/// The derivatives 1 to [`MAX_DERIVATIVE_ORDER`] at `s` of the rational Bezier of degree `n`
/// whose controls and weights are the first `n + 1` of `terms` (`P = N / D`, `N = sum w_i p_i
/// B_i`, `D = sum w_i B_i`). `N` and `D` are polynomials: their `j`th derivatives are
/// `n!/(n-j)!` times the Bezier of degree `n - j` over the `j`th forward differences (0 past
/// degree `n`). The quotient rule in its product form gives `P`'s, one order at a time.
fn rational_derivs(n: usize, s: Iv, terms: &[(IP, Iv)]) -> [IP; MAX_DERIVATIVE_ORDER] {
    let zero = Iv::exact(0.0);
    let one = Iv::exact(1.0);
    let none = IP { x: zero, y: zero };
    // homogeneous controls (w_i p_i, w_i), differenced in place order by order
    let mut num = [none; MAX_BEZIER_CTRL];
    let mut den = [zero; MAX_BEZIER_CTRL];
    for ((nq, dq), &(q, w)) in num.iter_mut().zip(den.iter_mut()).zip(terms).take(n + 1) {
        *nq = q.scale(w);
        *dq = w;
    }
    // N^(j)(s), D^(j)(s) for j = 0..=MAX_DERIVATIVE_ORDER
    let mut nj = [none; MAX_DERIVATIVE_ORDER + 1];
    let mut dj = [zero; MAX_DERIVATIVE_ORDER + 1];
    let mut falling = 1.0_f64;
    for j in 0..=MAX_DERIVATIVE_ORDER.min(n) {
        let m = n - j;
        let mut pairs = [(none, one); MAX_BEZIER_CTRL];
        let mut wpairs = [(none, one); MAX_BEZIER_CTRL];
        for k in 0..=m {
            if let (Some(p), Some(w), Some(&a), Some(&b)) =
                (pairs.get_mut(k), wpairs.get_mut(k), num.get(k), den.get(k))
            {
                *p = (a, one);
                *w = (IP { x: b, y: zero }, one);
            }
        }
        let (nv, _) = bernstein(m, s, &pairs);
        let (dv, _) = bernstein(m, s, &wpairs);
        let f = Iv::exact(falling);
        if let (Some(a), Some(b)) = (nj.get_mut(j), dj.get_mut(j)) {
            *a = nv.scale(f);
            *b = dv.x * f;
        }
        // next order: forward differences, and the factor m (exact: at most 9 * 8 * 7 * 6)
        for k in 0..m {
            if let (Some(&a1), Some(&b1)) = (num.get(k + 1), den.get(k + 1))
                && let (Some(a), Some(b)) = (num.get_mut(k), den.get_mut(k))
            {
                *a = a1.sub(*a);
                *b = b1 - *b;
            }
        }
        #[allow(clippy::cast_precision_loss, reason = "m is at most 9")]
        {
            falling *= m as f64;
        }
    }
    let d0 = dj[0];
    let inv = one.div(d0);
    let mut x = [none; MAX_DERIVATIVE_ORDER + 1];
    x[0] = nj[0].scale(inv);
    for j in 1..=MAX_DERIVATIVE_ORDER {
        let mut v = nj.get(j).copied().unwrap_or(none);
        let mut binom = 1.0_f64;
        for i in 1..=j {
            // C(j, i) from C(j, i - 1): exact for j up to 4
            #[allow(clippy::cast_precision_loss, reason = "j is at most 4")]
            {
                binom = binom * (j + 1 - i) as f64 / i as f64;
            }
            let xi = x.get(j - i).copied().unwrap_or(none);
            let di = dj.get(i).copied().unwrap_or(zero);
            v = v.sub(xi.scale(di * Iv::exact(binom)));
        }
        if let Some(slot) = x.get_mut(j) {
            *slot = v.scale(inv);
        }
    }
    let mut out = [none; MAX_DERIVATIVE_ORDER];
    out.copy_from_slice(&x[1..]);
    out
}

fn widened(x: f64) -> Iv {
    let e = 4.0 * f64::EPSILON * (1.0 + x.abs());
    Iv(Ivl::new(x - e, x + e))
}

/// The sweep from `phi0` to `phi1` in `sense`: in `(0, 2π]` counter-clockwise, `[-2π, 0)`
/// clockwise.
pub(crate) fn sweep(phi0: f64, phi1: f64, sense: Sense) -> f64 {
    let mut d = phi1 - phi0;
    match sense {
        Sense::Forward => {
            while d <= 0.0 {
                d += TAU;
            }
            while d > TAU {
                d -= TAU;
            }
        }
        Sense::Reversed => {
            while d >= 0.0 {
                d -= TAU;
            }
            while d < -TAU {
                d += TAU;
            }
        }
    }
    d
}

/// An ellipse's parameter at `p`: `atan2(y / b, x / a)` in its axes, rounded once.
pub(crate) fn ellipse_phi(centre: Point2, major: Vec2, ratio: f64, p: Point2) -> f64 {
    let (dx, dy) = (p.x - centre.x, p.y - centre.y);
    let a2 = major.x * major.x + major.y * major.y;
    let x = (dx * major.x + dy * major.y) / a2;
    let y = (dy * major.x - dx * major.y) / (a2 * ratio);
    fmath::atan2(y, x)
}

impl Param {
    pub(crate) fn of(seg: &Segment) -> Self {
        match *seg {
            Segment::Line { start, end } => {
                let a = IP::exact(start);
                Self::Line {
                    a,
                    d: IP::exact(end).sub(a),
                }
            }
            Segment::Arc {
                centre,
                start,
                end,
                sense,
            } => {
                let ic = IP::exact(centre);
                let r = IP::exact(start)
                    .sub(ic)
                    .norm2()
                    .sqrt()
                    .hull(IP::exact(end).sub(ic).norm2().sqrt());
                let p0 = fmath::atan2(start.y - centre.y, start.x - centre.x);
                let p1 = fmath::atan2(end.y - centre.y, end.x - centre.x);
                Self::circle(ic, r, widened(p0), widened(sweep(p0, p1, sense)))
            }
            Segment::Circle {
                centre,
                radius,
                seam,
                sense,
            } => {
                let ic = IP::exact(centre);
                let s = seg.start();
                let r = Iv::exact(radius).hull(IP::exact(s).sub(ic).norm2().sqrt());
                // the turn starts at the seam: angle 0 exactly for the seam at angle 0
                let from = if seam == UnitVec2::X {
                    Iv::exact(0.0)
                } else {
                    widened(fmath::atan2(seam.y, seam.x))
                };
                Self::circle(ic, r, from, widened(sense.sign() * TAU))
            }
            Segment::Ellipse {
                centre,
                major,
                ratio,
                start,
                end,
                sense,
            } => {
                let ax = IP::exact(Point2::new(major.x, major.y));
                let bx = ax.perp().scale(Iv::exact(ratio));
                let p0 = ellipse_phi(centre, major, ratio, start);
                let p1 = ellipse_phi(centre, major, ratio, end);
                Self::Conic {
                    c: IP::exact(centre),
                    ax,
                    bx,
                    phi0: Iv::exact(p0),
                    sweep: Iv::exact(sweep(p0, p1, sense)),
                }
            }
            Segment::Cubic { start, c1, c2, end } => Self::Cubic {
                p: [
                    IP::exact(start),
                    IP::exact(c1),
                    IP::exact(c2),
                    IP::exact(end),
                ],
            },
            Segment::Conic {
                start,
                apex,
                end,
                weight,
            } => {
                let mut p = [start; MAX_BEZIER_CTRL];
                for (slot, q) in p.iter_mut().zip([start, apex, end]) {
                    *slot = q;
                }
                Self::Bernstein {
                    n: 2,
                    p,
                    mid: weight,
                }
            }
            Segment::Bezier(b) => {
                let mut p = [b.start(); MAX_BEZIER_CTRL];
                for (slot, &q) in p.iter_mut().zip(b.controls()) {
                    *slot = q;
                }
                Self::Bernstein {
                    n: b.degree(),
                    p,
                    mid: 1.0,
                }
            }
        }
    }

    fn circle(c: IP, r: Iv, phi0: Iv, sweep: Iv) -> Self {
        let zero = Iv::exact(0.0);
        Self::Conic {
            c,
            ax: IP { x: r, y: zero },
            bx: IP { x: zero, y: r },
            phi0,
            sweep,
        }
    }

    /// An ellipse arc's parameter as the rows of the wall drafted over `run` do
    /// ([`Self::Quarters`]); `None` for any other kind, or a run that is not one of at most a
    /// turn.
    pub(crate) fn quarters_of(seg: &Segment, run: &EllipseRun) -> Option<Self> {
        let Segment::Ellipse {
            centre,
            major,
            ratio,
            ..
        } = *seg
        else {
            return None;
        };
        let turn = Arcs::turn(4.0);
        let [from, to] = run.ends.map(|t| widened(turn.parameter(t)));
        let len = to - from;
        if !(len.0.lo > 0.0 && len.0.hi < 5.0) {
            return None;
        }
        let axis = |x: f64, y: f64| IP {
            x: Iv::exact(x),
            y: Iv::exact(y),
        };
        let ax = axis(major.x, major.y);
        Some(Self::Quarters {
            c: IP::exact(centre),
            ax,
            bx: ax.perp().scale(Iv::exact(run.sense.sign() * ratio)),
            from,
            len,
        })
    }

    /// A closing-cut arc's parameter as its taper rows run (PF1722):
    /// [`Self::Pieces`] of [`Segment::conic_pieces`]; `None` for any other kind, or more
    /// pieces than the controls hold.
    pub(crate) fn pieces_of(seg: &Segment) -> Option<Self> {
        let c = seg.conic_pieces()?;
        let mut p = [seg.start(); MAX_BEZIER_CTRL];
        if c.controls.len() > MAX_BEZIER_CTRL {
            return None;
        }
        for (slot, &q) in p.iter_mut().zip(&c.controls) {
            *slot = q;
        }
        Some(Self::Pieces {
            n: c.pieces(),
            p,
            mid: c.weight,
        })
    }

    /// For [`Self::Quarters`], [`Self::pieces_over`]: quarter `k` over `[k, k + 1]` of
    /// `from + s len`, as a [`Self::Quarter`].
    fn quarters_over(&self, s: Iv) -> Vec<(Self, Iv)> {
        let Self::Quarters {
            c,
            ax,
            bx,
            from,
            len,
        } = *self
        else {
            return Vec::new();
        };
        let (zero, one) = (Iv::exact(0.0), Iv::exact(1.0));
        let along = from + Iv(Ivl::new(s.0.lo.clamp(0.0, 1.0), s.0.hi.clamp(0.0, 1.0))) * len;
        let on_axis = |k: i64| match k.rem_euclid(4) {
            0 => ax,
            1 => bx,
            2 => ax.neg(),
            _ => bx.neg(),
        };
        let (mut k, mut out) = (along.0.lo.floor(), Vec::with_capacity(2));
        while k <= along.0.hi {
            #[allow(clippy::cast_possible_truncation, reason = "within a few turns of 0")]
            let (a, b) = (on_axis(k as i64), on_axis(k as i64 + 1));
            let local = along - Iv::exact(k);
            out.push((
                Self::Quarter { c, a, b },
                Iv(Ivl::new(
                    local.0.lo.max(zero.0.lo),
                    local.0.hi.min(one.0.hi),
                )),
            ));
            k += 1.0;
        }
        out
    }

    /// For [`Self::Pieces`] and [`Self::Quarters`], each piece `s` meets, as a
    /// [`Self::Bernstein`] or a [`Self::Quarter`], with the enclosure of its own parameter there
    /// (`n s - k` for the first; met with `[0, 1]`); empty otherwise.
    fn pieces_over(&self, s: Iv) -> Vec<(Self, Iv)> {
        if matches!(self, Self::Quarters { .. }) {
            return self.quarters_over(s);
        }
        let Self::Pieces { n, p, mid } = *self else {
            return Vec::new();
        };
        let mut out = Vec::with_capacity(n);
        #[allow(clippy::cast_precision_loss, reason = "n is at most 4")]
        let scaled = s * Iv::exact(n as f64);
        for k in 0..n {
            #[allow(clippy::cast_precision_loss, reason = "k is at most 3")]
            let local = scaled - Iv::exact(k as f64);
            let (lo, hi) = (local.0.lo.max(0.0), local.0.hi.min(1.0));
            if lo > hi {
                continue;
            }
            let mut q = [p[0]; MAX_BEZIER_CTRL];
            for (slot, &c) in q.iter_mut().zip(p.iter().skip(2 * k)).take(3) {
                *slot = c;
            }
            out.push((Self::Bernstein { n: 2, p: q, mid }, Iv(Ivl::new(lo, hi))));
        }
        out
    }

    /// The hull over [`Self::pieces_over`] of `f` at each piece, scaled by the `order`th power
    /// of the pieces' rate in `s` (the chain rule of `n s - k`, or of `from + s len`).
    fn pieces_hull(&self, s: Iv, order: i32, f: impl Fn(&Self, Iv) -> IP) -> IP {
        let rate = match *self {
            #[allow(clippy::cast_precision_loss, reason = "n is at most 4")]
            Self::Pieces { n, .. } => Iv::exact(n as f64),
            Self::Quarters { len, .. } => len,
            _ => return f(self, s),
        };
        let mut k = Iv::exact(1.0);
        for _ in 0..order {
            k = k * rate;
        }
        let mut acc: Option<IP> = None;
        for (piece, local) in self.pieces_over(s) {
            let v = f(&piece, local).scale(k);
            acc = Some(acc.map_or(v, |a| IP {
                x: a.x.hull(v.x),
                y: a.y.hull(v.y),
            }));
        }
        // `s` outside `[0, 1]`: its nearer end
        acc.unwrap_or_else(|| {
            let end = if s.0.hi < 0.0 { 0.0 } else { 1.0 };
            self.pieces_hull(Iv::exact(end), order, f)
        })
    }

    /// The natural enclosure of the point at `s`.
    pub(crate) fn point(&self, s: Iv) -> IP {
        match *self {
            Self::Pieces { .. } | Self::Quarters { .. } => self.pieces_hull(s, 0, Self::point),
            Self::Line { a, d } => a.add(d.scale(s)),
            Self::Conic {
                c,
                ax,
                bx,
                phi0,
                sweep,
            } => {
                let (sn, cs) = Trig::sin_cos((phi0 + sweep * s).0);
                c.add(ax.scale(Iv(cs))).add(bx.scale(Iv(sn)))
            }
            Self::Cubic { p } => {
                let t = Iv::exact(1.0) - s;
                let three = Iv::exact(3.0);
                // from the first control point, as [`bernstein_terms`]
                p[0].add(p[1].sub(p[0]).scale(three * t * t * s))
                    .add(p[2].sub(p[0]).scale(three * t * s * s))
                    .add(p[3].sub(p[0]).scale(s * s * s))
            }
            Self::Bernstein { n, p, mid } => {
                let terms = bernstein_terms(n, &p, mid);
                let (num, den) = bernstein(n, s, &terms);
                IP::exact(p[0]).add(num.scale(Iv::exact(1.0).div(den)))
            }
            Self::Quarter { c, a, b } => {
                let (num, den) = bernstein(2, s, &quarter_terms(a, b));
                c.add(a.add(num.scale(Iv::exact(1.0).div(den))))
            }
        }
    }

    /// The natural enclosure of `dP/ds` at `s`.
    pub(crate) fn deriv(&self, s: Iv) -> IP {
        match *self {
            Self::Pieces { .. } | Self::Quarters { .. } => self.pieces_hull(s, 1, Self::deriv),
            Self::Line { d, .. } => d,
            Self::Conic {
                ax,
                bx,
                phi0,
                sweep,
                ..
            } => {
                let (sn, cs) = Trig::sin_cos((phi0 + sweep * s).0);
                bx.scale(Iv(cs)).sub(ax.scale(Iv(sn))).scale(sweep)
            }
            Self::Cubic { p } => {
                let t = Iv::exact(1.0) - s;
                let d = [p[1].sub(p[0]), p[2].sub(p[1]), p[3].sub(p[2])];
                let two = Iv::exact(2.0);
                d[0].scale(t * t)
                    .add(d[1].scale(two * t * s))
                    .add(d[2].scale(s * s))
                    .scale(Iv::exact(3.0))
            }
            Self::Bernstein { n, p, mid } => rational_deriv(n, s, &bernstein_terms(n, &p, mid)),
            Self::Quarter { a, b, .. } => rational_deriv(2, s, &quarter_terms(a, b)),
        }
    }

    /// The natural enclosures of `d^j P / ds^j` at `s` for `j` from 1 to
    /// [`MAX_DERIVATIVE_ORDER`], each kind by its exact rule: a line's direction and zeros; a
    /// circle's or an ellipse's `sweep^j (A cos(phi + j pi/2) + B sin(phi + j pi/2))`; a
    /// Bezier, polynomial or rational, from the forward differences of its weighted controls
    /// and weights, read through the quotient rule `x_j = (N_j - sum C(j, i) D_i x_(j-i)) / D`.
    pub(crate) fn derivs(&self, s: Iv) -> [IP; MAX_DERIVATIVE_ORDER] {
        let zero = Iv::exact(0.0);
        let none = IP { x: zero, y: zero };
        let mut out = [none; MAX_DERIVATIVE_ORDER];
        match *self {
            Self::Pieces { .. } | Self::Quarters { .. } => {
                // each order's hull over the pieces, times the rate's `j`th power (not smooth past the first
                // order across a joint: an enclosure of the values, no more)
                for (j, o) in out.iter_mut().enumerate() {
                    #[allow(clippy::cast_possible_truncation, clippy::cast_possible_wrap)]
                    let order = (j + 1) as i32;
                    *o = self
                        .pieces_hull(s, order, |q, t| q.derivs(t).get(j).copied().unwrap_or(none));
                }
            }
            Self::Line { d, .. } => out[0] = d,
            Self::Conic {
                ax,
                bx,
                phi0,
                sweep,
                ..
            } => {
                let (sn, cs) = Trig::sin_cos((phi0 + sweep * s).0);
                // each order turns the phase a quarter: (cos, sin) -> (-sin, cos)
                let (mut c, mut si, mut k) = (Iv(cs), Iv(sn), Iv::exact(1.0));
                for o in &mut out {
                    (c, si) = (-si, c);
                    k = k * sweep;
                    *o = ax.scale(c).add(bx.scale(si)).scale(k);
                }
            }
            Self::Cubic { p } => {
                let one = Iv::exact(1.0);
                let mut terms = [(p[0], one); MAX_BEZIER_CTRL];
                for (slot, q) in terms.iter_mut().zip(p) {
                    *slot = (q, one);
                }
                out = rational_derivs(3, s, &terms);
            }
            Self::Bernstein { n, p, mid } => {
                let terms = bernstein_terms(n, &p, mid);
                out = rational_derivs(n, s, &terms);
            }
            Self::Quarter { a, b, .. } => out = rational_derivs(2, s, &quarter_terms(a, b)),
        }
        out
    }

    /// A box holding every point of the piece over `[s0, s1]`: the natural form met with
    /// the mean-value form.
    pub(crate) fn enclose(&self, s0: f64, s1: f64) -> IP {
        let s = Iv(Ivl::new(s0, s1));
        let nat = self.point(s);
        let m = s0 + 0.5 * (s1 - s0);
        let mv = self
            .point(Iv::exact(m))
            .add(self.deriv(s).scale(s - Iv::exact(m)));
        IP {
            x: meet(nat.x, mv.x),
            y: meet(nat.y, mv.y),
        }
    }

    /// The point at `s`, to the nearest float of its enclosure's middle.
    pub(crate) fn at(&self, s: f64) -> Point2 {
        let p = self.point(Iv::exact(s));
        Point2::new(p.x.0.mid(), p.y.0.mid())
    }
}

/// The intersection of two enclosures of one value (either alone when they miss, which
/// only rounding can cause).
fn meet(a: Iv, b: Iv) -> Iv {
    let (lo, hi) = (a.0.lo.max(b.0.lo), a.0.hi.min(b.0.hi));
    if lo <= hi { Iv(Ivl::new(lo, hi)) } else { a }
}

/// The segment a [`Shape`] was made from, as a parameter.
pub(crate) fn param_of_shape(s: &Shape) -> Param {
    match s {
        Shape::Line(l) => Param::of(&Segment::line(l.a, l.b)),
        Shape::Arc(g) => {
            let p0 = fmath::atan2(g.s.y - g.c.y, g.s.x - g.c.x);
            let sw = if g.full {
                TAU
            } else {
                let p1 = fmath::atan2(g.e.y - g.c.y, g.e.x - g.c.x);
                sweep(p0, p1, Sense::Forward)
            };
            Param::circle(IP::exact(g.c), g.r, widened(p0), widened(sw))
        }
        Shape::General(seg) => Param::of(seg),
    }
}

/// A length over which the segment stays within the resolution of its tangent, squared
/// over the resolution: the radius for an arc, the largest radius of curvature `a^2 / b`
/// for an ellipse, 0 for a line; for a cubic, a Bézier or a hyperbola, the larger of the
/// box's diagonal and the radius of curvature at either end, where a joint lies (PF1451: a
/// hyperbola of weight 4 closed by its end tangents leaves them with radius 320 on a box
/// of 14), that radius no further than makes the joint's reach the box's own size.
pub(crate) fn reach(s: &Shape, res: f64) -> f64 {
    match s {
        Shape::Line(_) => 0.0,
        Shape::Arc(g) => g.r.hi(),
        Shape::General(Segment::Ellipse { major, ratio, .. }) => {
            let a = major.length();
            let b = a * ratio;
            (a * a / b).max(b * b / a)
        }
        Shape::General(seg) => {
            let b = s.bbox(0.0);
            let diag = fmath::hypot(b[1] - b[0], b[3] - b[2]);
            // `4 sqrt(r res)` (the joint's reach) at most the diagonal.
            let cap = diag * diag / (16.0 * res);
            let ends = end_radii(seg).map_or(0.0, |(r0, r1)| r0.max(r1).min(cap));
            diag.max(ends)
        }
    }
}

/// The radius of curvature at each end of a cubic, a Bézier or a hyperbola, from its control
/// polygon: a rational Bézier of degree `n` bends at its start by
/// `(n - 1) / n * w0 w2 / w1^2 * h / a^2`, `a` the first leg, `h` the third control's
/// distance from the first leg's line (a straight end has infinite radius). `None` for
/// any other segment.
fn end_radii(seg: &Segment) -> Option<(f64, f64)> {
    let radius = |p0: Point2, p1: Point2, p2: Point2, n: f64, ws: f64| {
        let (ax, ay) = (p1.x - p0.x, p1.y - p0.y);
        let a2 = ax * ax + ay * ay;
        let h = ((p2.x - p0.x) * ay - (p2.y - p0.y) * ax).abs() / a2.sqrt();
        let k = (n - 1.0) / n * ws * h / a2;
        if k > 0.0 { 1.0 / k } else { f64::INFINITY }
    };
    match *seg {
        Segment::Cubic { start, c1, c2, end } => Some((
            radius(start, c1, c2, 3.0, 1.0),
            radius(end, c2, c1, 3.0, 1.0),
        )),
        Segment::Conic {
            start,
            apex,
            end,
            weight,
        } => {
            let ws = 1.0 / (weight * weight);
            Some((
                radius(start, apex, end, 2.0, ws),
                radius(end, apex, start, 2.0, ws),
            ))
        }
        Segment::Bezier(b) => {
            let c = b.controls();
            let n = c.len().checked_sub(1)?;
            let (p0, p1, p2) = (*c.first()?, *c.get(1)?, *c.get(2)?);
            let (q0, q1, q2) = (
                *c.get(n)?,
                *c.get(n.checked_sub(1)?)?,
                *c.get(n.checked_sub(2)?)?,
            );
            Some((
                radius(p0, p1, p2, n as f64, 1.0),
                radius(q0, q1, q2, n as f64, 1.0),
            ))
        }
        _ => None,
    }
}

fn width(b: &IP) -> f64 {
    (b.x.0.hi - b.x.0.lo).max(b.y.0.hi - b.y.0.lo)
}

/// Whether the pieces `a` of `pa` and `b` of `pb` (parameter spans) are proved more than
/// `zone` apart across `n`, the normal of `pa`'s piece at its middle: every point of each
/// projected onto `n` (its middle's projection plus the derivative's over the span times
/// the distance from the middle), the two projections more than `zone` along `n` apart. Two curves
/// running side by side a little more than `res` apart, slanted across the axes, have boxes
/// that overlap until their pieces are a fraction of the gap long, which no count of pairs
/// reaches over a long stretch (SolidCraft sc-911 G26 [45], PF4769: a sliver 1.2e-5 wide,
/// 0.13 long); across their own normal the pieces are as thin as their bend.
fn apart_across(pa: &Param, a: (f64, f64), pb: &Param, b: (f64, f64), zone: &Zone) -> bool {
    let mid = |(s0, s1): (f64, f64)| s0 + 0.5 * (s1 - s0);
    let t = pa.deriv(Iv::exact(mid(a)));
    let (tx, ty) = (t.x.0.mid(), t.y.0.mid());
    if !(tx.is_finite() && ty.is_finite()) || (tx == 0.0 && ty == 0.0) {
        return false;
    }
    let n = IP {
        x: Iv::exact(-ty),
        y: Iv::exact(tx),
    };
    let across = |p: &Param, span: (f64, f64)| -> Iv {
        let m = mid(span);
        let s = Iv(Ivl::new(span.0, span.1));
        n.dot(p.point(Iv::exact(m))) + n.dot(p.deriv(s)) * (s - Iv::exact(m))
    };
    let (ia, ib) = (across(pa, a), across(pb, b));
    let gap = if ia.0.hi < ib.0.lo {
        Iv::exact(ib.0.lo) - Iv::exact(ia.0.hi)
    } else if ib.0.hi < ia.0.lo {
        Iv::exact(ia.0.lo) - Iv::exact(ib.0.hi)
    } else {
        return false;
    };
    greater(gap.sq(), zone.along(n).sq() * n.norm2()) == Verdict::Yes
}

/// The two boxes are proved more than `res` apart.
fn boxes_apart(a: &IP, b: &IP, res: Iv) -> bool {
    greater(box_gap(a, b).norm2(), res.sq()) == Verdict::Yes
}

/// [`boxes_apart`] by `zone`: no two points of the boxes are less than [`Zone::along`] apart. The gap on each
/// axis is the least two points of them have there, and a longer one on either axis is only farther past it.
fn boxes_past(a: &IP, b: &IP, zone: &Zone) -> bool {
    let gap = box_gap(a, b);
    greater(gap.norm2(), zone.along(gap).sq()) == Verdict::Yes
}

/// The least two boxes stand apart on each axis, 0 where they overlap there.
fn box_gap(a: &IP, b: &IP) -> IP {
    let gap = |p: Iv, q: Iv| {
        let g1 = Iv::exact(q.0.lo) - Iv::exact(p.0.hi);
        let g2 = Iv::exact(p.0.lo) - Iv::exact(q.0.hi);
        let lo = g1.0.lo.max(g2.0.lo).max(0.0);
        Iv::exact(lo)
    };
    IP {
        x: gap(a.x, b.x),
        y: gap(a.y, b.y),
    }
}

/// The box lies within `rho` of `j`: its farthest corner is proved closer.
fn within(b: &IP, j: Point2, rho2: Iv) -> bool {
    let far = |p: Iv, c: f64| {
        let d = (Iv::exact(p.0.hi) - Iv::exact(c)).hull(Iv::exact(c) - Iv::exact(p.0.lo));
        Iv::exact(d.0.hi.max(0.0))
    };
    let (fx, fy) = (far(b.x, j.x), far(b.y, j.y));
    greater(rho2, fx.sq() + fy.sq()) == Verdict::Yes
}

/// The control points of a piece of a cubic or a line (a line as the cubic of controls at
/// its thirds), as enclosures: the piece lies in their convex hull, for any choice of the
/// controls in their boxes. Halving at the middle parameter is de Casteljau's step.
#[derive(Debug, Clone, Copy)]
struct Hull([IP; 4]);

impl Hull {
    /// The whole of a cubic or a line; `None` for any other kind.
    fn of(p: &Param) -> Option<Self> {
        match *p {
            Param::Cubic { p } => Some(Self(p)),
            Param::Line { a, d } => {
                let third = Iv::exact(1.0).div(Iv::exact(3.0));
                Some(Self([
                    a,
                    a.add(d.scale(third)),
                    a.add(d.scale(Iv::exact(2.0) * third)),
                    a.add(d),
                ]))
            }
            _ => None,
        }
    }

    /// The two halves, over `[0, 1/2]` and `[1/2, 1]` of the piece's parameter.
    fn halves(&self) -> (Self, Self) {
        let mid = |p: IP, q: IP| p.add(q).scale(Iv::exact(0.5));
        let [p0, p1, p2, p3] = self.0;
        let (q0, q1, q2) = (mid(p0, p1), mid(p1, p2), mid(p2, p3));
        let (r0, r1) = (mid(q0, q1), mid(q1, q2));
        let s = mid(r0, r1);
        (Self([p0, q0, r0, s]), Self([s, r1, q2, p3]))
    }

    /// A box holding the piece: the hull of its controls' boxes.
    fn bbox(&self) -> IP {
        let [p0, p1, p2, p3] = self.0;
        IP {
            x: p0.x.hull(p1.x).hull(p2.x).hull(p3.x),
            y: p0.y.hull(p1.y).hull(p2.y).hull(p3.y),
        }
    }

    /// Every value of `n . P` over the piece.
    fn across(&self, n: IP) -> Iv {
        let [p0, p1, p2, p3] = self.0;
        n.dot(p0).hull(n.dot(p1)).hull(n.dot(p2)).hull(n.dot(p3))
    }
}

/// Whether the pieces `a` and `b` are proved more than `zone` apart across `n`, the normal
/// of `a`'s chord: the hulls of their controls projected onto `n` more than `zone` along `n`
/// apart ([`apart_across`] by control polygons).
fn hulls_apart_across(a: &Hull, b: &Hull, zone: &Zone) -> bool {
    let t = a.0[3].sub(a.0[0]);
    let (tx, ty) = (t.x.0.mid(), t.y.0.mid());
    if !(tx.is_finite() && ty.is_finite()) || (tx == 0.0 && ty == 0.0) {
        return false;
    }
    let n = IP {
        x: Iv::exact(-ty),
        y: Iv::exact(tx),
    };
    let (ia, ib) = (a.across(n), b.across(n));
    let gap = if ia.0.hi < ib.0.lo {
        Iv::exact(ib.0.lo) - Iv::exact(ia.0.hi)
    } else if ib.0.hi < ia.0.lo {
        Iv::exact(ia.0.lo) - Iv::exact(ib.0.hi)
    } else {
        return false;
    };
    greater(gap.sq(), zone.along(n).sq() * n.norm2()) == Verdict::Yes
}

/// [`contact`] of two cubics or a cubic and a line, by the convex hulls of their pieces'
/// control points (de Casteljau halving), not interval forms: the same decisions in the
/// same order (boxes apart, apart across the first's normal, both at a shared joint, both
/// smaller than `small`, halving the wider), each piece's enclosure the hull of four
/// control boxes.
fn contact_hulls(
    (ha, hb): (Hull, Hull),
    joints: &[Point2],
    rho2: Iv,
    zone: &Zone,
    small: f64,
) -> Contact {
    let mut stack = vec![(((0.0, 1.0), ha), ((0.0, 1.0), hb))];
    let mut count = 0usize;
    while let Some((((a0, a1), ca), ((b0, b1), cb))) = stack.pop() {
        count += 1;
        if count > MAX_PIECE_PAIRS {
            return Contact::Touching;
        }
        let (ba, bb) = (ca.bbox(), cb.bbox());
        if boxes_past(&ba, &bb, zone) || hulls_apart_across(&ca, &cb, zone) {
            continue;
        }
        if joints
            .iter()
            .any(|&j| within(&ba, j, rho2) && within(&bb, j, rho2))
        {
            continue;
        }
        let (wa, wb) = (width(&ba), width(&bb));
        if wa.max(wb) < small {
            return Contact::Touching;
        }
        if wa >= wb {
            let m = a0 + 0.5 * (a1 - a0);
            if m <= a0 || m >= a1 {
                return Contact::Touching;
            }
            let (l, r) = ca.halves();
            stack.push((((a0, m), l), ((b0, b1), cb)));
            stack.push((((m, a1), r), ((b0, b1), cb)));
        } else {
            let m = b0 + 0.5 * (b1 - b0);
            if m <= b0 || m >= b1 {
                return Contact::Touching;
            }
            let (l, r) = cb.halves();
            stack.push((((a0, a1), ca), ((b0, m), l)));
            stack.push((((a0, a1), ca), ((m, b1), r)));
        }
    }
    Contact::Apart
}

/// The contact of two segments one of which (at least) is general, by subdivision:
/// [`Contact::Apart`] or [`Contact::Touching`]. Two cubics, or a cubic and a line, are
/// decided by their pieces' control hulls ([`contact_hulls`]); every other pair by the
/// pieces' interval enclosures.
pub(crate) fn contact(a: &Shape, b: &Shape, joints: &[Point2], zone: &Zone) -> Contact {
    let res = zone.res();
    contact_within(a, b, reach(a, res).max(reach(b, res)), joints, zone)
}

/// [`contact`] with `r`, the larger [`reach`] of `a` and `b`, already known: a caller testing
/// one segment against many finds each segment's reach once.
pub(crate) fn contact_within(
    a: &Shape,
    b: &Shape,
    r: f64,
    joints: &[Point2],
    zone: &Zone,
) -> Contact {
    let (pa, pb) = (param_of_shape(a), param_of_shape(b));
    let rho = crate::contact::joint_reach(r, zone.res());
    let rho2 = Iv::exact(rho * rho);
    let small = zone.res() / 16.0;
    if let (Some(ha), Some(hb)) = (Hull::of(&pa), Hull::of(&pb)) {
        return contact_hulls((ha, hb), joints, rho2, zone, small);
    }
    // Each piece carries its box, so the half not split keeps its box rather than enclosing
    // it again.
    let mut stack = vec![(
        ((0.0, 1.0), pa.enclose(0.0, 1.0)),
        ((0.0, 1.0), pb.enclose(0.0, 1.0)),
    )];
    let mut count = 0usize;
    while let Some((((a0, a1), ba), ((b0, b1), bb))) = stack.pop() {
        count += 1;
        if count > MAX_PIECE_PAIRS {
            return Contact::Touching;
        }
        if boxes_past(&ba, &bb, zone) {
            continue;
        }
        // perf: two more enclosures of each piece, for a pair whose boxes are not apart.
        if apart_across(&pa, (a0, a1), &pb, (b0, b1), zone) {
            continue;
        }
        if joints
            .iter()
            .any(|&j| within(&ba, j, rho2) && within(&bb, j, rho2))
        {
            continue;
        }
        let (wa, wb) = (width(&ba), width(&bb));
        if wa.max(wb) < small {
            return Contact::Touching;
        }
        if wa >= wb {
            let m = a0 + 0.5 * (a1 - a0);
            if m <= a0 || m >= a1 {
                return Contact::Touching;
            }
            stack.push((((a0, m), pa.enclose(a0, m)), ((b0, b1), bb)));
            stack.push((((m, a1), pa.enclose(m, a1)), ((b0, b1), bb)));
        } else {
            let m = b0 + 0.5 * (b1 - b0);
            if m <= b0 || m >= b1 {
                return Contact::Touching;
            }
            stack.push((((a0, a1), ba), ((b0, m), pb.enclose(b0, m))));
            stack.push((((a0, a1), ba), ((m, b1), pb.enclose(m, b1))));
        }
    }
    Contact::Apart
}

/// The most halvings [`first_crossing`] makes before it gives up.
const MAX_CROSSING_STEPS: usize = 256;

/// Where the general segment `seg`, run from the pinch `p` (from its start when `leaving`,
/// else back from its end), first reaches the circle of radius `s` about `p`: an enclosure of
/// that point no wider than an eighth of `res`, the pin's `join_touching_loops` route for a
/// ray that is an ellipse arc, a conic, a cubic or a Bézier ([`crate::pinch`]).
///
/// By bisection on the parameter between `a`, the end of a stretch from the pinch's end proved
/// wholly inside the circle, and `b`, a parameter whose point is proved outside it: the curve
/// first leaves the disc between them. A trial parameter `m` whose point is not proved outside
/// and whose stretch from `a` is not proved inside (its box reaches across the circle) moves
/// half way back towards `a`, so the step shrinks until one of the two is proved. `None` where
/// the pinch's end of the curve is not proved inside the circle, its far end not proved
/// outside, or the crossing is not narrowed within [`MAX_CROSSING_STEPS`] steps.
pub(crate) fn first_crossing(
    seg: &Segment,
    p: Point2,
    leaving: bool,
    s: Iv,
    res: f64,
) -> Option<IP> {
    let par = Param::of(seg);
    let ip = IP::exact(p);
    let s2 = s.sq();
    let span = |a: f64, b: f64| par.enclose(a.min(b), a.max(b));
    let outside = |b: &IP| greater(b.sub(ip).norm2(), s2) == Verdict::Yes;
    let inside = |b: &IP| greater(s2, b.sub(ip).norm2()) == Verdict::Yes;
    let (from, to) = if leaving { (0.0, 1.0) } else { (1.0, 0.0) };
    if !inside(&span(from, from)) || !outside(&span(to, to)) {
        return None;
    }
    let narrow = res / 8.0;
    let (mut a, mut b) = (from, to);
    let mut m = a + 0.5 * (b - a);
    for _ in 0..MAX_CROSSING_STEPS {
        let piece = span(a, b);
        if width(&piece) < narrow {
            return Some(piece);
        }
        if m == a || m == b {
            return None;
        }
        if outside(&span(m, m)) {
            b = m;
            m = a + 0.5 * (b - a);
        } else if inside(&span(a, m)) {
            a = m;
            m = a + 0.5 * (b - a);
        } else {
            m = a + 0.5 * (m - a);
        }
    }
    None
}

/// Whether `p` is proved farther than `zone` from the general segment `seg` (its given ends
/// and its curve).
pub(crate) fn point_apart(p: IP, seg: &Segment, zone: &Zone) -> Verdict {
    for q in [seg.start(), seg.end()] {
        let v = p.sub(IP::exact(q));
        if greater(v.norm2(), zone.between(p, q).along(v).sq()) != Verdict::Yes {
            return Verdict::Undecided;
        }
    }
    let par = Param::of(seg);
    let pt = IP { x: p.x, y: p.y };
    let mut stack = vec![(0.0, 1.0)];
    let mut count = 0usize;
    let small = zone.res() / 16.0;
    while let Some((s0, s1)) = stack.pop() {
        count += 1;
        if count > MAX_PIECE_PAIRS {
            return Verdict::Undecided;
        }
        let b = par.enclose(s0, s1);
        if boxes_past(&b, &pt, zone) {
            continue;
        }
        let m = s0 + 0.5 * (s1 - s0);
        if width(&b) < small || m <= s0 || m >= s1 {
            return Verdict::Undecided;
        }
        stack.push((s0, m));
        stack.push((m, s1));
    }
    Verdict::Yes
}

/// Whether the general segment `seg` is proved either more than `zone` from `p` or within
/// `rounding` of it (a touch at a pinch proved to rounding, [`crate::pinch`]'s
/// `touches_to_rounding` for the kinds it has no closed form for): `p` one of its given ends;
/// else [`point_apart`] by `zone`; else a piece of the curve, found by halving the pieces
/// that come within `rounding` of `p`, whose whole box lies within `rounding` of it. `false`
/// where neither is proved within [`MAX_PIECE_PAIRS`] pieces: the gap is in between, or too
/// near either bound to tell.
pub(crate) fn apart_or_touching(seg: &Segment, p: Point2, zone: f64, rounding: f64) -> bool {
    if seg.start() == p || seg.end() == p {
        return true;
    }
    let ip = IP::exact(p);
    if point_apart(ip, seg, &Zone::sharp(zone)) == Verdict::Yes {
        return true;
    }
    let par = Param::of(seg);
    let bound = Iv::exact(rounding);
    let bound2 = bound.sq();
    let mut stack = vec![(0.0, 1.0)];
    let mut count = 0usize;
    while let Some((s0, s1)) = stack.pop() {
        count += 1;
        if count > MAX_PIECE_PAIRS {
            return false;
        }
        let b = par.enclose(s0, s1);
        if boxes_apart(&b, &ip, bound) {
            continue;
        }
        if within(&b, p, bound2) {
            return true;
        }
        let m = s0 + 0.5 * (s1 - s0);
        if m <= s0 || m >= s1 {
            continue;
        }
        stack.push((s0, m));
        stack.push((m, s1));
    }
    false
}

/// A box holding the general segment, its given ends included: `[x_lo, x_hi, y_lo, y_hi]`.
pub(crate) fn bbox(seg: &Segment) -> [f64; 4] {
    const N: u32 = 16;
    let par = Param::of(seg);
    let (s, e) = (seg.start(), seg.end());
    let mut b = [s.x.min(e.x), s.x.max(e.x), s.y.min(e.y), s.y.max(e.y)];
    for i in 0..N {
        let s0 = f64::from(i) / f64::from(N);
        let s1 = f64::from(i + 1) / f64::from(N);
        let q = par.enclose(s0, s1);
        b = [
            b[0].min(q.x.0.lo),
            b[1].max(q.x.0.hi),
            b[2].min(q.y.0.lo),
            b[3].max(q.y.0.hi),
        ];
    }
    b
}

/// The angle the general segment sweeps seen from `p`, which is off it: its curve cut into
/// pieces whose boxes (with their chord ends) miss `p`, each piece sweeping its chord's
/// angle, and the bridges from its given ends to its curve. `None` when `p` is not proved
/// off a piece. `pay` is asked before each piece, and its error ends the walk.
pub(crate) fn swept<E>(
    seg: &Segment,
    p: Point2,
    mut pay: impl FnMut() -> Result<(), E>,
) -> Result<Option<f64>, E> {
    let par = Param::of(seg);
    let angle = |a: Point2, b: Point2| {
        let (ax, ay) = (a.x - p.x, a.y - p.y);
        let (bx, by) = (b.x - p.x, b.y - p.y);
        fmath::atan2(ax * by - ay * bx, ax * bx + ay * by)
    };
    let first = par.at(0.0);
    let last = par.at(1.0);
    let mut sum = angle(seg.start(), first) + angle(last, seg.end());
    // Depth-first, left to right, so consecutive chords share their float ends.
    let mut stack = vec![(0.0_f64, 1.0_f64, first, last, 0u32)];
    while let Some((s0, s1, q0, q1, depth)) = stack.pop() {
        pay()?;
        let b = par.enclose(s0, s1);
        let lo_x = b.x.0.lo.min(q0.x).min(q1.x);
        let hi_x = b.x.0.hi.max(q0.x).max(q1.x);
        let lo_y = b.y.0.lo.min(q0.y).min(q1.y);
        let hi_y = b.y.0.hi.max(q0.y).max(q1.y);
        if p.x < lo_x || p.x > hi_x || p.y < lo_y || p.y > hi_y {
            sum += angle(q0, q1);
            continue;
        }
        let m = s0 + 0.5 * (s1 - s0);
        if depth >= 60 || m <= s0 || m >= s1 {
            return Ok(None);
        }
        let qm = par.at(m);
        stack.push((m, s1, qm, q1, depth + 1));
        stack.push((s0, m, q0, qm, depth + 1));
    }
    Ok(Some(sum))
}

/// The signed area a general segment adds to the shoelace about `o`, with the magnitude its
/// rounding is bounded by: an ellipse arc's chord term plus its segment `ab (Δ - sin Δ) / 2`;
/// a cubic's `∫ (P - o) x P' ds / 2`, a polynomial of degree 5 that three Gauss points
/// integrate exactly.
pub(crate) fn area_term(seg: &Segment, o: Point2) -> (f64, f64) {
    match *seg {
        Segment::Ellipse {
            centre,
            major,
            ratio,
            start,
            end,
            sense,
        } => {
            let (a, b) = (start - o, end - o);
            let chord = 0.5 * (a.x * b.y - a.y * b.x);
            let p0 = ellipse_phi(centre, major, ratio, start);
            let p1 = ellipse_phi(centre, major, ratio, end);
            let d = sweep(p0, p1, sense);
            let ab = ratio * major.length_squared();
            let seg_area = 0.5 * ab * (d - fmath::sin(d));
            let mag = 0.5 * (a.x * b.y).abs() + 0.5 * (a.y * b.x).abs() + seg_area.abs() + ab * TAU;
            (chord + seg_area, mag)
        }
        Segment::Cubic { start, c1, c2, end } => {
            let q = [start - o, c1 - o, c2 - o, end - o];
            let pt = |s: f64| {
                let t = 1.0 - s;
                let w = [t * t * t, 3.0 * t * t * s, 3.0 * t * s * s, s * s * s];
                (
                    w[0] * q[0].x + w[1] * q[1].x + w[2] * q[2].x + w[3] * q[3].x,
                    w[0] * q[0].y + w[1] * q[1].y + w[2] * q[2].y + w[3] * q[3].y,
                )
            };
            let dv = |s: f64| {
                let t = 1.0 - s;
                let w = [3.0 * t * t, 6.0 * t * s, 3.0 * s * s];
                let d = [q[1] - q[0], q[2] - q[1], q[3] - q[2]];
                (
                    w[0] * d[0].x + w[1] * d[1].x + w[2] * d[2].x,
                    w[0] * d[0].y + w[1] * d[1].y + w[2] * d[2].y,
                )
            };
            let g = 0.5 * (3.0_f64 / 5.0).sqrt();
            let mut sum = 0.0;
            let mut mag = 0.0;
            for (s, w) in [
                (0.5 - g, 5.0 / 18.0),
                (0.5, 8.0 / 18.0),
                (0.5 + g, 5.0 / 18.0),
            ] {
                let (x, y) = pt(s);
                let (dx, dy) = dv(s);
                sum += w * (x * dy - y * dx);
                mag += w * ((x * dy).abs() + (y * dx).abs());
            }
            (0.5 * sum, 0.5 * mag)
        }
        Segment::Conic {
            start,
            apex,
            end,
            weight,
        } => {
            // The chord's term plus the region between the arc and its chord: the triangle
            // `start, apex, end` times `f(w) = w (w - acosh(w) / sqrt(w^2 - 1)) / (w^2 - 1)`
            // (2/3 at w = 1, a parabola's segment), signed as the triangle runs
            // ([`conic_share`]).
            let (a, b) = (start - o, end - o);
            let chord = 0.5 * (a.x * b.y - a.y * b.x);
            let (u, v) = (apex - start, end - start);
            let tri = 0.5 * (u.x * v.y - u.y * v.x);
            let f = conic_share(weight);
            let mag = 0.5 * (a.x * b.y).abs() + 0.5 * (a.y * b.x).abs() + 4.0 * tri.abs();
            (chord + f * tri, mag)
        }
        Segment::Bezier(bz) => {
            // `int (P - o) x P' ds / 2` in closed form: `P' = n sum d_k B^(n-1)_k` and
            // `int B^n_i B^(n-1)_k = C(n, i) C(n-1, k) / (C(2n-1, i+k) 2n)`.
            let q: Vec<Point2> = bz
                .controls()
                .iter()
                .map(|&c| Point2::new(c.x - o.x, c.y - o.y))
                .collect();
            let n = bz.degree();
            let binom = |m: usize, k: usize| {
                (0..k).fold(1.0_f64, |acc, j| {
                    #[allow(clippy::cast_precision_loss)]
                    let r = acc * (m - j) as f64 / (j + 1) as f64;
                    r
                })
            };
            let (mut sum, mut mag) = (0.0, 0.0);
            for (i, qi) in q.iter().enumerate() {
                for (k, pair) in q.windows(2).enumerate() {
                    let [a, b] = pair else { continue };
                    let d = (b.x - a.x, b.y - a.y);
                    #[allow(clippy::cast_precision_loss)]
                    let c =
                        binom(n, i) * binom(n - 1, k) / (binom(2 * n - 1, i + k) * (2 * n) as f64);
                    sum += c * (qi.x * d.1 - qi.y * d.0);
                    mag += c * ((qi.x * d.1).abs() + (qi.y * d.0).abs());
                }
            }
            #[allow(clippy::cast_precision_loss)]
            let nf = n as f64;
            (0.5 * nf * sum, 0.5 * nf * mag)
        }
        _ => (0.0, 0.0),
    }
}

/// A cubic's tangent keeps within an open half turn: its control legs' directions are all
/// proved on the positive side of the bisector of the hull's extreme legs (the most clockwise
/// and the most counter-clockwise leg). The tangent is a convex combination of the legs, so
/// it stays in their cone; the extreme legs, not the end legs, bound that cone (an S-cubic's
/// end legs are parallel while its middle leg turns away).
pub(crate) fn cubic_turns_less_than_half(seg: &Segment) -> bool {
    match *seg {
        Segment::Cubic { start, c1, c2, end } => legs_turn_less_than_half(&[start, c1, c2, end]),
        // a hyperbola arc lies in its triangle: its tangent turns from the first leg to the
        // second, less than a half turn where the legs are proved to turn
        Segment::Conic {
            start, apex, end, ..
        } => {
            let d0 = IP::exact(apex).sub(IP::exact(start));
            let d1 = IP::exact(end).sub(IP::exact(apex));
            d0.cross(d1).pos() == Verdict::Yes || d0.cross(d1).neg_sign() == Verdict::Yes
        }
        Segment::Bezier(b) => legs_turn_less_than_half(b.controls()),
        _ => true,
    }
}

/// A Bézier's tangent keeps within an open half turn: its control legs' directions are all
/// proved on the positive side of the bisector of the hull's extreme legs. A leg of zero length
/// is no direction and adds nothing to the tangent: an end handle collapsed on its end point
/// leaves the end's tangent the curve's limit there, the next non-zero leg (the derivative's
/// first non-vanishing order), so zero legs are skipped wherever they sit. A curve with every
/// leg zero is a point, not a curve, and is refused.
/// The extreme legs are picked by exact cross products, and the final dot test proves every
/// leg on the bisector's positive side, so a wrong pick can only refuse, never accept.
fn legs_turn_less_than_half(controls: &[Point2]) -> bool {
    let legs: Vec<(IP, bool)> = controls
        .windows(2)
        .map(|w| match w {
            [a, b] => (IP::exact(*b).sub(IP::exact(*a)), a == b),
            _ => (IP::exact(Point2::new(0.0, 0.0)), true),
        })
        .collect();
    let Some(&(d0, _)) = legs.iter().find(|&&(_, zero)| !zero) else {
        return false;
    };
    // the most clockwise and most counter-clockwise non-zero legs
    let (mut cw, mut ccw) = (d0, d0);
    for &(d, zero) in &legs {
        if zero {
            continue;
        }
        if cw.cross(d).neg_sign() == Verdict::Yes {
            cw = d;
        }
        if ccw.cross(d).pos() == Verdict::Yes {
            ccw = d;
        }
    }
    let u = cw
        .scale(Iv::exact(1.0).div(cw.norm2().sqrt()))
        .add(ccw.scale(Iv::exact(1.0).div(ccw.norm2().sqrt())));
    legs.iter()
        .all(|&(d, zero)| zero || u.dot(d).pos() == Verdict::Yes)
}

/// Why a general segment is degenerate at resolution `res`, if it is: an ellipse whose
/// semi-axes are not proved above the resolution, or whose ends are not proved within it of
/// the ellipse; a cubic whose tangent is not proved to turn less than a half turn.
pub(crate) fn degenerate(seg: &Segment, res: f64) -> Option<crate::error::Degenerate> {
    use crate::error::Degenerate;
    let ires = Iv::exact(res);
    match *seg {
        Segment::Ellipse {
            major,
            ratio,
            start,
            end,
            ..
        } => {
            let a = IP::exact(Point2::new(major.x, major.y)).norm2().sqrt();
            if greater(a, ires) != Verdict::Yes
                || greater(a * Iv::exact(ratio), ires) != Verdict::Yes
                || ratio.is_nan()
                || ratio <= 0.0
            {
                return Some(Degenerate::Radius);
            }
            let par = Param::of(seg);
            let res2 = ires.sq();
            for (s, q) in [(0.0, start), (1.0, end)] {
                let gap = par.point(Iv::exact(s)).sub(IP::exact(q)).norm2();
                if greater(res2, gap) != Verdict::Yes {
                    return Some(Degenerate::EndOffCircle);
                }
            }
            None
        }
        Segment::Cubic { .. } | Segment::Conic { .. } | Segment::Bezier(_) => {
            (!cubic_turns_less_than_half(seg)).then_some(Degenerate::Turns)
        }
        _ => None,
    }
}

/// The relative cross product below which two tangents at a joint are one direction.
pub(crate) const SMOOTH: f64 = 1e-9;

/// The angle kept clear of a half turn by a chain's tangent cone, radians.
const CONE_MARGIN: f64 = 1e-6;

/// Whether the joint from `a`'s end to `b`'s start is smooth: their tangents there point
/// the same way, the cross product of the unit tangents within `1e-9`.
#[must_use]
pub fn smooth_joint(a: &Segment, b: &Segment) -> bool {
    let (t, u) = (a.derivative_at(1.0), b.derivative_at(0.0));
    let (lt, lu) = (t.length(), u.length());
    if !(lt > 0.0 && lu > 0.0) {
        return false;
    }
    let cross = (t.x * u.y - t.y * u.x) / (lt * lu);
    let dot = t.x * u.x + t.y * u.y;
    cross.abs() <= SMOOTH && dot > 0.0
}

/// The angle, in degrees, within which the two tangents at a joint of one drawn curve are
/// one direction for a swept wall: the pin's `continuity_angle_tol` of 0.5 in
/// `p3::sweeps::joined_free_form` and `split` (`subdivide_at_discontinuity`,
/// `calculate_continuities`).
const WALL_JOINT_DEGREES: f64 = 0.5;

/// The relative gap within which two curvatures at a joint are one: the pin's
/// `evaluate_curve_continuity` G2 gap, `EFF_ZERO_SQRT / 10` times one plus the larger.
const CURVATURE_GAP: f64 = 1e-7;

/// Whether one swept wall goes on across the joint from `a`'s end to `b`'s start, where a
/// caller drew the two as one curve (`scx_make::extrude_joined`, `revolve_joined`). The pin's
/// `p3::sweeps::joined_free_form` (#26596), after `split`'s cut of the curve at every joint
/// short of C1 with matching curvature:
///
/// - the tangents must meet within [`WALL_JOINT_DEGREES`] (G1), else the joint is a corner
///   and is cut;
/// - two free-form pieces (a cubic or a polynomial Bézier, neither straight to rounding,
///   [`Segment::is_straight`]) go on as one wall at any G1 joint: the swept face is smooth
///   across it, and a profile of hundreds of Hermite pieces makes one wall, not hundreds;
/// - next to a line, an arc or any other rational piece the wall goes on only where the
///   curvature does too (G2, within [`CURVATURE_GAP`]): collinear lines, arcs of one circle.
///   Elsewhere the joint is cut, so a line still sweeps into a plane and an arc into a
///   cylinder.
///
/// A joint whose derivatives cannot be read is cut. `zone` is the resolution's zone, read
/// as the pin's body tolerance by [`Segment::is_straight`].
#[must_use]
pub fn one_wall_across(a: &Segment, b: &Segment, zone: f64) -> bool {
    let Some([(ta, sa, la), (tb, sb, lb)]) = wall_joint(a, b) else {
        return false;
    };
    let free_form = |s: &Segment| {
        matches!(s, Segment::Cubic { .. } | Segment::Bezier(_)) && !s.is_straight(zone)
    };
    if free_form(a) && free_form(b) {
        return true;
    }
    // signed curvature: the cross product of the first two derivatives over the speed cubed
    let curvature = |t: Vec2, s: Vec2, l: f64| (t.x * s.y - t.y * s.x) / (l * l * l);
    let (ka, kb) = (curvature(ta, sa, la), curvature(tb, sb, lb));
    let gap = CURVATURE_GAP * (1.0 + ka.abs().max(kb.abs()));
    (ka - kb).abs() <= gap
}

/// Whether one swept wall goes on across the joint from `a`'s end to `b`'s start where the two
/// are pieces of one segment ([`crate::SourceMap::goes_on`], PF6690): they meet at one point,
/// each with a speed there, their tangents one way ([`one_wall_across`]'s G1 rule). The
/// curvature is not asked. The cut is not the caller's, and a conic whose far end was moved by
/// `d` turns by up to `2 d / v^2` more or less at the cut (`v` its speed there), past
/// [`CURVATURE_GAP`] on a small ellipse.
#[must_use]
pub fn one_wall_over_cut(a: &Segment, b: &Segment) -> bool {
    a.end() == b.start() && wall_joint(a, b).is_some()
}

/// Whether one curve surely runs on across the joint from `a`'s end to `b`'s start (PF7381),
/// for pieces no caller drew as one curve. Read on the profile carried by each linear map of
/// `carried` (the images in space of its plane's axes, a sweep's sections; none for the profile
/// as it is), as a stretch enlarges a small turn or gap. In each, over the whole of the enclosures:
///
/// - the ends meet within `res` and both sides have a speed;
/// - the tangents point one way, the sine of their turn at most [`SMOOTH`] (`1e-9`);
/// - the signed curvatures agree within [`CURVATURE_GAP`], relative to one plus the larger.
///
/// The held numbers are taken as exact; what a conic's ends lose on the way to its angles is in
/// the enclosures ([`end_derivatives`]). A joint not shown to be smooth is not one curve's.
#[must_use]
pub fn surely_one_curve(a: &Segment, b: &Segment, res: Resolution, carried: &[[Vec3; 2]]) -> bool {
    let zone = Iv::exact(res.zone().mm());
    let gap = IP::exact(a.end()).sub(IP::exact(b.start()));
    let (Some(from), Some(to)) = (end_derivatives(a, true), end_derivatives(b, false)) else {
        return false;
    };
    let smooth = |map: &dyn Fn(IP) -> IP| {
        if greater(map(gap).norm2(), zone.sq()) != Verdict::No {
            return false;
        }
        let ([ta, sa], [tb, sb]) = (from.map(map), to.map(map));
        let (la, lb) = (ta.norm2().sqrt(), tb.norm2().sqrt());
        if la.pos() != Verdict::Yes || lb.pos() != Verdict::Yes {
            return false;
        }
        let turn = ta.cross(tb).div(la * lb);
        let (ka, kb) = (
            ta.cross(sa).div(la * la * la),
            tb.cross(sb).div(lb * lb * lb),
        );
        let most = CURVATURE_GAP * (1.0 + ka.0.mig().max(kb.0.mig()));
        // written so that a NaN fails
        ta.dot(tb).pos() == Verdict::Yes && turn.0.mag() <= SMOOTH && (ka - kb).0.mag() <= most
    };
    if carried.is_empty() {
        return smooth(&|v| v);
    }
    carried.iter().all(|&[x, y]| {
        // the images of the axes in a frame of their own plane, its first axis along `x`'s
        let dot = |u: Vec3, v: Vec3| {
            let at = |a: f64, b: f64| Iv::exact(a) * Iv::exact(b);
            at(u.x, v.x) + at(u.y, v.y) + at(u.z, v.z)
        };
        let (xx, xy, yy) = (dot(x, x), dot(x, y), dot(y, y));
        let area = xx * yy - xy * xy;
        if xx.pos() != Verdict::Yes || area.pos() != Verdict::Yes {
            return false;
        }
        let along = xx.sqrt();
        let (over, up) = (xy.div(along), area.sqrt().div(along));
        smooth(&|v| IP {
            x: v.x * along + v.y * over,
            y: v.y * up,
        })
    })
}

/// Enclosures of the first two derivatives of `s` at its end (`last`) or its start, in some
/// parameter that runs its way; `None` for a whole circle, which has no joint. An arc's and an
/// ellipse's are by its angle there, taken from the held end itself: the point of the ellipse
/// the end lies towards, as the segment is defined.
fn end_derivatives(s: &Segment, last: bool) -> Option<[IP; 2]> {
    let round = |ax: IP, bx: IP, cos: Iv, sin: Iv, sense: Sense| {
        let way = Iv::exact(sense.sign());
        let to = ax.scale(-sin).add(bx.scale(cos)).scale(way);
        [to, ax.scale(cos).add(bx.scale(sin)).neg()]
    };
    let held = |start: Point2, end: Point2| IP::exact(if last { end } else { start });
    match *s {
        Segment::Circle { .. } => None,
        Segment::Arc {
            centre,
            start,
            end,
            sense,
        } => {
            let c = IP::exact(centre);
            let reach = |q: Point2| IP::exact(q).sub(c).norm2().sqrt();
            let q = held(start, end).sub(c);
            let far = q.norm2().sqrt();
            if far.pos() != Verdict::Yes {
                return None;
            }
            // the radius is between those of the two ends
            let r = reach(start).hull(reach(end));
            let zero = Iv::exact(0.0);
            let (ax, bx) = (IP { x: r, y: zero }, IP { x: zero, y: r });
            Some(round(ax, bx, q.x.div(far), q.y.div(far), sense))
        }
        Segment::Ellipse {
            centre,
            major,
            ratio,
            start,
            end,
            sense,
        } => {
            let ax = IP::exact(Point2::new(major.x, major.y));
            let bx = ax.perp().scale(Iv::exact(ratio));
            let q = held(start, end).sub(IP::exact(centre));
            // `(cos, sin)` along `(q . ax, q . perp(ax) / ratio)`
            let (x, y) = (q.dot(ax), q.dot(ax.perp()).div(Iv::exact(ratio)));
            let far = (x.sq() + y.sq()).sqrt();
            if far.pos() != Verdict::Yes {
                return None;
            }
            Some(round(ax, bx, x.div(far), y.div(far), sense))
        }
        _ => {
            let at = Iv::exact(if last { 1.0 } else { 0.0 });
            let [first, second, ..] = Param::of(s).derivs(at);
            Some([first, second])
        }
    }
}

/// The first two derivatives and the speed either side of the joint from `a`'s end to `b`'s
/// start; `None` where they cannot be read, a speed is none, or the tangents are apart by more
/// than [`WALL_JOINT_DEGREES`].
fn wall_joint(a: &Segment, b: &Segment) -> Option<[(Vec2, Vec2, f64); 2]> {
    let (da, db) = (a.derivatives(1.0, 2)?, b.derivatives(0.0, 2)?);
    let (&[ta, sa], &[tb, sb]) = (da.as_slice(), db.as_slice()) else {
        return None;
    };
    let (la, lb) = (ta.length(), tb.length());
    if !(la > 0.0 && lb > 0.0 && la.is_finite() && lb.is_finite()) {
        return None;
    }
    // apart by more than the angle (or a NaN): a corner
    let dot = ta.x * tb.x + ta.y * tb.y;
    let least = fmath::cos(WALL_JOINT_DEGREES.to_radians()) * la * lb;
    (dot >= least).then_some([(ta, sa, la), (tb, sb, lb)])
}

/// Whether the joint from `a`'s end to `b`'s start is smooth for walls moved off the
/// segments along their left normals by at most `moved` (a taper's offset at its top):
/// [`smooth_joint`], or the unit tangents `t_a`, `t_b` there with `moved |t_a - t_b|`
/// within the resolution's zone.
///
/// `moved |t_a - t_b|` is the distance between the two walls' moved ends at the joint
/// (`moved |n_a - n_b|`, the normals turned from the tangents alike): the gap a corner
/// rule would fill, at its widest at the top. Read as smooth, the walls share the seam
/// along the bisector `n` of their normals, and each wall's moved end stands
/// `moved |n_a - n| = moved |t_a - t_b| / (2 cos(theta / 4))` from it: at most `0.55` of the
/// zone for any turn `theta` the rule admits (under a quarter turn, the tangents' dot
/// product positive), about half of it for a small one. That is within the resolution, so
/// the turn is one the resolution cannot tell from none, and no corner is built in it. The
/// pin's `add_corner` (`curve/composite_curve/p2.rs`) adds no corner where the moved ends
/// are within its section tolerance (twice the zone) of each other, which would leave a
/// wall up to the zone from the shared seam; this rule keeps the gap itself within the zone.
/// Two lines read only [`smooth_joint`]: their moved lines' meet is exact at any turn, so
/// their corner is built there. So does a `moved` that is not finite.
#[must_use]
pub fn smooth_joint_moved(a: &Segment, b: &Segment, moved: f64, res: Resolution) -> bool {
    if smooth_joint(a, b) {
        return true;
    }
    if matches!((a, b), (Segment::Line { .. }, Segment::Line { .. })) {
        return false;
    }
    let (t, u) = (a.derivative_at(1.0), b.derivative_at(0.0));
    let (lt, lu) = (t.length(), u.length());
    if !(lt > 0.0 && lu > 0.0 && moved.is_finite()) {
        return false;
    }
    let gap = fmath::hypot(t.x / lt - u.x / lu, t.y / lt - u.y / lu);
    t.x * u.x + t.y * u.y > 0.0 && moved.abs() * gap <= res.zone().mm()
}

/// What [`walls_apart`] proved.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum Clearance {
    /// No two moved segments meet but at their shared joints.
    Apart,
    /// The moved walls of the two segments were not proved apart (equal for one segment
    /// whose moved pieces were not proved apart from each other).
    Undecided {
        /// The two segments.
        between: [SegmentRef; 2],
    },
}

/// One segment's place for [`walls_apart`].
struct Slot {
    seg: Segment,
    at: SegmentRef,
    param: Param,
    /// Its chain (a run of smooth joints) and its position along it.
    chain: usize,
    pos: usize,
    /// For a line, the two ends of its wall at the full offset, as given ([`MovedLine`]).
    ends: Option<[Point2; 2]>,
    /// Whether it is a line that meets another line at a corner, where its moved end runs past
    /// its normal to the meet: with no [`Self::ends`] its wall has no box.
    past_normal: bool,
    /// The part of its moved curve its wall is ruled to, `[0, 1]` unless a closing corner
    /// cuts it ([`CornerCut::Closing`]): its section over `[s0, s1]` then lies between the
    /// piece and the moved curve over the affine image of `[s0, s1]` in this range.
    top: (f64, f64),
}

impl Slot {
    /// The affine image of `s` in the slot's ruled range.
    fn mapped(&self, s: f64) -> f64 {
        let (b, e) = self.top;
        b + s * (e - b)
    }

    /// The parameters whose tangents the sections over `[s0, s1]` of a wall at a cut corner turn
    /// through: the piece's and its ruled image's.
    fn turned(&self, s0: f64, s1: f64) -> (f64, f64) {
        (s0.min(self.mapped(s0)), s1.max(self.mapped(s1)))
    }
}

/// The run of an ellipse arc's drafted wall: the angles between which its ellipse is taken, `t`
/// rising along the wall, at the ellipse's own angle `sense t`. The wall's net runs in the
/// quarter-arc parameter of `t`, its pieces the quarters between the ellipse's axes. Chosen once
/// from the segment as given, by the taper, which drafts a descending wall over the run
/// [`Self::reversed`] and gives the clearance the same run.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct EllipseRun {
    /// Whether the ellipse's own angle rises along the run.
    pub sense: Sense,
    /// The run's first and last `t`, the first the lesser.
    pub ends: [f64; 2],
}

impl EllipseRun {
    /// The same angles run backward: to the bit, the negatives in the other order.
    #[must_use]
    pub const fn reversed(self) -> Self {
        let [a, b] = self.ends;
        Self {
            sense: self.sense.reversed(),
            ends: [-b, -a],
        }
    }
}

/// How a taper moves a sharp corner that is not two lines meeting, for [`walls_apart_cut`]:
/// the pin's offset method (`CreateTaperExtrude` with its trimmed offsets, PF1473).
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum CornerCut {
    /// The moved segments cross: the segment ending at the joint, `at`, is ruled to its moved
    /// curve over `[0, end]`, the next segment to its moved curve over `[start, 1]` (both
    /// segments' own parameters), so the two walls share the straight seam from the joint to
    /// the crossing.
    Closing {
        /// The segment ending at the joint.
        at: SegmentRef,
        /// Where the first moved curve is cut.
        end: f64,
        /// Where the next moved curve is cut.
        start: f64,
        /// The run each of the two walls is drafted over, along its segment: of every ellipse
        /// arc, and of nothing else.
        runs: [Option<EllipseRun>; 2],
    },
    /// The moved segments cross, and at every height up to the full offset the two walls'
    /// sections are cut where the segments moved to that height cross, the crossings one
    /// curve from the joint that climbs all the way (the caller's to prove,
    /// [`moved_crossing`]): each wall is
    /// its segment's own, trimmed by its neighbour (row `PF8846`). Every section of either is
    /// then part of its segment moved to that height, so it lies in the uncut wall's
    /// enclosure, keeps its segment's tangents, and starts or ends at the crossing: in the
    /// corner's cell the two sections and the joint between them are one path monotone
    /// along the cell's direction, which meets itself nowhere.
    Trimmed {
        /// The segment ending at the joint.
        at: SegmentRef,
    },
    /// The moved segments part: each wall is its segment's own, and the gap between their
    /// moved ends is closed by the two walls' tangent planes, which meet at `meet` at the
    /// full offset (the meet of the moved end tangents).
    Gap {
        /// The segment ending at the joint.
        at: SegmentRef,
        /// The moved end tangents' meet at the full offset.
        meet: Point2,
    },
}

impl CornerCut {
    const fn at(&self) -> SegmentRef {
        match *self {
            Self::Closing { at, .. } | Self::Trimmed { at } | Self::Gap { at, .. } => at,
        }
    }
}

/// A line's wall at the full offset, for [`walls_apart_cut`]: the plane between the line and the
/// straight run between two points, which are the ends as the taper stores them, whatever the
/// rounding of the corner they were solved for (PF8650).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct MovedLine {
    /// The line.
    pub at: SegmentRef,
    /// Its start and its end at the full offset.
    pub ends: [Point2; 2],
}

/// Whether the walls of a cut corner, slot `a` over `[s0, 1]` and slot `c` over `[0, s1]`, are
/// proved to meet only on their seam: a path along the two through the joint keeps its
/// tangents, and the tangents of every section of their walls (each a positive sum of the
/// piece's and its ruled image's, [`Slot::turned`]), within an open half turn, so every
/// section is monotone along one direction, whichever it is, and the two meet only where they
/// join. Asked pair by pair, each with a direction of its own: about the joint's own bisector
/// alone a curve is followed a little way, and none of it where the cut leaves only the part of
/// its moved curve past that (PF8650).
fn cut_corner_ahead(slots: &[Slot], (a, s0): (usize, f64), (c, s1): (usize, f64)) -> bool {
    let (Some(sa), Some(sc)) = (slots.get(a), slots.get(c)) else {
        return false;
    };
    let mut dirs = Vec::new();
    let (t0, t1) = sa.turned(s0, 1.0);
    tangent_cone(&sa.param, t0, t1, &mut dirs);
    let (t0, t1) = sc.turned(0.0, s1);
    tangent_cone(&sc.param, t0, t1, &mut dirs);
    within_half_turn(&dirs)
}

/// A curve's one crossing with a line as both are moved ([`moved_crossing`]), over the range
/// asked.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct MovedCrossing {
    /// A lower bound of the sine of the angle between the two.
    pub sine: f64,
    /// A lower bound of the length of the curve's derivative over the range asked alone, by the
    /// parameter that runs over that range from 0 to 1.
    pub speed: f64,
}

/// The pieces a curve's tangents are enclosed over in [`moved_crossing`].
const SINE_PIECES: u32 = 16;

/// A sharp corner of `curve` and `line` whose moved segments cross ([`CornerCut::Trimmed`], row
/// `PF8846`): the proof that they cross at every offset from 0 to `offset` (to the left of both)
/// exactly once over `curve`'s parameters from the joint to `past`, given that no offset of
/// `curve` there folds. `from_start`: the joint is `curve`'s start. `None` where it is not
/// proved.
///
/// The height of the moved curve's point over the moved line, `n . (p(s) - joint) + d (n . n(s) - 1)`
/// (`n` the line's left normal, `n(s)` the curve's, `d` the offset), is on the outer side at the
/// joint for every `d` but 0, since the two tangents differ. Its derivative along the moved curve,
/// by arc length, is the sine, of one sign over the whole range; and at `past` it is on the inner
/// side for 0 and for `offset`, so, linear in `d`, for all between. A point of the moved curve
/// `e` off the moved line therefore lies within `e / sine` of the crossing, along the curve.
#[must_use]
pub fn moved_crossing(
    curve: &Segment,
    from_start: bool,
    past: f64,
    line: &Segment,
    offset: f64,
) -> Option<MovedCrossing> {
    let joint = if from_start {
        curve.start()
    } else {
        curve.end()
    };
    let beside = if from_start { line.end() } else { line.start() };
    let from = if from_start { 0.0 } else { 1.0 };
    let inside = (0.0..=1.0).contains(&past) && past != from;
    if !matches!(line, Segment::Line { .. }) || joint != beside || !inside || offset == 0.0 {
        return None;
    }
    let param = Param::of(curve);
    let along = IP::exact(line.end()).sub(IP::exact(line.start()));
    let normal = along.perp().scale(Iv::exact(1.0).div(along.norm2().sqrt()));
    // inward, the height over the line goes to the offset's side
    let side = Iv::exact(offset.signum());
    let inward = side * Iv::exact(if from_start { 1.0 } else { -1.0 });
    let (mut least, mut speed) = (f64::INFINITY, f64::INFINITY);
    for k in 0..SINE_PIECES {
        let at = |k: u32| from + (past - from) * f64::from(k) / f64::from(SINE_PIECES);
        let (a, b) = (
            at(k),
            if k + 1 == SINE_PIECES {
                past
            } else {
                at(k + 1)
            },
        );
        let d = param.deriv(Iv(Ivl::new(a.min(b), a.max(b))));
        let length = d.norm2().sqrt();
        speed = speed.min(length.0.lo);
        let sine = (inward * normal.dot(d)).div(length);
        least = least.min(sine.0.lo);
    }
    if !(least > 0.0 && least.is_finite() && speed > 0.0) {
        return None;
    }
    let s = Iv::exact(past);
    let d = param.deriv(s);
    let turned = normal.dot(d.perp()).div(d.norm2().sqrt()) - Iv::exact(1.0);
    let still = normal.dot(param.point(s).sub(IP::exact(joint)));
    let moved = still + Iv::exact(offset) * turned;
    let within = [still, moved]
        .iter()
        .all(|&x| (side * x).pos() == Verdict::Yes);
    within.then_some(MovedCrossing { sine: least, speed })
}

/// Whether every segment of `region`, each point `p` moved to `p + v offset n(p)` for `v`
/// in `[0, 1]` (`n` the unit left normal; at a corner of two lines, the moved lines' meet)
/// and so by at most `reach` (a taper's largest joint travel over its heights, at least
/// `|offset|`), is proved not to meet
/// another, or another part of itself, but at a shared joint, given that no moved segment
/// folds (the fold check of each wall, and a moved arc's radius above zero, are the
/// caller's).
///
/// By subdivision of pairs of pieces: a pair passes when their boxes are proved more than
/// `2 reach` plus the resolution apart, or the boxes swept by their moved points (the box
/// plus `[0, 1] offset` times the enclosure of its normals; for a line, the box of the
/// piece and of its part of the straight run between its two moved ends as given, PF8650) are proved more than the resolution apart; when both are one line or arc;
/// when they are two
/// lines meeting at a corner; or when they lie on one run of smooth joints and the tangents
/// over the run from one to the other keep within an open half turn (a direction `w` with
/// `T·w > 0` along it: the run and every unfolded offset of it are monotone along `w`, so
/// none meets itself). The tangent test is in floating point with a margin of `1e-6`
/// radians. A pair still undecided after [`MAX_PIECE_PAIRS`] pieces, or when its pieces are
/// a sixteenth of the resolution, is reported [`Clearance::Undecided`].
#[must_use]
pub fn walls_apart(region: &Region, offset: f64, reach: f64) -> Clearance {
    walls_apart_cut(region, offset, reach, &[], &[])
}

/// [`walls_apart`] for a taper whose sharp corners other than two lines meeting are moved as
/// `cuts` says (the pin's offset method, PF1473): at each such corner the two walls are
/// proved to meet only on their seam as far as they turn less than half round
/// ([`cut_corner_ahead`]), a wall
/// ruled to a cut moved curve is enclosed between its piece and the moved curve over the
/// piece's image, and a gap's two tangent-plane faces (within the box of the joint, the two
/// moved ends and the meet) are proved apart from every other piece and from each other.
/// A line's wall is read between the line and its moved ends as `lines` gives them, the ends
/// that are built; a line not in `lines` is held by its distance from the others where it meets
/// another line.
/// A corner whose walls turn half round at the joint is [`Clearance::Undecided`] between its segments.
#[must_use]
pub fn walls_apart_cut(
    region: &Region,
    offset: f64,
    reach: f64,
    cuts: &[CornerCut],
    lines: &[MovedLine],
) -> Clearance {
    let res = region.resolution().zone().mm();
    let mut slots: Vec<Slot> = Vec::new();
    let mut chains: Vec<(Vec<usize>, bool)> = Vec::new();
    let mut corners: Vec<[usize; 2]> = Vec::new();
    let loops = core::iter::once((LoopId::Outer, region.outer())).chain(
        region
            .holes()
            .iter()
            .enumerate()
            .map(|(i, l)| (LoopId::Hole(i), l)),
    );
    for (in_loop, lp) in loops {
        let segs = lp.segments();
        let n = segs.len();
        let first = slots.len();
        // Joint `j` runs from segment `j` to the next.
        let next = |j: usize| (j + 1) % n;
        let smooth: Vec<bool> = segs
            .iter()
            .zip(segs.iter().cycle().skip(1))
            .map(|(a, b)| smooth_joint_moved(a, b, offset, region.resolution()))
            .collect();
        // Chains start after a corner (anywhere when every joint is smooth).
        let start = smooth.iter().position(|&s| !s).map_or(0, next);
        let cyclic = smooth.iter().all(|&s| s);
        let mut chain: Vec<usize> = Vec::new();
        let mut order = vec![(0, 0); n];
        for k in 0..n {
            let j = (start + k) % n;
            if let Some(o) = order.get_mut(j) {
                *o = (chains.len(), chain.len());
            }
            chain.push(first + j);
            if smooth.get(j) == Some(&false) {
                chains.push((core::mem::take(&mut chain), false));
                if let (Some(Segment::Line { .. }), Some(Segment::Line { .. })) =
                    (segs.get(j), segs.get(next(j)))
                {
                    corners.push([first + j, first + next(j)]);
                }
            }
        }
        if !chain.is_empty() {
            chains.push((chain, cyclic));
        }
        for ((j, seg), &(chain, pos)) in segs.iter().enumerate().zip(&order) {
            slots.push(Slot {
                seg: *seg,
                at: SegmentRef {
                    in_loop,
                    segment: j,
                },
                param: Param::of(seg),
                chain,
                pos,
                ends: lines
                    .iter()
                    .find(|l| l.at.in_loop == in_loop && l.at.segment == j)
                    .map(|l| l.ends),
                past_normal: false,
                top: (0.0, 1.0),
            });
        }
    }
    for &k in corners.iter().flatten() {
        if let Some(s) = slots.get_mut(k) {
            s.past_normal = true;
        }
    }
    // Each cut corner: its two slots and cut ranges; a gap's faces' box.
    let mut gaps: Vec<(usize, usize, IP)> = Vec::new();
    let mut ends: Vec<(usize, usize)> = Vec::with_capacity(cuts.len());
    for cut in cuts {
        let at = cut.at();
        let Some(a) = slots.iter().position(|s| s.at == at) else {
            return Clearance::Undecided { between: [at, at] };
        };
        let len = match at.in_loop {
            LoopId::Outer => region.outer().segments().len(),
            LoopId::Hole(h) => region.holes().get(h).map_or(0, |l| l.segments().len()),
        };
        let next = SegmentRef {
            in_loop: at.in_loop,
            segment: (at.segment + 1) % len.max(1),
        };
        let Some(c) = slots.iter().position(|s| s.at == next) else {
            return Clearance::Undecided {
                between: [at, next],
            };
        };
        ends.push((a, c));
        match *cut {
            CornerCut::Closing {
                end, start, runs, ..
            } => {
                for (k, set_end, run) in [(a, true, runs[0]), (c, false, runs[1])] {
                    if let Some(sl) = slots.get_mut(k) {
                        // an arc's wall is ruled from its rows (PF1722), an ellipse arc's from
                        // its net's (PF7703): its section over `[s0, s1]` joins the rows'
                        // points there, so the slot reads the rows' parameter, not the angle's
                        let rows = match sl.seg {
                            Segment::Arc { .. } => Param::pieces_of(&sl.seg),
                            Segment::Ellipse { .. } => {
                                run.and_then(|r| Param::quarters_of(&sl.seg, &r))
                            }
                            _ => Some(sl.param),
                        };
                        let Some(param) = rows else {
                            return Clearance::Undecided {
                                between: [at, next],
                            };
                        };
                        sl.param = param;
                        if set_end {
                            sl.top.1 = end;
                        } else {
                            sl.top.0 = start;
                        }
                    }
                }
            }
            // each wall whole: no ruled range to read
            CornerCut::Trimmed { .. } => {}
            CornerCut::Gap { meet, .. } => {
                let (Some(sa), Some(sc)) = (slots.get(a), slots.get(c)) else {
                    return Clearance::Undecided {
                        between: [at, next],
                    };
                };
                let joint = sa.param.enclose(1.0, 1.0);
                let moved = |s: &Slot, t: f64| {
                    let d = s.param.deriv(Iv::exact(t));
                    let l = d.norm2().sqrt();
                    joint.add(d.perp().scale(Iv::exact(offset).div(l)))
                };
                let b = [moved(sa, 1.0), moved(sc, 0.0), IP::exact(meet)]
                    .iter()
                    .fold(joint, |h, q| box_hull(&h, q));
                gaps.push((a, c, b));
            }
        }
    }
    for &(a, c) in &ends {
        if !cut_corner_ahead(&slots, (a, 1.0), (c, 0.0)) {
            let at = |k: usize| slots.get(k).map(|x| x.at);
            return match (at(a), at(c)) {
                (Some(x), Some(y)) => Clearance::Undecided { between: [x, y] },
                _ => Clearance::Undecided {
                    between: [SegmentRef {
                        in_loop: LoopId::Outer,
                        segment: 0,
                    }; 2],
                },
            };
        }
    }
    let gap = Iv::exact(2.0 * reach + res);
    let ires = Iv::exact(res);
    for (i, a) in slots.iter().enumerate() {
        for (j, b) in slots.iter().enumerate().skip(i) {
            let simple = matches!(
                a.seg,
                Segment::Line { .. } | Segment::Arc { .. } | Segment::Circle { .. }
            ) && a.top == (0.0, 1.0);
            if (i == j && simple) || corners.iter().any(|c| *c == [i, j] || *c == [j, i]) {
                continue;
            }
            let pair = Pair {
                ids: [i, j],
                chains: &chains,
                slots: &slots,
                ends: &ends,
            };
            if !pair_apart(a, b, &pair, [gap, Iv::exact(offset)], res) {
                return Clearance::Undecided {
                    between: [a.at, b.at],
                };
            }
        }
    }
    for (g, &(ga, gc, tri)) in gaps.iter().enumerate() {
        for (k, s) in slots.iter().enumerate() {
            if !piece_clear(&slots, k, &tri, (ga, gc), [gap, Iv::exact(offset)], res) {
                return Clearance::Undecided {
                    between: [slots.get(ga).map_or(s.at, |x| x.at), s.at],
                };
            }
        }
        for &(oa, _, other) in gaps.iter().skip(g + 1) {
            if !boxes_apart(&tri, &other, ires) {
                let at = |k: usize| slots.get(k).map(|x| x.at);
                if let (Some(x), Some(y)) = (at(ga), at(oa)) {
                    return Clearance::Undecided { between: [x, y] };
                }
            }
        }
    }
    Clearance::Apart
}

/// The smallest box holding both.
fn box_hull(a: &IP, b: &IP) -> IP {
    IP {
        x: a.x.hull(b.x),
        y: a.y.hull(b.y),
    }
}

/// What [`pair_apart`] reads besides the two slots: their indices, the chains, every slot
/// and the cut corners' slots.
struct Pair<'a> {
    ids: [usize; 2],
    chains: &'a [(Vec<usize>, bool)],
    slots: &'a [Slot],
    ends: &'a [(usize, usize)],
}

/// The box holding every section over `[s0, s1]` of the slot's wall: the swept box of its
/// moved points, and where its wall is ruled to a cut moved curve, that box met with the
/// swept box of the image piece (`None` where the tangent's enclosure reaches zero). A line
/// is ruled to the straight piece between its two moved ends, so its section lies between the
/// piece and the like part of that one (`None` at a corner of two lines whose ends are not given).
fn wall_box(s: &Slot, (s0, s1): (f64, f64), b: &IP, offset: Iv) -> Option<IP> {
    if let Some([q0, q1]) = s.ends {
        let moved = |t: f64| {
            let t = Iv::exact(t);
            let from = IP::exact(q0).scale(Iv::exact(1.0) - t);
            from.add(IP::exact(q1).scale(t))
        };
        return Some(box_hull(b, &box_hull(&moved(s0), &moved(s1))));
    }
    if s.past_normal {
        return None;
    }
    if s.top == (0.0, 1.0) {
        return swept_box(&s.param, (s0, s1), b, offset);
    }
    let (m0, m1) = (s.mapped(s0), s.mapped(s1));
    let mb = s.param.enclose(m0, m1);
    let moved = swept_box(&s.param, (m0, m1), &mb, offset)?;
    Some(box_hull(b, &moved))
}

/// Every piece of slot `k` is proved apart from a gap's faces' box `tri`: its box more than
/// `gap` away, its wall's box more than the resolution away, or, for the gap's own slots
/// `(ga, gc)`, by [`cut_corner_ahead`] from the piece to the joint.
fn piece_clear(
    slots: &[Slot],
    k: usize,
    tri: &IP,
    (ga, gc): (usize, usize),
    [gap, offset]: [Iv; 2],
    res: f64,
) -> bool {
    let small = res / 16.0;
    let ires = Iv::exact(res);
    let Some(s) = slots.get(k) else {
        return false;
    };
    let mut stack = vec![(0.0, 1.0)];
    let mut count = 0usize;
    while let Some((s0, s1)) = stack.pop() {
        count += 1;
        if count > MAX_PIECE_PAIRS {
            return false;
        }
        let b = s.param.enclose(s0, s1);
        if boxes_apart(&b, tri, gap) {
            continue;
        }
        if let Some(w) = wall_box(s, (s0, s1), &b, offset)
            && boxes_apart(&w, tri, ires)
        {
            continue;
        }
        if (k == ga && cut_corner_ahead(slots, (ga, s0), (gc, 0.0)))
            || (k == gc && cut_corner_ahead(slots, (ga, 1.0), (gc, s1)))
        {
            continue;
        }
        if width(&b) < small {
            return false;
        }
        let m = s0 + 0.5 * (s1 - s0);
        if m <= s0 || m >= s1 {
            return false;
        }
        stack.push((s0, m));
        stack.push((m, s1));
    }
    true
}

fn pair_apart(a: &Slot, b: &Slot, pair: &Pair<'_>, [gap, offset]: [Iv; 2], res: f64) -> bool {
    let Pair {
        ids: [i, j],
        chains,
        slots,
        ends,
    } = *pair;
    let small = res / 16.0;
    let ires = Iv::exact(res);
    let mut stack = vec![((0.0, 1.0), (0.0, 1.0))];
    let mut count = 0usize;
    while let Some(((a0, a1), (b0, b1))) = stack.pop() {
        count += 1;
        if count > MAX_PIECE_PAIRS {
            return false;
        }
        let ba = a.param.enclose(a0, a1);
        let bb = b.param.enclose(b0, b1);
        if boxes_apart(&ba, &bb, gap) {
            continue;
        }
        let sa = wall_box(a, (a0, a1), &ba, offset);
        let sb = wall_box(b, (b0, b1), &bb, offset);
        if let (Some(sa), Some(sb)) = (sa, sb)
            && boxes_apart(&sa, &sb, ires)
        {
            continue;
        }
        if ends.iter().any(|&(ea, ec)| {
            ((ea, ec) == (i, j) && cut_corner_ahead(slots, (i, a0), (j, b1)))
                || ((ea, ec) == (j, i) && cut_corner_ahead(slots, (j, b0), (i, a1)))
        }) {
            continue;
        }
        if a.chain == b.chain && chained(a, (a0, a1), b, (b0, b1), chains, slots) {
            continue;
        }
        let (wa, wb) = (width(&ba), width(&bb));
        if wa.max(wb) < small {
            return false;
        }
        if wa >= wb {
            let m = a0 + 0.5 * (a1 - a0);
            if m <= a0 || m >= a1 {
                return false;
            }
            stack.push(((a0, m), (b0, b1)));
            stack.push(((m, a1), (b0, b1)));
        } else {
            let m = b0 + 0.5 * (b1 - b0);
            if m <= b0 || m >= b1 {
                return false;
            }
            stack.push(((a0, a1), (b0, m)));
            stack.push(((a0, a1), (m, b1)));
        }
    }
    true
}

/// The box `b` of the piece over `[s0, s1]` plus `[0, 1] offset` times the enclosure of its
/// unit left normals; `None` where the tangent's enclosure reaches zero.
fn swept_box(par: &Param, (s0, s1): (f64, f64), b: &IP, offset: Iv) -> Option<IP> {
    let d = par.deriv(Iv(Ivl::new(s0, s1)));
    let len = (d.x.sq() + d.y.sq()).sqrt();
    if len.0.lo <= 0.0 {
        return None;
    }
    let zero = Iv::exact(0.0);
    let (nx, ny) = ((zero - d.y).div(len), d.x.div(len));
    Some(IP {
        x: b.x + (nx * offset).hull(zero),
        y: b.y + (ny * offset).hull(zero),
    })
}

/// The two pieces lie on one chain and a path along it from one to the other keeps its
/// tangents within an open half turn.
fn chained(
    a: &Slot,
    (a0, a1): (f64, f64),
    b: &Slot,
    (b0, b1): (f64, f64),
    chains: &[(Vec<usize>, bool)],
    slots: &[Slot],
) -> bool {
    let Some((chain, cyclic)) = chains.get(a.chain) else {
        return false;
    };
    let m = chain.len();
    // The runs `(position, from, to)` forward along the chain from `(p0, s0)` to `(p1, s1)`,
    // round its end when `p1` is not after `p0`.
    let path = |(p0, s0): (usize, f64), (p1, s1): (usize, f64)| -> Vec<(usize, f64, f64)> {
        let mut out = vec![(p0, s0, 1.0)];
        let mut p = (p0 + 1) % m;
        while p != p1 {
            if out.len() > m {
                return Vec::new();
            }
            out.push((p, 0.0, 1.0));
            p = (p + 1) % m;
        }
        out.push((p1, 0.0, s1));
        out
    };
    let mut paths = Vec::new();
    if a.pos == b.pos {
        paths.push(vec![(a.pos, a0.min(b0), a1.max(b1))]);
        if *cyclic {
            paths.push(path((a.pos, a0.max(b0)), (a.pos, a1.min(b1))));
        }
    } else {
        let (lo, hi) = if a.pos < b.pos {
            ((a.pos, a0, a1), (b.pos, b0, b1))
        } else {
            ((b.pos, b0, b1), (a.pos, a0, a1))
        };
        paths.push(path((lo.0, lo.1), (hi.0, hi.2)));
        if *cyclic {
            paths.push(path((hi.0, hi.1), (lo.0, lo.2)));
        }
    }
    paths.iter().any(|runs| {
        !runs.is_empty() && {
            let mut dirs = Vec::new();
            for &(p, s0, s1) in runs {
                if let Some(slot) = chain.get(p).and_then(|&k| slots.get(k)) {
                    tangent_cone(&slot.param, s0, s1, &mut dirs);
                }
            }
            within_half_turn(&dirs)
        }
    })
}

/// Directions whose positive cone holds every tangent of the piece over `[s0, s1]`, in order
/// along it.
fn tangent_cone(par: &Param, s0: f64, s1: f64, out: &mut Vec<(f64, f64)>) {
    let mid = |v: IP| (v.x.0.mid(), v.y.0.mid());
    match *par {
        Param::Line { d, .. } => out.push(mid(d)),
        Param::Conic { sweep, .. } => {
            // Steps of at most a quarter turn of the parameter: the hodograph's arc over
            // one lies in the cone of its ends.
            let sw = sweep.0.mid().abs() * (s1 - s0);
            let n = (sw / (0.5 * core::f64::consts::PI)).ceil().max(1.0);
            let steps = n as usize;
            for k in 0..=steps {
                let s = s0 + (s1 - s0) * (k as f64) / n;
                out.push(mid(par.deriv(Iv::exact(s))));
            }
        }
        Param::Cubic { p } => {
            let pm = |q: IP| Point2::new(q.x.0.mid(), q.y.0.mid());
            let q = [pm(p[0]), pm(p[1]), pm(p[2]), pm(p[3])];
            let h = [
                (q[1].x - q[0].x, q[1].y - q[0].y),
                (q[2].x - q[1].x, q[2].y - q[1].y),
                (q[3].x - q[2].x, q[3].y - q[2].y),
            ];
            // The hodograph's quadratic blossom at (x, y).
            let blossom = |x: f64, y: f64| {
                let w = [(1.0 - x) * (1.0 - y), (1.0 - x) * y + x * (1.0 - y), x * y];
                (
                    w[0] * h[0].0 + w[1] * h[1].0 + w[2] * h[2].0,
                    w[0] * h[0].1 + w[1] * h[1].1 + w[2] * h[2].1,
                )
            };
            out.push(blossom(s0, s0));
            out.push(blossom(s0, s1));
            out.push(blossom(s1, s1));
        }
        Param::Pieces { .. } | Param::Quarters { .. } => {
            // each piece a conic arc of at most a quarter turn: the cone of its part's end
            // tangents, piece after piece along it
            for (piece, local) in par.pieces_over(Iv(Ivl::new(s0, s1))) {
                tangent_cone(&piece, local.0.lo, local.0.hi, out);
            }
        }
        Param::Bernstein { n: 2, .. } | Param::Quarter { .. } => {
            // a conic arc in its triangle turns one way, less than a half turn: the cone of
            // its end tangents holds every tangent between
            out.push(mid(par.deriv(Iv::exact(s0))));
            out.push(mid(par.deriv(Iv::exact(s1))));
        }
        Param::Bernstein { n, p, .. } => {
            // a polynomial Bézier (weights 1): the piece's control legs, by de Casteljau
            // at `s0` then at the rest of the way to `s1`, hold its hodograph
            let piece = sub_bezier(p.get(..=n).unwrap_or(&p), s0, s1);
            for w in piece.windows(2) {
                if let [a, b] = w {
                    out.push((b.x - a.x, b.y - a.y));
                }
            }
        }
    }
}

/// The directions, each within a half turn of the one before, keep within an open half
/// turn less the margin: their unwrapped angles span less than `π - 1e-6`.
fn within_half_turn(dirs: &[(f64, f64)]) -> bool {
    let mut prev: Option<(f64, f64)> = None;
    let (mut cum, mut lo, mut hi) = (0.0_f64, 0.0_f64, 0.0_f64);
    for &(x, y) in dirs {
        if x == 0.0 && y == 0.0 {
            continue;
        }
        if let Some((px, py)) = prev {
            cum += fmath::atan2(px * y - py * x, px * x + py * y);
            lo = lo.min(cum);
            hi = hi.max(cum);
        }
        prev = Some((x, y));
    }
    prev.is_some() && hi - lo < core::f64::consts::PI - CONE_MARGIN
}

/// The share of its control triangle's area that a conic arc of middle weight `w` (above 0;
/// end weights 1) cuts off its chord: `f(w) = w (w - acosh(w) / sqrt(w^2 - 1)) / (w^2 - 1)`
/// above 1, 2/3 at 1 (a parabola's segment), and below 1 its continuation
/// `w (acos(w) / s - w) / s^2`, `s = sqrt(1 - w^2)` (an ellipse's arc, PF1614). The one
/// place it is worked out (the area moments in `segment_measure` read it too, through
/// [`conic_share_lift`]).
pub(crate) fn conic_share(w: f64) -> f64 {
    conic_share_lift(w).0
}

/// `c_2 .. c_13` of [`conic_share_lift`]'s series, `c_k = C(2k, k) / (4^k (2k + 1))`.
const SHARE_SERIES: [f64; 12] = [
    3.0 / 40.0,
    5.0 / 112.0,
    35.0 / 1152.0,
    63.0 / 2816.0,
    231.0 / 13312.0,
    143.0 / 10240.0,
    6435.0 / 557_056.0,
    12155.0 / 1_245_184.0,
    46189.0 / 5_505_024.0,
    88179.0 / 12_058_624.0,
    676_039.0 / 104_857_600.0,
    1_300_075.0 / 226_492_416.0,
];

/// The share `f` of its control triangle's area that a conic arc of middle weight `w` (above
/// 0; end weights 1) cuts off its chord, and the centroid's lift: in the standard frame (ends `(-1, 0)`, `(1, 0)`,
/// apex `(0, 1)`, the triangle's area 1) the region between the arc and its chord has area
/// `f` and first moment about the chord `m = (f - 2/3) / k`, `k = 1 - 1 / w^2`; the lift is
/// `m / f`, how far up the median from the chord's middle to the apex the centroid lies.
///
/// Error: with `r^2 = w^2 - 1` (either sign), `f = w (1 / (w + 1) + 1/6 - r^2 T)` and
/// `m = w^2 (1 / (2 (w + 1)) + 1/6 - w (w + 1) T) / (w + 1)`, where
/// `T = sum_(k>=2) (-1)^k c_k r^(2k-4)` and `c_k = C(2k, k) / (4^k (2k + 1))`: no cancellation
/// as `w -> 1`. For `|r^2| < 1/20` the series is cut after `c_13` ([`SHARE_SERIES`]); the
/// first term left out is below `c_14 / 20^12 < 2e-18`, so each is within a few ulps. Outside,
/// the closed forms lose at most `3 eps / |r^2| < 7e-15` relatively to the cancellation in
/// `w - acosh(w) / r` (or `acos(w) / s - w`), and `f - 2/3` (above `|r^2| / 5` there) loses
/// at most `5e-13` relatively more, so the lift is within 1e-13. Checked against 45-digit
/// truths on both sides of each switch (tests `conic_held`).
#[must_use]
pub fn conic_share_lift(w: f64) -> (f64, f64) {
    let r2 = (w - 1.0) * (w + 1.0);
    let k = r2 / (w * w);
    if r2.abs() < 0.05 {
        let t = SHARE_SERIES.iter().rev().fold(0.0, |acc, &c| c - r2 * acc);
        let f = w * (1.0 / (w + 1.0) + 1.0 / 6.0 - r2 * t);
        let m = w * w * (0.5 / (w + 1.0) + 1.0 / 6.0 - w * (w + 1.0) * t) / (w + 1.0);
        (f, m / f)
    } else {
        let f = if r2 > 0.0 {
            let root = r2.sqrt();
            w * (w - fmath::acosh(w) / root) / r2
        } else {
            let s2 = -r2;
            w * (fmath::acos(w) / s2.sqrt() - w) / s2
        };
        (f, (f - 2.0 / 3.0) / k / f)
    }
}

#[cfg(test)]
mod tests {
    use core::f64::consts::{FRAC_PI_2, FRAC_PI_4, FRAC_PI_8, PI};

    use super::*;

    /// A line's wall box holds the ends its wall is built to, and every ruling between (PF8650),
    /// though the ends given are 7e-5 past where the exact lines meet: the joint of two lines that
    /// turn by `2^-21`, 1e6 from the origin.
    #[test]
    fn a_lines_wall_box_holds_the_ends_it_is_given() {
        let joint = Point2::new(999_999.999_93, 1_000_000.0);
        let start = joint - Vec2::new(1.0, 0.0);
        let ends = [
            start + Vec2::new(0.0, 1.0),
            joint + Vec2::new(7.011_37e-5, 1.0),
        ];
        let seg = Segment::line(start, joint);
        let mut slot = Slot {
            seg,
            at: SegmentRef {
                in_loop: LoopId::Outer,
                segment: 0,
            },
            param: Param::of(&seg),
            chain: 0,
            pos: 0,
            ends: Some(ends),
            past_normal: true,
            top: (0.0, 1.0),
        };
        for (s0, s1) in [(0.0, 1.0), (0.75, 1.0), (0.25, 0.5)] {
            let b = slot.param.enclose(s0, s1);
            let held = wall_box(&slot, (s0, s1), &b, Iv::exact(1.0)).unwrap();
            for s in [s0, 0.5 * (s0 + s1), s1] {
                let (low, high) = (start.lerp(joint, s), ends[0].lerp(ends[1], s));
                for h in [0.0, 0.5, 1.0] {
                    let q = low.lerp(high, h);
                    // the point's own rounding
                    let holds = |iv: Iv, x: f64| iv.0.lo <= x + 1e-9 && x <= iv.0.hi + 1e-9;
                    assert!(
                        holds(held.x, q.x) && holds(held.y, q.y),
                        "{s0} {s1} {s} {h}"
                    );
                }
            }
        }
        // with no ends given the wall has no box here, rather than one that misses the meet
        slot.ends = None;
        let b = slot.param.enclose(0.0, 1.0);
        assert!(wall_box(&slot, (0.0, 1.0), &b, Iv::exact(1.0)).is_none());
    }

    /// An arc of the ellipse of semi-axes 5 and 3 about `centre` between two angles.
    fn oval(centre: Point2, ends: [f64; 2]) -> Segment {
        let at = |t: f64| centre + Vec2::new(5.0 * fmath::cos(t), 3.0 * fmath::sin(t));
        Segment::ellipse(
            centre,
            Vec2::new(5.0, 0.0),
            0.6,
            ends.map(at),
            Sense::Forward,
        )
    }

    /// The angle a drafted ellipse wall's net has at the part `s` of its range from `t0` to
    /// `t1`, in closed form: with `x` the quarter-arc parameter, one unit a quarter,
    /// `(k + 1/2) pi/2 + 2 atan((2 (x - k) - 1) tan(pi/8))`.
    fn angle_along([t0, t1]: [f64; 2], s: f64) -> f64 {
        let mid = |k: f64| k * FRAC_PI_2 + FRAC_PI_4;
        let x = |t: f64| {
            let k = (t / FRAC_PI_2).floor();
            k + 0.5 + 0.5 * fmath::tan(0.5 * (t - mid(k))) / fmath::tan(FRAC_PI_8)
        };
        let x = x(t0) + s * (x(t1) - x(t0));
        let k = x.floor();
        mid(k) + 2.0 * fmath::atan((2.0 * (x - k) - 1.0) * fmath::tan(FRAC_PI_8))
    }

    /// The wall ruled from an ellipse arc to its moved arc cut at a corner is where the clearance
    /// looks for it (PF7703), in every quarter the arc starts, ends or runs through: the upper
    /// arc of a lens of two ellipses, `pi/6` to `5 pi/6`, both its cuts solved here for an
    /// offset of 0.2. By the angle, or by equal pieces from the arc's own start, it is missed.
    #[test]
    fn a_cut_ellipse_arcs_wall_is_read_in_its_rows_parameter() {
        let (d, ends) = (0.2, [PI / 6.0, 5.0 * PI / 6.0]);
        let seg = oval(Point2::new(0.0, -1.5), ends);
        let at = |s: f64, d: f64| {
            let (sn, c) = fmath::sin_cos(angle_along(ends, s));
            let n = fmath::hypot(3.0 * c, 5.0 * sn);
            Point2::new(5.0 * c - 3.0 * d * c / n, 3.0 * sn - 1.5 - 5.0 * d * sn / n)
        };
        let (mut lo, mut hi) = (0.0, 0.25);
        for _ in 0..60 {
            let m = 0.5 * (lo + hi);
            if at(m, d).y < 0.0 { lo = m } else { hi = m }
        }
        let slot = |param: Param| Slot {
            seg,
            at: SegmentRef {
                in_loop: LoopId::Outer,
                segment: 0,
            },
            param,
            chain: 0,
            pos: 0,
            ends: None,
            past_normal: false,
            top: (lo, 1.0 - lo),
        };
        // how far the wall's rulings over the middle of a narrow range stand out of its box
        let missed = |slot: &Slot, s: f64, w: f64| {
            let range = (s - w, s + w);
            let b = slot.param.enclose(range.0, range.1);
            let b = wall_box(slot, range, &b, Iv::exact(d)).unwrap();
            let mut off: f64 = 0.0;
            for i in -4..=4 {
                let s = s + w * f64::from(i) / 4.0;
                let (p, q) = (at(s, 0.0), at(slot.mapped(s), d));
                for v in 0..=4 {
                    let r = p + (q - p) * (f64::from(v) / 4.0);
                    off = off
                        .max(b.x.0.lo - r.x)
                        .max(r.x - b.x.0.hi)
                        .max(b.y.0.lo - r.y)
                        .max(r.y - b.y.0.hi);
                }
            }
            off
        };
        let run = EllipseRun {
            sense: Sense::Forward,
            ends,
        };
        let rows = slot(Param::quarters_of(&seg, &run).unwrap());
        for s in [0.1, 0.25, 0.4, 0.5, 0.65, 0.75, 0.9] {
            for k in [6, 10, 14, 20] {
                let off = missed(&rows, s, fmath::powi(0.5, k));
                assert!(off <= 1e-12, "{s} {k}: {off:e}");
            }
        }
        // the controls: the boxes of the other two parameters miss it
        for param in [Param::of(&seg), Param::pieces_of(&seg).unwrap()] {
            let off = missed(&slot(param), 0.25, fmath::powi(0.5, 14));
            assert!(off > 1e-4, "{off:e}");
        }
    }

    /// The clearance's reading of an ellipse arc's run is the closed form's, point and
    /// derivative, wherever the run starts and ends, and the run reversed is the same points
    /// backward: within a quarter, over parts of five, and with an end a rounding past an axis,
    /// where the arc's own sweep would count one piece one way and two the other.
    #[test]
    fn an_ellipse_run_is_read_the_same_both_ways() {
        let c = Point2::new(-7.0, 2.0);
        for ends in [
            [0.2, 1.1],
            [0.3, 2.2],
            [1.5, 7.7],
            [0.0, FRAC_PI_2],
            [8e-13, FRAC_PI_2 + 1.6e-12],
        ] {
            let seg = oval(c, ends);
            let run = EllipseRun {
                sense: Sense::Forward,
                ends,
            };
            let there = Param::quarters_of(&seg, &run).unwrap();
            let back = Param::quarters_of(&seg.reversed(), &run.reversed()).unwrap();
            let at = |s: f64| {
                let (sn, cs) = fmath::sin_cos(angle_along(ends, s));
                Point2::new(c.x + 5.0 * cs, c.y + 3.0 * sn)
            };
            let e = 1e-5;
            for i in 1..64 {
                let s = f64::from(i) / 64.0;
                let slope = (at(s + e) - at(s - e)) * (0.5 / e);
                for (p, s, g) in [(&there, s, 1.0), (&back, 1.0 - s, -1.0)] {
                    let q = p.point(Iv::exact(s));
                    let v = p.deriv(Iv::exact(s));
                    let want = at(if g > 0.0 { s } else { 1.0 - s });
                    for (iv, x, slack) in [
                        (q.x, want.x, 1e-12),
                        (q.y, want.y, 1e-12),
                        (v.x, g * slope.x, 1e-6),
                        (v.y, g * slope.y, 1e-6),
                    ] {
                        let off = (iv.0.lo - x).max(x - iv.0.hi);
                        assert!(off <= slack, "{ends:?} {s} {g}: {off:e}");
                        assert!(iv.0.hi - iv.0.lo <= 1e-11, "{ends:?} {s} {g}: wide");
                    }
                }
            }
        }
    }

    /// Where a run crosses the ellipse's axes its tangent is `sqrt(2)` times the next semi-axis
    /// for each quarter of the parameter: the enclosure there holds it, with no slack, wherever
    /// the ellipse stands and whichever way the run goes, and is as narrow far out as at the
    /// origin. With the centre added into rounded controls the first case missed by 7.2e-14.
    #[test]
    fn an_ellipse_runs_tangent_on_its_axes_is_enclosed_wherever_it_stands() {
        for (semi, ratio, quarters) in [(0.05, 0.62, 1.0), (5.0, 0.6, 1.0), (0.05, 0.62, 3.0)] {
            for sense in [Sense::Forward, Sense::Reversed] {
                let run = EllipseRun {
                    sense,
                    ends: [0.0, quarters * FRAC_PI_2],
                };
                let mut widths = Vec::new();
                for centre in [
                    Point2::ORIGIN,
                    Point2::new(0.0, 1025.0),
                    Point2::new(-1025.0, 0.3),
                    Point2::new(1e5 + 0.1, -3e4),
                ] {
                    let g = sense.sign();
                    let at = |t: f64| {
                        centre + Vec2::new(semi * fmath::cos(t), g * semi * ratio * fmath::sin(t))
                    };
                    let major = Vec2::new(semi, 0.0);
                    let seg = Segment::ellipse(centre, major, ratio, run.ends.map(at), sense);
                    let par = Param::quarters_of(&seg, &run).unwrap();
                    // the semi-axes the run meets in turn, enclosed: the product `ratio semi`
                    // is not a double, nor is the root of two
                    let minor = Iv::exact(g * ratio) * Iv::exact(semi);
                    let (o, a) = (Iv::exact(0.0), Iv::exact(semi));
                    let rate = Iv::exact(2.0).sqrt() * Iv::exact(quarters);
                    let next = [(o, minor), (-a, o), (o, -minor), (a, o)];
                    let mut k = 0.0;
                    for (x, y) in next {
                        if k > quarters {
                            break;
                        }
                        // the run's part at the axis, a double beside it where a third is not one
                        let s = k / quarters;
                        let got =
                            par.deriv(Iv(Ivl::new(s.next_down().max(0.0), s.next_up().min(1.0))));
                        for (iv, want) in [(got.x, x * rate), (got.y, y * rate)] {
                            assert!(
                                iv.0.lo <= want.0.lo && want.0.hi <= iv.0.hi,
                                "{centre:?} {sense:?} {k}: {iv:?} {want:?}"
                            );
                            widths.push((centre == Point2::ORIGIN, iv.0.hi - iv.0.lo));
                        }
                        k += 1.0;
                    }
                }
                let widest = |origin: bool| {
                    (widths.iter().filter(|w| w.0 == origin)).fold(0.0, |m: f64, w| m.max(w.1))
                };
                assert_eq!(widest(true), widest(false));
                assert!(
                    widest(true) <= 1e-13 * semi * quarters * quarters,
                    "{widths:?}"
                );
            }
        }
    }

    /// The arch over a line, cut at both ends: the least sine between them is the one at the far
    /// end of the range, and a range past the arch's top, the wrong side or a line that is not at
    /// the joint proves nothing.
    #[test]
    fn a_moved_arch_crosses_its_moved_base_once() {
        let p = Point2::new;
        let arch = Segment::cubic(p(8.0, 0.0), p(6.0, 4.0), p(2.0, 4.0), p(0.0, 0.0));
        let base = Segment::line(p(0.0, 0.0), p(8.0, 0.0));
        let d = arch.derivative_at(0.2);
        let want = d.y / d.length();
        for (from_start, past) in [(true, 0.2), (false, 0.8)] {
            let s = moved_crossing(&arch, from_start, past, &base, 0.4).unwrap();
            assert!(s.sine <= want && s.sine > want - 0.05, "{s:?} {want}");
            assert!(s.speed <= d.length() && s.speed > d.length() - 1.0, "{s:?}");
        }
        assert_eq!(moved_crossing(&arch, true, 0.7, &base, 0.4), None);
        assert_eq!(moved_crossing(&arch, true, 0.2, &base, -0.4), None);
        // the moved arch is still outside the moved line at 0.01
        assert_eq!(moved_crossing(&arch, true, 0.01, &base, 0.4), None);
        let off = Segment::line(p(0.0, 0.0), p(8.0, 1.0));
        assert_eq!(moved_crossing(&arch, true, 0.2, &off, 0.4), None);
    }

    /// A piece of a curve is enclosed as tightly 4 m from the origin as at it: the box's width is
    /// the curve's own, not the distance times the range (PF7039).
    #[test]
    fn a_curve_far_out_is_enclosed_as_one_at_the_origin() {
        let far = Vec2::new(4096.0, -2048.0);
        let q = [
            Point2::new(0.0, 0.0),
            Point2::new(1.5, 1.0),
            Point2::new(2.0, 0.25),
            Point2::new(3.0, 0.0),
        ];
        for at in [
            |[a, b, c, _]: [Point2; 4]| Segment::Conic {
                start: a,
                apex: b,
                end: c,
                weight: 0.5,
            },
            |[start, c1, c2, end]: [Point2; 4]| Segment::Cubic { start, c1, c2, end },
        ] {
            let (near, away) = (Param::of(&at(q)), Param::of(&at(q.map(|p| p + far))));
            for k in 0..12_i32 {
                let s0 = 0.25;
                let s1 = s0 + fmath::powi(0.5, k + 1);
                let (n, f) = (
                    width(&near.point(Iv(Ivl::new(s0, s1)))),
                    width(&away.point(Iv(Ivl::new(s0, s1)))),
                );
                assert!((f - n).abs() < 1e-11, "{k}: {f} for {n}");
            }
        }
    }
}
