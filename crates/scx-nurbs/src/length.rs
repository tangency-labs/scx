// Written for solidcorex. Apache-2.0.
//! A NURBS curve's arc length over a range as a certified bracket: the exact length lies
//! between its two ends, every rounding included (research 88, area curve slice 3).
//!
//! Ported from the pin's `curve/length_bound.rs` (`spline_bound`, `spline_at_most`,
//! `Span`, `Piece`, `summed`, `at_floor`, `Reached`), which has no upstream (#3184).
//!
//! **Pieces.** The range is cut at the knots inside it, and each piece is halved, the piece
//! whose bracket halving narrows most first, until the brackets' widths sum to the width
//! asked, the pieces reach [`MAX_PIECES`] (the pin's), or the widest piece is mostly
//! rounding (halving would then widen the bracket, not narrow it). A piece's homogeneous
//! Bezier points are read off its knot span by blossoming on the piece's own interval, not
//! subdivided from the span's, so their rounding does not grow with the subdivision.
//!
//! **A piece's bracket.** Its length is at least its chord `c` and at most `c / cos phi`:
//! the tangent `C' = (A' W - A W') / W^2` points into the cone of the Bernstein coefficients
//! of `A' W - A W'` (`W > 0`, the basis non-negative), so every element of length is at most
//! `phi` from the chord's direction, `phi` the widest angle between the chord and a
//! coefficient. A piece whose cone reaches a quarter turn from its chord has no cone bound and
//! takes the speed bound (below) until it is split. `phi` falls with the piece's length, so `c / cos phi - c` falls with its
//! cube.
//!
//! **Rounding** (the pin's module docs, unchanged). The points are taken in difference form,
//! `w_s (P_s - P_0)` on a span, so their rounding scales with the span's size, not with its
//! distance from the origin; here `P_s - P_0` is one rounded difference of the Euclidean
//! points and the product with `w_s` one more, within the pin's `gamma_3`. A blossom level
//! `z = (1 - a) x + a y` with exact knots is within `gamma_9 M` of `z`, `M` the span's
//! largest point or weight, so the `p` levels give `gamma_(9p + 3) M` for a point and
//! `gamma_(9p) w_max` for a weight. A coefficient of the cone carries its inputs' rounding
//! through its products and its own arithmetic to `gamma_(4p + 8)` of its terms, its
//! direction to the `asin` of that over its length; the chord to `2 sqrt3` times an end's
//! rounding and `gamma_4` of itself. The sums to `gamma_(n + 1)` of themselves.
//!
//! **Against the pin.** The pin returned a bracket wider than asked with its refusal beside it
//! (`Reached`); here [`LengthBracket::short`] names why it is wider ([`Short`]), and the caller
//! decides. A curve of degree 0 is refused ([`LengthError::Degree`]), as there.
//!
//! Two bounds the pin did not have, each sound on its own, so a piece takes the smaller:
//!
//! - **Speed.** `|C'| <= sum_k |v_k| B_k / W^2` for the numerator's coefficients `v_k`, and
//!   each Bernstein basis function integrates to `1 / (n + 1)`, so a piece's length is at most
//!   its coefficients' mean length over `w_min^2`. It gives an upper end where the cone has
//!   none: a piece whose chord is within its rounding, or whose cone opens.
//! - **A coefficient within its rounding of zero** gives no direction; the pin left such a
//!   piece open, so a curve with a stationary end (`x = u^3` at 0) had no upper end at any
//!   halving. Its share of the tangent is bounded by its size instead, `M`, and the cone of
//!   the rest gives `L <= (c + M) / cos phi + M`; `M` is rounding, so it is not counted as
//!   narrowable.

use core::cmp::Ordering;
use core::fmt;
use std::collections::BinaryHeap;

use scx_num::certified::gamma;
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::vector3d::Vec3;

use crate::NurbsCurve;

/// The most pieces a bracket is halved into before it is returned as it stands (the pin's
/// `length_bound::MAX_PIECES`, `1 << 16`).
pub const MAX_PIECES: usize = 1 << 16;

/// How often the pieces' total is summed afresh, in halvings (the pin's 64: a running sum of
/// widths that start infinite cannot be kept).
pub const SUM_EVERY: usize = 64;

/// A certified bracket of a curve's length ([`NurbsCurve::length_bracket`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct LengthBracket {
    /// At most the length.
    pub lower: f64,
    /// At least the length.
    pub upper: f64,
    /// The pieces it is summed over.
    pub pieces: usize,
    /// Why it is wider than asked, `None` when it is not.
    pub short: Option<Short>,
}

impl LengthBracket {
    /// Its width.
    #[must_use]
    pub fn width(&self) -> f64 {
        self.upper - self.lower
    }
}

/// Why a bracket is wider than asked.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Short {
    /// The widest piece is mostly rounding, or every piece is halved to the parameter's
    /// resolution: no halving narrows it (the pin's `LengthBelowFloor`).
    Floor,
    /// The pieces reached [`MAX_PIECES`] (the pin's `LengthPastPieceCap`).
    Cap,
}

/// Why a curve's length has no bracket.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum LengthError {
    /// The range is not finite, or reaches past the domain.
    Range {
        /// The range asked.
        range: Extent1d,
        /// The domain.
        domain: Extent1d,
    },
    /// The width or limit is not finite and not negative.
    Width {
        /// The width asked.
        width: f64,
    },
    /// The curve is of degree 0.
    Degree,
    /// A weight on a span is not positive past its rounding, or a span's numbers are not
    /// finite.
    Span {
        /// A parameter inside the span.
        at: f64,
    },
}

impl LengthError {
    /// The error's kind: [`ErrorKind::Refused`].
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        ErrorKind::Refused
    }

    /// The cause's stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Range { .. } => "length_range",
            Self::Width { .. } => "length_width",
            Self::Degree => "length_degree",
            Self::Span { .. } => "length_span",
        }
    }
}

impl fmt::Display for LengthError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Range { range, domain } => write!(
                f,
                "the range [{}, {}] is not within the domain [{}, {}]",
                range.min(),
                range.max(),
                domain.min(),
                domain.max()
            ),
            Self::Width { width } => write!(f, "a width of {width} is not finite and not negative"),
            Self::Degree => f.write_str("a curve of degree 0 has no length bracket"),
            Self::Span { at } => write!(f, "the knot span at {at} has no certified points"),
        }
    }
}

impl std::error::Error for LengthError {}

/// A homogeneous point `(x w, y w, z w, w)` in difference form.
#[derive(Debug, Clone, Copy)]
pub(crate) struct H {
    pub(crate) x: Vec3,
    pub(crate) w: f64,
}

/// A coefficient's terms `(i, j, factor)`.
type Terms = Vec<(usize, usize, f64)>;

/// One knot span in homogeneous difference form, with its blossoming's rounding (the pin's
/// `Span`). The circle certificate ([`crate::circle_deviation`]) takes its Bezier points too.
pub(crate) struct Span {
    pub(crate) p: usize,
    /// The knots `t_(j-p+1) ..= t_(j+p)`.
    knots: Vec<f64>,
    /// The knot span `[t_j, t_(j+1)]`.
    pub(crate) start: f64,
    pub(crate) end: f64,
    /// The span's first control point, the origin of the difference form.
    pub(crate) origin: Vec3,
    points: Vec<H>,
    /// The rounding of a blossomed difference point.
    pub(crate) rounding: f64,
    /// The rounding of a blossomed weight.
    pub(crate) rounding_w: f64,
    /// The least weight blossomed on the span, less its rounding.
    pub(crate) w_min: f64,
    /// Per coefficient of the hodograph's numerator, its terms `(i, j, factor)`: of
    /// `A' W`, `dh_i w_j` (`lam`), and of `A W'`, `h_i dw_j` (`mu`), the binomials normalised.
    cone: Vec<(Terms, Terms)>,
}

/// A piece's bracket for the halving ([`bracket_by_halving`]): its length lies in
/// `[lower, upper]`, and `geometric` is the part of the width halving narrows (infinite
/// without an upper bound), the rest being rounding.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PieceBracket {
    /// At most the piece's length.
    pub lower: f64,
    /// At least the piece's length.
    pub upper: f64,
    /// The part of `upper - lower` halving narrows.
    pub geometric: f64,
}

/// What brackets the pieces of a curve's length for the halving ([`bracket_by_halving`]):
/// a NURBS curve's knot span here, a conic's exact form in `scx-curve` (PF2982).
pub trait Pieces {
    /// The certified bracket of the length over `[a, b]`, `a < b`; `None` where the bound
    /// does not hold (a piece outside the part, its rounding not finite).
    fn piece(&self, a: f64, b: f64) -> Option<PieceBracket>;
}

impl Pieces for Span {
    fn piece(&self, a: f64, b: f64) -> Option<PieceBracket> {
        Span::piece(self, a, b).map(|p| PieceBracket {
            lower: p.lower,
            upper: p.upper,
            geometric: p.geometric,
        })
    }
}

/// One piece `[a, b]` of a knot span and its bracket.
#[derive(Debug, Clone, Copy)]
struct Piece {
    a: f64,
    b: f64,
    lower: f64,
    upper: f64,
    /// The part of the width halving narrows, `c / cos phi - c` (infinite without an upper
    /// bound); the rest is rounding.
    geometric: f64,
}

/// The binomial coefficient, each step an integer and so exact.
#[allow(clippy::cast_precision_loss)] // small counts
fn binom(n: usize, k: usize) -> f64 {
    let mut v = 1.0_f64;
    for i in 0..k.min(n.saturating_sub(k)) {
        v *= (n - i) as f64;
        v /= (i + 1) as f64;
    }
    v
}

impl Span {
    /// The knot span of `c` that holds `mid`.
    pub(crate) fn of(c: &NurbsCurve<3>, mid: f64) -> Option<Self> {
        let p = c.degree();
        if p == 0 {
            return None;
        }
        let knots = c.knots();
        let cpts = c.points();
        let weights = c.weights();
        let last = cpts.len().checked_sub(1)?;
        let j = knots.iter().rposition(|&t| t <= mid)?.min(last);
        let first = j.checked_sub(p)?;
        let span = cpts.get(first..=j)?;
        let p0 = *span.first()?;
        let w_of = |i: usize| weights.map_or(Some(1.0), |w| w.get(first + i).copied());
        let mut points = Vec::with_capacity(p + 1);
        for (i, q) in span.iter().enumerate() {
            let w = w_of(i)?;
            if !(w.is_finite() && w > 0.0) {
                return None;
            }
            let x = Vec3::new(q[0] - p0[0], q[1] - p0[1], q[2] - p0[2]) * w;
            points.push(H { x, w });
        }
        let local = knots.get((j + 1).checked_sub(p)?..=j + p)?.to_vec();
        let size = points.iter().fold(0.0_f64, |m, h| m.max(h.x.length()));
        let (w_min, w_max) = points.iter().fold((f64::INFINITY, 0.0_f64), |(lo, hi), h| {
            (lo.min(h.w), hi.max(h.w))
        });
        let (&start, &end) = (local.get(p.checked_sub(1)?)?, local.get(p)?);
        if !(start.is_finite() && end.is_finite() && end > start) {
            return None;
        }
        let levels = p.checked_mul(9)?;
        let rounding = gamma(levels.checked_add(3)?) * size;
        let rounding_w = gamma(levels) * w_max;
        if !(rounding.is_finite() && rounding_w.is_finite()) {
            return None;
        }
        let w_min = w_min - rounding_w;
        if !(w_min.is_finite() && w_min > 0.0) {
            return None;
        }
        let n = 2 * p - 1;
        let cone = (0..=n)
            .map(|kk| {
                let norm = binom(n, kk);
                let lam = (0..p)
                    .filter_map(|i| {
                        let jj = kk.checked_sub(i).filter(|&jj| jj <= p)?;
                        Some((i, jj, binom(p - 1, i) * binom(p, jj) / norm))
                    })
                    .collect();
                let mu = (0..=p)
                    .filter_map(|i| {
                        let jj = kk.checked_sub(i).filter(|&jj| jj < p)?;
                        Some((i, jj, binom(p, i) * binom(p - 1, jj) / norm))
                    })
                    .collect();
                (lam, mu)
            })
            .collect();
        Some(Self {
            p,
            cone,
            knots: local,
            origin: Vec3::new(p0[0], p0[1], p0[2]),
            start,
            end,
            points,
            rounding,
            rounding_w,
            w_min,
        })
    }

    /// The blossom `b(a, .., a, b, .., b)` on this span, homogeneous, `a` taken `first`
    /// times, in `d` (de Boor's algorithm, one parameter per level).
    fn blossom(&self, first: usize, a: f64, b: f64, d: &mut Vec<H>) -> H {
        let p = self.p;
        d.clear();
        d.extend_from_slice(&self.points);
        for r in 1..=p {
            let ur = if r <= first { a } else { b };
            for i in (r..=p).rev() {
                let (Some(&lo), Some(&hi)) = (self.knots.get(i - 1), self.knots.get(i + p - r))
                else {
                    continue;
                };
                let alpha = if hi > lo { (ur - lo) / (hi - lo) } else { 0.0 };
                let (Some(&x), Some(&y)) = (d.get(i - 1), d.get(i)) else {
                    continue;
                };
                if let Some(slot) = d.get_mut(i) {
                    *slot = H {
                        x: x.x * (1.0 - alpha) + y.x * alpha,
                        w: x.w * (1.0 - alpha) + y.w * alpha,
                    };
                }
            }
        }
        d.get(p).copied().unwrap_or(H {
            x: Vec3::ZERO,
            w: 1.0,
        })
    }

    /// The homogeneous Bezier points of the curve on `[a, b]` within this span: point `i` is
    /// the blossom of `p - i` copies of `a` and `i` of `b`.
    pub(crate) fn bezier(&self, a: f64, b: f64) -> Vec<H> {
        let mut d = Vec::with_capacity(self.p + 1);
        (0..=self.p)
            .map(|i| self.blossom(self.p - i, a, b, &mut d))
            .collect()
    }

    /// The bracket of the piece `[a, b]` (module docs). `None` for a piece outside the span,
    /// where the rounding bound does not hold.
    #[allow(clippy::cast_precision_loss)] // a degree
    fn piece(&self, a: f64, b: f64) -> Option<Piece> {
        if !(self.start <= a && a < b && b <= self.end) {
            return None;
        }
        let open = |lower: f64| Piece {
            a,
            b,
            lower,
            upper: f64::INFINITY,
            geometric: f64::INFINITY,
        };
        let pts = self.bezier(a, b);
        let (&h0, &h1) = (pts.first()?, pts.last()?);
        let (e, ew, wl) = (self.rounding, self.rounding_w, self.w_min);
        let size = pts.iter().fold(0.0_f64, |m, h| m.max(h.x.length() / h.w));
        let e_point = (e + size * ew) / wl + gamma(2) * size;
        let chord = h1.x * (1.0 / h1.w) - h0.x * (1.0 / h0.w);
        let c = chord.length();
        let slack = 2.0 * 3.0_f64.sqrt() * e_point + gamma(4) * c;
        let lower = (c - slack).max(0.0);
        // the hodograph's numerator `A' W - A W'`, degree `2p - 1`, in Bernstein form with the
        // binomials normalised (each coefficient a combination of weight 1)
        let p = self.p;
        let pf = p as f64;
        let n = 2 * p - 1;
        let dh: Vec<Vec3> = pts
            .windows(2)
            .map(|w| match w {
                [x, y] => (y.x - x.x) * pf,
                _ => Vec3::ZERO,
            })
            .collect();
        let dw: Vec<f64> = pts
            .windows(2)
            .map(|w| match w {
                [x, y] => (y.w - x.w) * pf,
                _ => 0.0,
            })
            .collect();
        let dh_max = dh.iter().fold(0.0_f64, |m, v| m.max(v.length()));
        let dw_max = dw.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
        let h_max = pts.iter().fold(0.0_f64, |m, h| m.max(h.x.length()));
        let w_max = pts.iter().fold(0.0_f64, |m, h| m.max(h.w));
        // the inputs' rounding carried into a coefficient
        let input = pf * ((2.0 * e * w_max + dh_max * ew) + (e * dw_max + h_max * 2.0 * ew));
        // per coefficient: its length and its rounding
        let mut coeffs: Vec<(Vec3, f64, f64)> = Vec::with_capacity(n + 1);
        let g_cone = gamma(4 * p + 8);
        for (lam, mu) in &self.cone {
            let mut v = Vec3::ZERO;
            let mut terms = 0.0_f64;
            for &(i, jj, f) in lam {
                let (Some(d), Some(h)) = (dh.get(i), pts.get(jj)) else {
                    continue;
                };
                v += *d * (f * h.w);
                terms += f * d.length() * h.w;
            }
            for &(i, jj, f) in mu {
                let (Some(h), Some(dwj)) = (pts.get(i), dw.get(jj)) else {
                    continue;
                };
                v -= h.x * (f * dwj);
                terms += f * h.x.length() * dwj.abs();
            }
            coeffs.push((v, v.length(), input + g_cone * terms));
        }
        // the speed bound: `|C'| <= sum_k |v_k| B_k / W^2`, each basis function integrating to
        // `1 / (n + 1)`, so the length is at most the coefficients' mean over `w_min^2`
        let per = 1.0 / ((n as f64 + 1.0) * wl * wl);
        let (sum_len, sum_err) = coeffs
            .iter()
            .fold((0.0, 0.0), |(l, e), &(_, len, err)| (l + len, e + err));
        let grow = 1.0 + gamma(n + 8);
        let speed = (sum_len + sum_err) * per * grow;
        let speed_rounding = sum_err * per * grow;
        let by_speed = |lower: f64| Piece {
            a,
            b,
            lower,
            upper: speed,
            geometric: (speed - speed_rounding - c).max(0.0),
        };
        if !speed.is_finite() {
            return Some(open(lower));
        }
        if c <= slack {
            return Some(by_speed(lower));
        }
        let unit = chord * (1.0 / c);
        let du = fmath::asin((slack / c).min(1.0));
        // the cone: a coefficient within its rounding of zero gives no direction, and its share
        // of the tangent is bounded by its size instead (`small`, rounding)
        let mut cos_phi = 1.0_f64;
        let mut small = 0.0_f64;
        for &(v, len, err) in &coeffs {
            if len <= err {
                small += (len + err) * per;
                continue;
            }
            let along = unit.dot(v);
            if along <= 0.0 {
                return Some(by_speed(lower));
            }
            // the angle to the chord as atan2 of its sine and cosine parts, widened by the
            // coefficient's and the chord's rounding
            let phi = fmath::atan2(unit.cross(v).length(), along)
                + fmath::asin((err / len).min(1.0))
                + du;
            if phi >= core::f64::consts::FRAC_PI_2 {
                return Some(by_speed(lower));
            }
            cos_phi = cos_phi.min(fmath::cos(phi));
        }
        if !(cos_phi.is_finite() && cos_phi > 0.0) {
            return Some(by_speed(lower));
        }
        let small = small * grow;
        let cone = ((c + slack + small) / cos_phi + small) * (1.0 + gamma(8));
        if speed < cone {
            return Some(by_speed(lower));
        }
        Some(Piece {
            a,
            b,
            lower,
            upper: cone,
            geometric: c / cos_phi - c,
        })
    }
}

/// A piece in the queue, ordered by the part of its width halving narrows.
struct Queued(usize, Piece);

impl PartialEq for Queued {
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other).is_eq()
    }
}

impl Eq for Queued {}

impl PartialOrd for Queued {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for Queued {
    fn cmp(&self, other: &Self) -> Ordering {
        self.1.geometric.total_cmp(&other.1.geometric)
    }
}

/// The bracket the `n` pieces give, each sum to `gamma_(n + 1)` of itself: `(lower, upper)`.
fn summed<'p>(pieces: impl Iterator<Item = &'p Piece>, n: usize) -> Option<(f64, f64)> {
    let (mut lower, mut upper) = (0.0_f64, 0.0_f64);
    for p in pieces {
        lower += p.lower;
        upper += p.upper;
    }
    let g = gamma(n + 1);
    (n > 0).then(|| ((lower * (1.0 - g)).max(0.0), upper * (1.0 + g)))
}

/// The pieces' queue over a range and the parts they lie on.
struct Halving<S> {
    spans: Vec<S>,
    queue: BinaryHeap<Queued>,
    done: Vec<Piece>,
}

impl<S: Pieces> Halving<S> {
    /// The first pieces: each part over its range.
    fn of(parts: Vec<(S, f64, f64)>) -> Result<Self, LengthError> {
        let mut spans = Vec::with_capacity(parts.len());
        let mut queue = BinaryHeap::with_capacity(parts.len());
        for (span, lo, hi) in parts {
            let mid = 0.5 * (lo + hi);
            let p = span.piece(lo, hi).ok_or(LengthError::Span { at: mid })?;
            queue.push(Queued(spans.len(), Piece::of(lo, hi, p)));
            spans.push(span);
        }
        Ok(Self {
            spans,
            queue,
            done: Vec::new(),
        })
    }

    fn count(&self) -> usize {
        self.queue.len() + self.done.len()
    }

    fn bracket(&self) -> Option<(f64, f64)> {
        summed(
            self.queue.iter().map(|q| &q.1).chain(self.done.iter()),
            self.count(),
        )
    }

    /// Halves the piece whose width halving narrows most: `Some(true)` when it was halved,
    /// `Some(false)` when it was set aside at the parameter's resolution, `None` when it is
    /// mostly rounding (the halving is at its floor) or there is no piece.
    fn halve(&mut self) -> Result<Option<bool>, LengthError> {
        let Some(Queued(s, piece)) = self.queue.pop() else {
            return Ok(None);
        };
        if piece.geometric <= (piece.upper - piece.lower) - piece.geometric {
            self.done.push(piece);
            return Ok(None);
        }
        let m = 0.5 * (piece.a + piece.b);
        if !(m > piece.a && m < piece.b) {
            self.done.push(piece);
            return Ok(Some(false));
        }
        let span = self.spans.get(s).ok_or(LengthError::Span { at: m })?;
        let left = span.piece(piece.a, m).ok_or(LengthError::Span { at: m })?;
        let right = span.piece(m, piece.b).ok_or(LengthError::Span { at: m })?;
        self.queue.push(Queued(s, Piece::of(piece.a, m, left)));
        self.queue.push(Queued(s, Piece::of(m, piece.b, right)));
        Ok(Some(true))
    }
}

impl Piece {
    fn of(a: f64, b: f64, p: PieceBracket) -> Self {
        Self {
            a,
            b,
            lower: p.lower,
            upper: p.upper,
            geometric: p.geometric,
        }
    }
}

/// The first pieces of `c` over `range`: the range cut at the knots inside it, each on its
/// knot span.
fn spans_of(c: &NurbsCurve<3>, range: Extent1d) -> Result<Vec<(Span, f64, f64)>, LengthError> {
    let domain = c.domain();
    let (a, b) = (range.min(), range.max());
    if !(a.is_finite() && b.is_finite() && domain.min() <= a && b <= domain.max()) {
        return Err(LengthError::Range { range, domain });
    }
    if c.degree() == 0 {
        return Err(LengthError::Degree);
    }
    let mut breaks = vec![a];
    breaks.extend(c.knots().iter().copied().filter(|&t| a < t && t < b));
    breaks.push(b);
    breaks.dedup();
    let mut parts = Vec::with_capacity(breaks.len());
    for w in breaks.windows(2) {
        let [lo, hi] = *w else { continue };
        if hi <= lo {
            continue;
        }
        let mid = 0.5 * (lo + hi);
        let span = Span::of(c, mid).ok_or(LengthError::Span { at: mid })?;
        parts.push((span, lo, hi));
    }
    Ok(parts)
}

/// The length over `parts` (each a [`Pieces`] over its range, the ranges not overlapping)
/// as a certified bracket, the piece whose bracket halving narrows most halved first until
/// the bracket is no wider than `width`, the pieces reach [`MAX_PIECES`], or the widest piece
/// is mostly rounding (module docs; the pin's `spline_bound` halving). A bracket wider than
/// asked is returned as it stands, with [`LengthBracket::short`] naming why.
///
/// # Errors
///
/// [`LengthError::Width`] for a width not finite or negative; [`LengthError::Span`] where a
/// piece has no bracket.
pub fn bracket_by_halving<S: Pieces>(
    parts: Vec<(S, f64, f64)>,
    width: f64,
) -> Result<LengthBracket, LengthError> {
    if !(width.is_finite() && width >= 0.0) {
        return Err(LengthError::Width { width });
    }
    let (Some(first), Some(last)) = (parts.first(), parts.last()) else {
        return Ok(LengthBracket {
            lower: 0.0,
            upper: 0.0,
            pieces: 0,
            short: None,
        });
    };
    let at = 0.5 * (first.1 + last.2);
    let mut h = Halving::of(parts)?;
    let mut pieces = h.queue.len();
    let mut halvings = 0_usize;
    let mut floored = false;
    while pieces < MAX_PIECES {
        if halvings.is_multiple_of(SUM_EVERY)
            && h.bracket().is_some_and(|(lo, hi)| hi - lo <= width)
        {
            break;
        }
        match h.halve()? {
            Some(true) => {
                pieces += 1;
                halvings += 1;
            }
            Some(false) => {}
            None => {
                floored = true;
                break;
            }
        }
    }
    let count = h.count();
    let (lower, upper) = h.bracket().ok_or(LengthError::Span { at })?;
    let wide = upper - lower > width;
    let short = if !wide {
        None
    } else if floored || count < MAX_PIECES {
        Some(Short::Floor)
    } else {
        Some(Short::Cap)
    };
    Ok(LengthBracket {
        lower,
        upper,
        pieces: count,
        short,
    })
}

/// Whether the length over `parts` (as [`bracket_by_halving`]) is at most `limit`,
/// certified, stopping as soon as the pieces settle it (the pin's `spline_at_most`):
/// `Some(true)` where it is proved at most `limit`, `Some(false)` where it is proved more,
/// `None` where `most` pieces (at most [`MAX_PIECES`]) or the rounding do not settle it.
///
/// # Errors
///
/// [`LengthError::Width`] for a limit not finite or negative; [`LengthError::Span`] where a
/// piece has no bracket.
pub fn at_most_by_halving<S: Pieces>(
    parts: Vec<(S, f64, f64)>,
    limit: f64,
    most: usize,
) -> Result<Option<bool>, LengthError> {
    if !(limit.is_finite() && limit >= 0.0) {
        return Err(LengthError::Width { width: limit });
    }
    if parts.is_empty() {
        return Ok(Some(true));
    }
    let mut h = Halving::of(parts)?;
    let mut pieces = h.queue.len();
    let mut halvings = 0_usize;
    let most = most.min(MAX_PIECES);
    loop {
        if halvings.is_multiple_of(SUM_EVERY)
            && let Some((lower, upper)) = h.bracket()
        {
            if upper <= limit {
                return Ok(Some(true));
            }
            if lower > limit {
                return Ok(Some(false));
            }
        }
        if pieces >= most {
            return Ok(None);
        }
        match h.halve()? {
            Some(true) => {
                pieces += 1;
                halvings += 1;
            }
            Some(false) => {}
            None => return Ok(None),
        }
    }
}

impl NurbsCurve<3> {
    /// The curve's length over `range` as a certified bracket, its pieces halved until it is
    /// no wider than `width` (module docs). A bracket wider than asked is returned as it
    /// stands, certified, with [`LengthBracket::short`] naming why.
    ///
    /// # Errors
    ///
    /// [`LengthError::Width`] for a width not finite or negative; [`LengthError::Range`] for a
    /// range not within the domain; [`LengthError::Degree`]; [`LengthError::Span`] for a span
    /// whose weights or numbers have no certified points.
    pub fn length_bracket(
        &self,
        range: Extent1d,
        width: f64,
    ) -> Result<LengthBracket, LengthError> {
        if !(width.is_finite() && width >= 0.0) {
            return Err(LengthError::Width { width });
        }
        let empty = |pieces| LengthBracket {
            lower: 0.0,
            upper: 0.0,
            pieces,
            short: None,
        };
        if range.max() <= range.min() {
            let domain = self.domain();
            if !(domain.min() <= range.min() && range.max() <= domain.max()) {
                return Err(LengthError::Range { range, domain });
            }
            return Ok(empty(0));
        }
        bracket_by_halving(spans_of(self, range)?, width)
    }

    /// Whether the curve's length over `range` is at most `limit`, certified, stopping as soon
    /// as the pieces settle it (the pin's `spline_at_most`): `Some(true)` where it is proved at
    /// most `limit`, `Some(false)` where it is proved more, `None` where `most` pieces (at
    /// most [`MAX_PIECES`]) or the rounding do not settle it.
    ///
    /// # Errors
    ///
    /// As [`NurbsCurve::length_bracket`], with [`LengthError::Width`] for the limit.
    pub fn length_at_most(
        &self,
        range: Extent1d,
        limit: f64,
        most: usize,
    ) -> Result<Option<bool>, LengthError> {
        if !(limit.is_finite() && limit >= 0.0) {
            return Err(LengthError::Width { width: limit });
        }
        if range.max() <= range.min() {
            return Ok(Some(true));
        }
        at_most_by_halving(spans_of(self, range)?, limit, most)
    }
}
