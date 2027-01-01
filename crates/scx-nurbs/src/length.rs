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
//! **Simpson's rule** (the pin's, #33821). For a piece of degree up to 16 (rational or not)
//! with speed proved positive, Simpson's rule with an interval remainder also bounds its length
//! (`length/simpson.rs`); [`NurbsCurve::length_bracket`] keeps the intersection of the two
//! brackets. Its remainder falls with the fifth power of the piece length, the total with the
//! fourth, so a halving narrows it about 16 times where the cone's narrows 4 times: a long,
//! winding curve (a helix of many turns) reaches a narrow bracket within [`MAX_PIECES`], and
//! many fewer pieces need to carry the rounding of their control points.
//! [`NurbsCurve::length_at_most`] takes the cone alone, as the pin's `spline_at_most` does.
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
//! **The piece's own rounding** (PF2990, not the pin's). A point blossomed on a short piece
//! carries the span's rounding, `gamma_(9p + 3) M`, however short the piece, so a bracket of a
//! short sub-range floored at the span's size. The differences the cone and the speed take,
//! `p (q_(i+1) - q_i)`, are instead blossomed from the span's derivative points, `p (h_(s+1) -
//! h_s) / (t_(s+p) - t_s)`, each within `gamma_7` of `p (|h_s| + |h_(s+1)|) / dt` (`R`, the
//! points within `gamma_3` of themselves), on the piece times `b - a`: within `gamma_(9p + 3)
//! R (b - a)`, the piece's share of the span. The chord is taken the same way where that is
//! narrower, `(h_b - h_a) / w_b - h_a (w_b - w_a) / (w_a w_b)` with the differences the
//! derivative points' sums, each term's rounding carried through the weights' (`w >= w_min`).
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
use std::borrow::Cow;
use std::collections::BinaryHeap;

use scx_num::certified::gamma;
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::vector3d::Vec3;

use crate::{NurbsCurve, weights_near_one};

mod simpson;

/// The most pieces a bracket is halved into before it is returned as it stands (the pin's
/// `length_bound::MAX_PIECES`, `1 << 16`).
pub const MAX_PIECES: usize = 1 << 16;

/// The least difference [`Span::piece`] takes from the derivative, `2^-450`: its squares,
/// and their products with the weights, stay normal.
const TINY: f64 = 3.439_552_567_074_349_4e-136;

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
    /// An ellipse's range is so far from 0 that the quarter turns it is cut at are not told apart.
    Quarters {
        /// The range's lower end.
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
            Self::Quarters { .. } => "length_quarters",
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
            Self::Quarters { at } => {
                write!(f, "the quarter turns from {at} on are not told apart")
            }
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
    /// The derivative's homogeneous B-spline points on the span, `p (h_(s+1) - h_s) /
    /// (t_(s+p) - t_s)` (degree `p - 1`, knots `t_1 ..= t_(2p-2)` of `knots`).
    deriv: Vec<H>,
    /// The rounding of a blossomed derivative point, of its point and of its weight, per unit
    /// of the piece's parameter: a piece `[a, b]` takes `(b - a)` times it (PF2990).
    rounding_d: (f64, f64),
    /// Whether its pieces may take the derivative's points: the range asked on it is short
    /// enough that their rounding is well below the points' ([`Span::for_part`]).
    fine: bool,
    /// Whether its pieces are also enclosed by Simpson's rule ([`Span::narrowed`]).
    narrow: bool,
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

/// The blossom `b(a, .., a, b, .., b)` of the degree-`p` points over `knots` (`2p` of them),
/// homogeneous, `a` taken `first` times, in `d` (de Boor's algorithm, one parameter per level).
fn blossom(
    points: &[H],
    knots: &[f64],
    p: usize,
    (first, a, b): (usize, f64, f64),
    d: &mut Vec<H>,
) -> H {
    d.clear();
    d.extend_from_slice(points);
    for r in 1..=p {
        let ur = if r <= first { a } else { b };
        for i in (r..=p).rev() {
            let (Some(&lo), Some(&hi)) = (knots.get(i - 1), knots.get(i + p - r)) else {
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

/// `2^64`.
const FAR: f64 = 18_446_744_073_709_551_616.0;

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
        let j = knots
            .partition_point(|&t| t <= mid)
            .checked_sub(1)?
            .min(last);
        let first = j.checked_sub(p)?;
        let span = cpts.get(first..=j)?;
        let p0 = *span.first()?;
        // Products of three weights are taken below, which weights far from 1 put out of range:
        // those not within `2^64` of it are scaled.
        let near = match weights {
            Some(w) => {
                let w = w.get(first..=j)?;
                let most = w.iter().copied().fold(0.0, f64::max);
                let ordinary = (FAR.recip()..=FAR).contains(&most);
                Some(if ordinary {
                    Cow::Borrowed(w)
                } else {
                    weights_near_one(w)?
                })
            }
            None => None,
        };
        let w_of = |i: usize| near.as_ref().map_or(Some(1.0), |w| w.get(i).copied());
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
        // the derivative's points: each a rounded difference over a knot difference, from points
        // within `gamma_3` of their own size, so within `gamma_7` of `p (|h_s| + |h_(s+1)|) / dt`
        let pf = p as f64;
        let mut deriv = Vec::with_capacity(p);
        let (mut reach_x, mut reach_w) = (0.0_f64, 0.0_f64);
        for (s, w) in points.windows(2).enumerate() {
            let [h0, h1] = w else { continue };
            let dt = local.get(s + p)? - local.get(s)?;
            if !(dt.is_finite() && dt > 0.0) {
                return None;
            }
            let k = pf / dt;
            deriv.push(H {
                x: (h1.x - h0.x) * k,
                w: (h1.w - h0.w) * k,
            });
            reach_x = reach_x.max((h0.x.length() + h1.x.length()) * k);
            reach_w = reach_w.max((h0.w + h1.w) * k);
        }
        // the blossom's `p - 1` levels and the product with `b - a`
        let g_d = gamma(9 * p + 3);
        let rounding_d = (g_d * reach_x, g_d * reach_w);
        if !(rounding_d.0.is_finite() && rounding_d.1.is_finite()) {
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
            deriv,
            rounding_d,
            fine: false,
            narrow: false,
        })
    }

    /// The span for the part `[lo, hi]` of the range asked: its pieces take the derivative's
    /// points where the part is short enough that their rounding over it is under a 64th of
    /// the points' (PF2990). A part as long as its span keeps the points' rounding and their
    /// floor: halving it to the derivative's would only reach the piece cap at many times the
    /// cost (the cubic over its domain asked no width, 0.54G to 2.5G).
    fn for_part(mut self, lo: f64, hi: f64) -> Self {
        self.fine = 64.0 * self.rounding_d.0 * (hi - lo) < 2.0 * self.p as f64 * self.rounding;
        self
    }

    /// The span for a caller that needs a narrow bracket ([`NurbsCurve::length_bracket`]): its
    /// pieces are also enclosed by Simpson's rule, whose remainder falls with the fifth power
    /// of the piece's length (the total's with the fourth), so a halving narrows it about 16
    /// times where the cone's narrows 4 times (the pin's `spline_bound` takes `narrow_piece`,
    /// its `spline_at_most` the cone alone, #33821).
    fn narrowed(mut self) -> Self {
        self.narrow = true;
        self
    }

    /// The blossom `b(a, .., a, b, .., b)` on this span, homogeneous, `a` taken `first`
    /// times, in `d`.
    fn blossom(&self, first: usize, a: f64, b: f64, d: &mut Vec<H>) -> H {
        blossom(&self.points, &self.knots, self.p, (first, a, b), d)
    }

    /// The homogeneous Bezier points of the curve on `[a, b]` within this span: point `i` is
    /// the blossom of `p - i` copies of `a` and `i` of `b`.
    pub(crate) fn bezier(&self, a: f64, b: f64) -> Vec<H> {
        let mut d = Vec::with_capacity(self.p + 1);
        (0..=self.p)
            .map(|i| self.blossom(self.p - i, a, b, &mut d))
            .collect()
    }

    /// The Bezier points of the curve's homogeneous derivative in the piece's own parameter on
    /// `[a, b]`, `p (q_(i+1) - q_i)` for its Bezier points `q`: `b - a` times the derivative's
    /// blossoms (PF2990), so their rounding is the piece's, not the span's.
    fn hodograph(&self, a: f64, b: f64) -> (Vec<Vec3>, Vec<f64>) {
        let q = self.p - 1;
        let knots = self.knots.get(1..2 * q + 1).unwrap_or(&[]);
        let ba = b - a;
        let mut d = Vec::with_capacity(self.p);
        (0..self.p)
            .map(|i| {
                let h = blossom(&self.deriv, knots, q, (q - i, a, b), &mut d);
                (h.x * ba, h.w * ba)
            })
            .unzip()
    }

    /// The bracket of the piece `[a, b]` (module docs). `None` for a piece outside the span,
    /// where the rounding bound does not hold.
    ///
    /// Its differences are first taken from its points; on a span asked over a short part
    /// ([`Span::for_part`]), where the span's rounding is then more than a sixteenth of the
    /// part halving narrows and the derivative's points would round less, they are taken again
    /// from those (PF2990) and the narrower bracket kept: a piece far above its floor pays for
    /// one, a short piece's for both.
    ///
    /// A span asked for a narrow bracket ([`Span::narrowed`]) also encloses the piece's length
    /// by Simpson's rule ([`simpson::length`]) and keeps the intersection of the two (the
    /// pin's `Span::narrow_piece`, #33821). `None` too where the two enclosures are disjoint
    /// (the pin's `LengthNotEnclosed`), which sound enclosures never are.
    fn piece(&self, a: f64, b: f64) -> Option<Piece> {
        if !(self.start <= a && a < b && b <= self.end) {
            return None;
        }
        let pts = self.bezier(a, b);
        let cone = self.cone_piece(a, b, &pts)?;
        if !self.narrow {
            return Some(cone);
        }
        let Some((length, remainder_width)) = simpson::length(&pts, self.rounding, self.rounding_w)
        else {
            return Some(cone);
        };
        let lower = cone.lower.max(length.lo);
        let upper = cone.upper.min(length.hi);
        if lower > upper {
            return None;
        }
        // the part halving narrows: the remainder's where Simpson's bracket is the narrower
        let geometric = if length.hi - length.lo < cone.upper - cone.lower {
            remainder_width
        } else {
            cone.geometric
        };
        Some(Piece {
            a,
            b,
            lower,
            upper,
            geometric: geometric.min(upper - lower),
        })
    }

    /// The tangent cone's bracket of the piece `[a, b]` on its Bezier points `pts` (the pin's
    /// `Span::cone_piece`, with PF2990's second pass on the derivative's points).
    #[allow(clippy::cast_precision_loss)] // a degree
    fn cone_piece(&self, a: f64, b: f64, pts: &[H]) -> Option<Piece> {
        let first = self.piece_on(a, b, pts, None)?;
        let rounding = (first.upper - first.lower) - first.geometric;
        let from_points = 2.0 * self.p as f64 * self.rounding;
        if !(self.fine
            && rounding > first.geometric / 16.0
            && self.rounding_d.0 * (b - a) < from_points)
        {
            return Some(first);
        }
        let (dh, dw) = self.hodograph(a, b);
        // the squares of the point's differences (the chord's and the cone's lengths) must not
        // underflow: below `2^-450`, times the least weight, the pass is not taken
        let reach = dh.iter().fold(0.0_f64, |m, v| m.max(v.max_dimension()));
        let w_least = pts.iter().fold(f64::INFINITY, |m, h| m.min(h.w));
        if reach * w_least.min(1.0) < TINY || reach.is_nan() {
            return Some(first);
        }
        let again = self.piece_on(a, b, pts, Some((dh, dw)))?;
        Some(if again.upper - again.lower < first.upper - first.lower {
            again
        } else {
            first
        })
    }

    /// [`Span::piece`] on the piece's Bezier points `pts`, its differences from the points
    /// (`None`) or the derivative's ([`Span::hodograph`]).
    #[allow(clippy::cast_precision_loss)] // a degree
    fn piece_on(
        &self,
        a: f64,
        b: f64,
        pts: &[H],
        hodograph: Option<(Vec<Vec3>, Vec<f64>)>,
    ) -> Option<Piece> {
        let open = |lower: f64| Piece {
            a,
            b,
            lower,
            upper: f64::INFINITY,
            geometric: f64::INFINITY,
        };
        let (&h0, &h1) = (pts.first()?, pts.last()?);
        let (e, ew) = (self.rounding, self.rounding_w);
        // the least weight on the piece: its Bezier weights' least less their rounding, the
        // weight a convex combination of them, where that is above the span's (PF2990)
        let wl = self
            .w_min
            .max(pts.iter().fold(f64::INFINITY, |m, h| m.min(h.w)) - ew);
        let size = pts.iter().fold(0.0_f64, |m, h| m.max(h.x.length() / h.w));
        let e_point = (e + size * ew) / wl + gamma(2) * size;
        // the chord two ways, each with its rounding, the narrower kept: from the ends (the
        // span's rounding), and as the derivative's sum (the piece's, PF2990),
        // `(h_b - h_a) / w_b - h_a (w_b - w_a) / (w_a w_b)`, `h_b - h_a` the sum of `dh / p`
        let p = self.p;
        let pf = p as f64;
        let n = 2 * p - 1;
        let ends = h1.x * (1.0 / h1.w) - h0.x * (1.0 / h0.w);
        let ends_slack = 2.0 * 3.0_f64.sqrt() * e_point;
        let summed = hodograph.is_some();
        let ((dh, dw), (e_dx, e_dw)) = match hodograph {
            Some(d) => (
                d,
                (self.rounding_d.0 * (b - a), self.rounding_d.1 * (b - a)),
            ),
            // each difference of two points, each within the span's rounding
            None => (
                pts.windows(2)
                    .map(|w| match w {
                        [x, y] => ((y.x - x.x) * pf, (y.w - x.w) * pf),
                        _ => (Vec3::ZERO, 0.0),
                    })
                    .unzip(),
                (2.0 * pf * e, 2.0 * pf * ew),
            ),
        };
        let (chord, slack) = match summed.then(|| {
            let g_sum = gamma(p + 1);
            let sh = dh.iter().fold(0.0, |m, v| m + v.length()) / pf;
            let sw = dw.iter().fold(0.0, |m, v| m + v.abs()) / pf;
            let dx = dh.iter().fold(Vec3::ZERO, |m, v| m + *v) * (1.0 / pf);
            let dwt = dw.iter().sum::<f64>() / pf;
            let (e_sx, e_sw) = (e_dx + g_sum * sh, e_dw + g_sum * sw);
            let h0l = h0.x.length();
            let w_hi = pts.iter().fold(0.0_f64, |m, h| m.max(h.w)) + ew;
            let summed_chord = dx * (1.0 / h1.w) - h0.x * (dwt / (h0.w * h1.w));
            let summed_slack = 3.0_f64.sqrt()
                * ((e_sx / wl + sh * ew / (wl * wl))
                    + (e * sw + h0l * e_sw) / (wl * wl)
                    + h0l * sw * ew * (2.0 * w_hi + ew) / (wl * wl * wl * wl)
                    + gamma(6) * (sh / wl + h0l * sw / (wl * wl)));
            (summed_chord, summed_slack)
        }) {
            Some((chord, slack)) if slack.is_finite() && slack < ends_slack => (chord, slack),
            _ => (ends, ends_slack),
        };
        let c = chord.length();
        let slack = slack + gamma(4) * c;
        let lower = (c - slack).max(0.0);
        let dh_max = dh.iter().fold(0.0_f64, |m, v| m.max(v.length()));
        let dw_max = dw.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
        let h_max = pts.iter().fold(0.0_f64, |m, h| m.max(h.x.length()));
        let w_max = pts.iter().fold(0.0_f64, |m, h| m.max(h.w));
        // the inputs' rounding carried into a coefficient, a norm of per-coordinate bounds: the
        // derivative's points at the piece's rounding, the points and weights at the span's
        let input = 3.0_f64.sqrt()
            * ((e_dx * w_max + dh_max * ew) + (e * dw_max + h_max * e_dw))
            * (1.0 + gamma(4));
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
        let mut widest = 0.0_f64;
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
            widest = widest.max(phi);
        }
        // On [0, pi/2) cosine is decreasing and fmath rounds to nearest,
        // which preserves the order. The widest angle therefore gives the
        // same minimum cosine. An empty cone keeps cos(0) = 1.
        let cos_phi = fmath::cos(widest);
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
    /// The first pieces: each part over its range. `pay` is asked for nothing at every
    /// [`SUM_EVERY`]th, a poll.
    fn of<E: From<LengthError>>(
        parts: Vec<(S, f64, f64)>,
        pay: &mut impl FnMut(u64) -> Result<(), E>,
    ) -> Result<Self, E> {
        let mut spans = Vec::with_capacity(parts.len());
        let mut queue = BinaryHeap::with_capacity(parts.len());
        for (k, (span, lo, hi)) in parts.into_iter().enumerate() {
            if k.is_multiple_of(SUM_EVERY) {
                pay(0)?;
            }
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
/// knot span. `pay` is asked for all of them before the first is made, the knots inside the range by
/// their multiplicity and one more, and for nothing at every [`SUM_EVERY`]th, a poll.
fn spans_of<E: From<LengthError>>(
    c: &NurbsCurve<3>,
    range: Extent1d,
    narrow: bool,
    pay: &mut impl FnMut(u64) -> Result<(), E>,
) -> Result<Vec<(Span, f64, f64)>, E> {
    let domain = c.domain();
    let (a, b) = (range.min(), range.max());
    if !(a.is_finite() && b.is_finite() && domain.min() <= a && b <= domain.max()) {
        return Err(LengthError::Range { range, domain }.into());
    }
    if c.degree() == 0 {
        return Err(LengthError::Degree.into());
    }
    let knots = c.knots();
    let first = knots.partition_point(|&t| t <= a);
    let inside = first..knots.partition_point(|&t| t < b).max(first);
    let inside = knots.get(inside).unwrap_or_default();
    pay(units(inside.len()).saturating_add(1))?;
    let mut breaks = Vec::with_capacity(inside.len() + 2);
    breaks.push(a);
    breaks.extend_from_slice(inside);
    breaks.push(b);
    breaks.dedup();
    let mut parts = Vec::with_capacity(breaks.len());
    for (k, w) in breaks.windows(2).enumerate() {
        if k.is_multiple_of(SUM_EVERY) {
            pay(0)?;
        }
        let [lo, hi] = *w else { continue };
        if hi <= lo {
            continue;
        }
        // read at its lower end: the middle of a part one rounding long rounds onto its upper
        // end, which is the next span's where that end is a knot (PF8637)
        let span = Span::of(c, lo).ok_or(LengthError::Span { at: lo })?;
        let span = span.for_part(lo, hi);
        parts.push((if narrow { span.narrowed() } else { span }, lo, hi));
    }
    Ok(parts)
}

/// A count of pieces as work.
fn units(pieces: usize) -> u64 {
    u64::try_from(pieces).unwrap_or(u64::MAX)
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
    halved(parts, width, f64::INFINITY, &mut |_| Ok(()))
}

/// [`bracket_by_halving`] of a length that is proved at most `limit`, `None` where it is not: the
/// halving ends as soon as the length is proved more. `pay` is asked for each further piece before it
/// is made, the `parts` being the caller's, and for nothing, a poll, at every [`SUM_EVERY`]th of the
/// `parts` and before the answer; its error ends the halving.
///
/// # Errors
///
/// As [`bracket_by_halving`], [`LengthError::Width`] for the limit too; those of `pay`.
pub fn bracket_up_to_by_halving<S: Pieces, E: From<LengthError>>(
    parts: Vec<(S, f64, f64)>,
    limit: f64,
    width: f64,
    pay: &mut impl FnMut(u64) -> Result<(), E>,
) -> Result<Option<LengthBracket>, E> {
    sizes([limit, width])?;
    let b = halved(parts, width, limit, pay)?;
    Ok((b.upper <= limit).then_some(b))
}

/// A limit and a width, each finite and not negative.
fn sizes(of: [f64; 2]) -> Result<(), LengthError> {
    match of.into_iter().find(|x| !(x.is_finite() && *x >= 0.0)) {
        Some(width) => Err(LengthError::Width { width }),
        None => Ok(()),
    }
}

/// The halving of [`bracket_by_halving`], ended too where the length is proved more than `limit`.
fn halved<S: Pieces, E: From<LengthError>>(
    parts: Vec<(S, f64, f64)>,
    width: f64,
    limit: f64,
    pay: &mut impl FnMut(u64) -> Result<(), E>,
) -> Result<LengthBracket, E> {
    let (Some(first), Some(last)) = (parts.first(), parts.last()) else {
        return Ok(LengthBracket {
            lower: 0.0,
            upper: 0.0,
            pieces: 0,
            short: None,
        });
    };
    let at = 0.5 * (first.1 + last.2);
    let mut h = Halving::of(parts, pay)?;
    let mut pieces = h.queue.len();
    let mut halvings = 0_usize;
    let mut floored = false;
    while pieces < MAX_PIECES {
        if halvings.is_multiple_of(SUM_EVERY)
            && h.bracket()
                .is_some_and(|(lo, hi)| hi - lo <= width || lo > limit)
        {
            break;
        }
        pay(1)?;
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
    pay(0)?;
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
    at_most_by_halving_paid(parts, limit, most, &mut |_| Ok(()))
}

/// [`at_most_by_halving`], the same answer, each further piece paid for: `pay` is asked for it
/// before it is made, the `parts` being the caller's, and for nothing, a poll, at every
/// [`SUM_EVERY`]th of the `parts` and before the answer; its error ends the halving.
///
/// # Errors
///
/// As [`at_most_by_halving`]; those of `pay`.
pub fn at_most_by_halving_paid<S: Pieces, E: From<LengthError>>(
    parts: Vec<(S, f64, f64)>,
    limit: f64,
    most: usize,
    pay: &mut impl FnMut(u64) -> Result<(), E>,
) -> Result<Option<bool>, E> {
    sizes([limit, 0.0])?;
    if parts.is_empty() {
        return Ok(Some(true));
    }
    let mut h = Halving::of(parts, pay)?;
    let mut pieces = h.queue.len();
    let mut halvings = 0_usize;
    let most = most.min(MAX_PIECES);
    // the pieces' answer, `None` where their bracket holds the limit
    let settled = |h: &Halving<S>| {
        h.bracket().and_then(|(lower, upper)| {
            if upper <= limit {
                Some(true)
            } else if lower > limit {
                Some(false)
            } else {
                None
            }
        })
    };
    loop {
        if halvings.is_multiple_of(SUM_EVERY)
            && let Some(answer) = settled(&h)
        {
            pay(0)?;
            return Ok(Some(answer));
        }
        // at the cap or the floor, the bracket as it stands, summed once more (PF2991: it was
        // left unread between sums, a hyperbola's two pieces settling it unasked)
        if pieces >= most {
            pay(0)?;
            return Ok(settled(&h));
        }
        pay(1)?;
        match h.halve()? {
            Some(true) => {
                pieces += 1;
                halvings += 1;
            }
            Some(false) => {}
            None => return Ok(settled(&h)),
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
        bracket_by_halving(
            spans_of(self, range, true, &mut |_| Ok::<_, LengthError>(()))?,
            width,
        )
    }

    /// [`NurbsCurve::length_bracket`] of a length that is proved at most `limit`, `None` where it is
    /// not ([`bracket_up_to_by_halving`]). `pay` is asked for every piece before it is made, those the
    /// knots cut among them, and for nothing, a poll, as the pieces go and before the answer. Its error
    /// ends the search: a caller's allowance and its stop.
    ///
    /// # Errors
    ///
    /// As [`NurbsCurve::length_bracket`], [`LengthError::Width`] for the limit too; those of `pay`.
    pub fn length_up_to<E: From<LengthError>>(
        &self,
        range: Extent1d,
        limit: f64,
        width: f64,
        pay: &mut impl FnMut(u64) -> Result<(), E>,
    ) -> Result<Option<LengthBracket>, E> {
        sizes([limit, width])?;
        let parts = if range.max() > range.min() {
            spans_of(self, range, true, pay)?
        } else {
            // of no length, where it is within the domain
            self.length_bracket(range, width)?;
            Vec::new()
        };
        bracket_up_to_by_halving(parts, limit, width, pay)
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
        self.length_at_most_paid(range, limit, most, &mut |_| Ok(()))
    }

    /// [`NurbsCurve::length_at_most`], the same answer, each piece paid for before it is made
    /// ([`at_most_by_halving_paid`]), those the knots cut too: `most` bounds the halving and not them,
    /// of which there are as many as `range` holds knots.
    ///
    /// # Errors
    ///
    /// As [`NurbsCurve::length_at_most`]; those of `pay`.
    pub fn length_at_most_paid<E: From<LengthError>>(
        &self,
        range: Extent1d,
        limit: f64,
        most: usize,
        pay: &mut impl FnMut(u64) -> Result<(), E>,
    ) -> Result<Option<bool>, E> {
        sizes([limit, 0.0])?;
        if range.max() <= range.min() {
            return Ok(Some(true));
        }
        at_most_by_halving_paid(spans_of(self, range, false, pay)?, limit, most, pay)
    }
}
