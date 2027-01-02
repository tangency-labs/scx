// Written for solidcorex. Apache-2.0.
//! How far a surface runs across one side of a face's parameter box, as a certified
//! enclosure: [`NurbsSurface::length_across_side`] (the pin's `Surface::length_across_side`,
//! `surface/side.rs`, which has no upstream). Extending a sheet by a distance solves for the
//! extension whose length across is the distance (`scx_surface::extend_by_distance`).
//!
//! **Method.** The iso curve through the middle of the side, from the side to the end of the
//! surface's domain, is cut into its Bezier pieces, and each piece into leaves (each leaf
//! cut from its piece directly, so the cuts' rounding does not grow with depth) until on
//! every leaf the control polygon's length `q` and the chord `c` differ by at most `rel c`.
//! The leaf's arc length `s` satisfies `c <= s <= q`: the chord is the shortest path, and a
//! rational Bezier curve with positive weights crosses a plane no more often than its
//! polygon (variation diminishing), so by the Crofton formula it is no longer than it. The
//! gap `q - c` falls with the square of a leaf's parameter length, so halving divides it by
//! about 4: a quarter circle needs about `0.6 / sqrt(rel)` leaves. Past [`MAX_LEAVES`]
//! leaves the length is refused ([`AcrossError::Leaves`]).
//!
//! **Rounding**, in two parts. The leaves enclose the length of the pieces as computed: each
//! leaf's points are within its cut's rounding of its piece's (`2 p` de Casteljau levels),
//! so its chord is within twice that and its polygon within `2 p` times it, and the sums
//! round by `gamma_(N + 6 + p)`. The pieces' points are within the iso's and the pieces'
//! making of the exact curve's (`Rounding`), and the length moves by at most the integral of
//! the derivative's change, bounded per piece in closed form (`PieceBounds`).
//!
//! **Sized on the length, not the part.** The curve is measured on the net in difference
//! form about one column (`differenced`: the joint's, where the side is a knot of
//! multiplicity `p`, as an extension's joint is; else the heaviest the pieces use), so the
//! magnitudes the rounding is sized by are the measured span's own, not the part's size or
//! its distance from the origin. On a rational net the measured curve is the iso less
//! `r / w(t)`, `|r|` bounded from the reference point's own making: its length moves by at
//! most `|r| int |w'| / w^2` a piece.
//!
//! **Against the pin.** The pin decomposes the iso into Bezier segments by knot insertion
//! (`decompose_bez`) and counts `p` levels for it. A point there can pass through the
//! insertions of both knots that end its segment, so here each span's Bezier points are
//! blossomed from the span's own `p + 1` control points (de Boor, exactly `p` levels each),
//! the count the pin's bound assumes; its least denominator is the span's own length, so a
//! span with an end of multiplicity below `p` counts in the coefficients' ratio
//! (`decomposed_window`). A span both of whose ends are joints forms only the coefficients 0
//! and 1, exact. The pin's `form_of` (an analytic kind's NURBS form, a blend's net) is the
//! caller's here: this measures a [`NurbsSurface`]. [`NurbsSurface::side_diameter`] (whether
//! a side collapses to a point) reads the same pieces.
//!
//! | solidcore at the pin (`surface/side.rs`) | here |
//! |---|---|
//! | `BoxSide`, `is_u`, `is_high`, `point`, `at`, `param` | [`Boundary`] and private `side_line` |
//! | `Across`, `Bracket::mid` | [`Across`], [`Across::mid`] |
//! | `Surface::length_across_side` | [`NurbsSurface::length_across_side`] |
//! | `Surface::side_diameter` and its `Bracket` | [`NurbsSurface::side_diameter`], [`SideDiameter`] |
//! | `joint_column`, `Window`, `support_meets`, `heaviest_column`, `resolution_of`, `differenced` | the same private names |
//! | `Rounding::local`, `of`, `with_ratio_in`, `homogeneous`, `weight`, `point`, `knot_window`, `extraction_window`, `decomposed_window` | the same private names (`decomposed_window` for the blossomed spans, above) |
//! | `PieceBounds::of`, `moved`, `cut`, `iso_pieces`, `euclid` | the same private names |
//! | `MAX_LEAVES`, `NotConverged` past it | [`MAX_LEAVES`], [`AcrossError::Leaves`] |

// `!(a < b)` is the test that refuses a NaN too, as the pin's.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use core::fmt;
use core::ops::RangeInclusive;

use scx_num::certified::{UNIT, gamma};
use scx_num::error::ErrorKind;
use scx_num::extent2d::Extent2d;
use scx_nurbs::bezier;

use crate::{Boundary, Net, NurbsSurface, NurbsSurfaceError, ParamAxis};

/// The most leaves [`NurbsSurface::length_across_side`] subdivides into (the pin's
/// `MAX_LEAVES`).
pub const MAX_LEAVES: usize = 1 << 20;

/// A length across a side ([`NurbsSurface::length_across_side`]): its certified enclosure,
/// and the enclosure's width split into its parts.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Across {
    /// A proved lower bound of the length.
    pub lower: f64,
    /// A proved upper bound of the length.
    pub upper: f64,
    /// The truncation part: the leaves' control polygons less their chords, at most `rel` of
    /// the length when every leaf converged.
    pub truncation: f64,
    /// The rounding part: the sums' rounding and the leaves' and pieces' points'.
    pub rounding: f64,
    /// Whether every leaf met `rel`; a leaf too short to cut again before it did leaves the
    /// length not measured to `rel`.
    pub converged: bool,
    /// The stored net's own resolution of the length: how far the length can move when each
    /// stored coordinate of the points it is made of moves by one ulp (`8 p sqrt3 u M`, `M`
    /// their largest Euclidean coordinate). Not part of the enclosure; 0 for no length.
    pub resolution: f64,
}

impl Across {
    /// The enclosure's middle, the value to report.
    #[must_use]
    pub fn mid(&self) -> f64 {
        0.5 * (self.lower + self.upper)
    }

    /// No length: the side is the domain's end.
    const NONE: Self = Self {
        lower: 0.0,
        upper: 0.0,
        truncation: 0.0,
        rounding: 0.0,
        converged: true,
        resolution: 0.0,
    };

    /// No measurement: a piece's weight is not proved positive past its rounding.
    const UNMEASURED: Self = Self {
        lower: 0.0,
        upper: f64::INFINITY,
        truncation: f64::INFINITY,
        rounding: f64::INFINITY,
        converged: false,
        resolution: f64::INFINITY,
    };
}

/// The diameter of a side ([`NurbsSurface::side_diameter`]) as a certified enclosure: the
/// side collapses to a point within `tol` where `upper <= tol`, and does not where `lower >
/// tol` (the pin's `Bracket` from `side_diameter`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SideDiameter {
    /// A proved lower bound.
    pub lower: f64,
    /// A proved upper bound.
    pub upper: f64,
}

/// Why a length across a side, or a side's diameter, has no enclosure.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum AcrossError {
    /// `rel` is not in `(0, 1)`.
    Rel {
        /// The share asked.
        rel: f64,
    },
    /// A parameter of the box is outside the surface's domain (the pin's "a parameter is
    /// outside the surface's knots": never clamped to it).
    Outside {
        /// The parameter.
        at: f64,
    },
    /// The leaves passed [`MAX_LEAVES`] (the pin's `NotConverged`).
    Leaves,
    /// The side whose diameter is asked has no extent along it.
    NoExtent,
    /// The net's resolution, rounding, differences or reference point is not finite.
    NotBounded,
    /// The iso curve or the differenced net could not be made.
    Surface(NurbsSurfaceError),
}

impl AcrossError {
    /// The error's kind: [`ErrorKind::Exhausted`] for [`AcrossError::Leaves`], the surface
    /// error's for [`AcrossError::Surface`], else [`ErrorKind::Refused`].
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Leaves => ErrorKind::Exhausted,
            Self::Surface(e) => e.kind(),
            _ => ErrorKind::Refused,
        }
    }

    /// The cause's stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Rel { .. } => "across_rel",
            Self::Outside { .. } => "across_outside",
            Self::Leaves => "across_leaves",
            Self::NoExtent => "across_no_extent",
            Self::NotBounded => "across_not_bounded",
            Self::Surface(e) => e.name(),
        }
    }
}

impl fmt::Display for AcrossError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Rel { rel } => write!(f, "a share of {rel} is not in (0, 1)"),
            Self::Outside { at } => write!(f, "the parameter {at} is outside the surface's domain"),
            Self::Leaves => write!(f, "the length needs more than {MAX_LEAVES} leaves"),
            Self::NoExtent => f.write_str("the side has no extent"),
            Self::NotBounded => f.write_str("the net's rounding is not bounded"),
            Self::Surface(e) => write!(f, "the iso curve across is not made: {e}"),
        }
    }
}

impl std::error::Error for AcrossError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Surface(e) => Some(e),
            _ => None,
        }
    }
}

impl From<NurbsSurfaceError> for AcrossError {
    fn from(e: NurbsSurfaceError) -> Self {
        Self::Surface(e)
    }
}

/// A homogeneous point `(w x, w y, w z, w)`.
type H = [f64; 4];

/// A rational Bezier piece in homogeneous coordinates.
type Piece = Vec<H>;

/// The surface's homogeneous point `[i along u][j along v]` (weight 1 on a polynomial net).
fn homogeneous(s: &NurbsSurface<3>, i: usize, j: usize) -> Option<H> {
    if let (Some(wp), Some(w)) = (s.weighted_points(), s.weights()) {
        let [x, y, z] = *wp.get(i, j)?;
        Some([x, y, z, *w.get(i, j)?])
    } else {
        let [x, y, z] = *s.points().get(i, j)?;
        Some([x, y, z, 1.0])
    }
}

/// The column of the direction measured along (knots `along`, degree `dp`) that the iso
/// curve's point at `from` is, when `from` is a knot of multiplicity `dp` or more, taken on
/// `to`'s side of a knot of multiplicity `dp + 1`. `None` otherwise.
fn joint_column(along: &[f64], dp: usize, from: f64, to: f64) -> Option<usize> {
    let mult = along.iter().filter(|&&x| x == from).count();
    if dp == 0 || mult < dp {
        return None;
    }
    if to > from {
        // `u_(s+1) = .. = u_(s+dp) = from`, the last copy `s + dp`
        along.iter().rposition(|&x| x == from)?.checked_sub(dp)
    } else {
        // the first copy `s + 1`
        along.iter().position(|&x| x == from)?.checked_sub(1)
    }
}

/// The control indices of degree `deg` on the knots `k` whose basis function's support
/// `[k_i, k_(i + deg + 1)]` meets `[lo, hi]` (closed). Every index where none does.
fn support_meets(k: &[f64], deg: usize, lo: f64, hi: f64) -> RangeInclusive<usize> {
    let count = k.len().saturating_sub(deg + 1);
    let meets = |i: usize| matches!((k.get(i), k.get(i + deg + 1)), (Some(&a), Some(&b)) if a <= hi && b >= lo);
    let first = (0..count).find(|&i| meets(i));
    let last = (0..count).rev().find(|&i| meets(i));
    match (first, last) {
        (Some(f), Some(l)) => f..=l,
        _ => 0..=count.saturating_sub(1),
    }
}

/// The net's points the iso curve's pieces over `[from, to]` at `fixed` are made of: across,
/// the rows whose support holds `fixed`; along, those whose support meets `[from, to]`, and
/// past a joint ([`joint_column`]) only those on `to`'s side of it, the joint's included.
struct Window {
    along_u: bool,
    along: RangeInclusive<usize>,
    held: RangeInclusive<usize>,
    joint: Option<usize>,
    up: bool,
}

impl Window {
    fn of(s: &NurbsSurface<3>, along_u: bool, fixed: f64, from: f64, to: f64) -> Self {
        let (a_axis, h_axis) = if along_u {
            (ParamAxis::U, ParamAxis::V)
        } else {
            (ParamAxis::V, ParamAxis::U)
        };
        let (along, dp) = (s.knots(a_axis), s.knot_vector(a_axis).degree());
        let (held, dq) = (s.knots(h_axis), s.knot_vector(h_axis).degree());
        let (a, b) = (from.min(to), from.max(to));
        Self {
            along_u,
            along: support_meets(along, dp, a, b),
            held: support_meets(held, dq, fixed, fixed),
            joint: joint_column(along, dp, from, to),
            up: to > from,
        }
    }

    /// Whether the point `[i along u][j along v]` enters the pieces.
    fn keeps(&self, i: usize, j: usize) -> bool {
        let (ia, ih) = if self.along_u { (i, j) } else { (j, i) };
        let side = match self.joint {
            Some(s) if self.up => ia >= s,
            Some(s) => ia <= s,
            None => true,
        };
        self.along.contains(&ia) && side && self.held.contains(&ih)
    }
}

/// Every point of the net with its indices `[i along u][j along v]`.
fn net_points(s: &NurbsSurface<3>) -> impl Iterator<Item = (usize, usize, H)> + '_ {
    let (rows, cols) = (s.points().nrows(), s.points().ncols());
    (0..rows)
        .flat_map(move |i| (0..cols).filter_map(move |j| homogeneous(s, i, j).map(|h| (i, j, h))))
}

/// The column along the measured direction, among those `window` keeps, with the largest
/// weight in any kept row (the first of them; the window's first for a polynomial net).
fn heaviest_column(s: &NurbsSurface<3>, window: &Window) -> usize {
    let mut best = (*window.along.start(), f64::NEG_INFINITY);
    for (i, j, h) in net_points(s) {
        if !window.keeps(i, j) {
            continue;
        }
        let column = if window.along_u { i } else { j };
        if h[3] > best.1 || (h[3] == best.1 && column < best.0) {
            best = (column, h[3]);
        }
    }
    best.0
}

/// [`Across::resolution`] of the points `window` keeps: `8 p sqrt3 u M`, a few ulps wider
/// for its own rounding.
fn resolution_of(s: &NurbsSurface<3>, window: &Window) -> Result<f64, AcrossError> {
    let axis = if window.along_u {
        ParamAxis::U
    } else {
        ParamAxis::V
    };
    let dp = s.knot_vector(axis).degree();
    let mut m = 0.0_f64;
    for (i, j, [x, y, z, w]) in net_points(s) {
        if window.keeps(i, j) {
            m = m.max(x.abs().max(y.abs()).max(z.abs()) / w);
        }
    }
    #[allow(clippy::cast_precision_loss)] // a degree
    let res = 8.0 * dp as f64 * 3f64.sqrt() * UNIT * m * (1.0 + gamma(8));
    if res.is_finite() {
        Ok(res)
    } else {
        Err(AcrossError::NotBounded)
    }
}

/// `s`'s net in difference form about the column `col` along the measured direction: each
/// homogeneous point `(H, w)` made `(H - H_s - C (w - w_s), w)`, `H_s, w_s` the point of
/// column `col` in the same across row and `C` a fixed point; the weights kept. The iso of
/// the result at `fixed` is the iso translated by `C`, less the constant `(r, 0)`, `r =
/// H_s(fixed) - C w_s(fixed)`. Its points' magnitudes are the net's differences from the
/// column, not the part's size or position.
///
/// With it, the rounding of making it on each coordinate the window keeps: at most `gamma_1
/// (|D~| + |dH~| + 2 |C| |dw~|)`. A polynomial net's differences alone (`dw = 0`).
fn differenced(
    s: &NurbsSurface<3>,
    window: &Window,
    col: usize,
    c: [f64; 3],
) -> Result<(NurbsSurface<3>, f64), AcrossError> {
    let size = c[0].abs().max(c[1].abs()).max(c[2].abs());
    let g = gamma(2);
    let rational = s.is_rational();
    let (rows, cols) = (s.points().nrows(), s.points().ncols());
    let mut shift = 0.0_f64;
    let mut out = Vec::with_capacity(rows * cols);
    for i in 0..rows {
        for j in 0..cols {
            let (ri, rj) = if window.along_u { (col, j) } else { (i, col) };
            let (Some(p), Some(r)) = (homogeneous(s, i, j), homogeneous(s, ri, rj)) else {
                return Err(AcrossError::Surface(NurbsSurfaceError::Defect {
                    why: "the reference column is past the net",
                }));
            };
            let dh = [p[0] - r[0], p[1] - r[1], p[2] - r[2]];
            let (d, dw) = if rational {
                let dw = p[3] - r[3];
                (
                    [dh[0] - c[0] * dw, dh[1] - c[1] * dw, dh[2] - c[2] * dw],
                    dw,
                )
            } else {
                (dh, 0.0)
            };
            if window.keeps(i, j) {
                for (x, y) in d.iter().zip(dh) {
                    shift = shift.max(g * (x.abs() + y.abs() + 2.0 * size * dw.abs()));
                }
            }
            out.push(d);
        }
    }
    if !shift.is_finite() {
        return Err(AcrossError::NotBounded);
    }
    let (u, v) = (
        s.knot_vector(ParamAxis::U).clone(),
        s.knot_vector(ParamAxis::V).clone(),
    );
    let net = Net::new(rows, cols, out)?;
    let made = match s.weights() {
        Some(w) => NurbsSurface::from_homogeneous(u, v, net, w.clone())?,
        None => NurbsSurface::new(u, v, net, None)?,
    };
    Ok((made, shift))
}

/// The largest knot magnitude and the least nonzero span of the knots of `kv` from `margin`
/// indices under the last knot below `a` to `margin` over the first above `b`.
fn knot_window(kv: &[f64], a: f64, b: f64, margin: usize) -> (f64, f64) {
    let (lo, hi) = window_indices(kv, a, b, margin);
    let (mut kmax, mut smin) = (0.0_f64, f64::INFINITY);
    let window = kv
        .get(lo..=hi.min(kv.len().saturating_sub(1)))
        .unwrap_or(&[]);
    for (&x, &y) in window.iter().zip(window.iter().skip(1)) {
        kmax = kmax.max(x.abs()).max(y.abs());
        if y > x {
            smin = smin.min(y - x);
        }
    }
    (kmax, smin)
}

/// The indices [`knot_window`] reads.
fn window_indices(kv: &[f64], a: f64, b: f64, margin: usize) -> (usize, usize) {
    let lo = kv
        .iter()
        .position(|&x| x > a)
        .unwrap_or(kv.len())
        .saturating_sub(margin);
    let hi = kv
        .iter()
        .rposition(|&x| x < b)
        .unwrap_or(0)
        .saturating_add(margin);
    (lo, hi)
}

/// The largest knot magnitude and the least denominator of the iso's making at `t` in a
/// direction of degree `q` (knots `kv`): the knots read are `u_(s-q+1) .. u_(s+q)` and every
/// denominator spans `t`'s own span. A `t` with no span left of it is the net's start, its
/// row (no coefficient: `INFINITY`).
fn extraction_window(kv: &[f64], t: f64, q: usize) -> (f64, f64) {
    let Some(s) = kv.iter().rposition(|&x| x < t) else {
        return (t.abs(), f64::INFINITY);
    };
    let (lo, hi) = (s.saturating_add(1).saturating_sub(q), s.saturating_add(q));
    let mut kmax = t.abs();
    for (i, &x) in kv.iter().enumerate() {
        if i >= lo && i <= hi {
            kmax = kmax.max(x.abs());
        }
    }
    let span = match (kv.get(s), kv.get(s.saturating_add(1))) {
        (Some(&a), Some(&b)) if b > a => b - a,
        // `t` past the last knot: the net's end, its row
        _ => f64::INFINITY,
    };
    (kmax, span)
}

/// [`knot_window`] for the blossoming of the spans over `[a, b]` of a curve of degree `p`
/// (knots `kv`): a span's de Boor denominators each hold the span, so the least span read is
/// the least span in the window with an interior end of multiplicity below `p`; a span both
/// of whose ends are joints (multiplicity `p` or more, or the curve's ends) forms only the
/// coefficients 0 and 1, exactly. `INFINITY` when every span is such.
fn decomposed_window(kv: &[f64], a: f64, b: f64, p: usize) -> (f64, f64) {
    let margin = p.saturating_add(2);
    let (kmax, _) = knot_window(kv, a, b, margin);
    let (lo, hi) = window_indices(kv, a, b, margin);
    // the distinct knots in the window with their multiplicities in the whole vector
    let mut groups: Vec<(f64, usize)> = Vec::new();
    for (i, &x) in kv.iter().enumerate() {
        match groups.last_mut() {
            Some((y, m)) if *y == x => *m = m.saturating_add(1),
            _ if i >= lo && i <= hi => groups.push((x, 1)),
            _ => {}
        }
    }
    let (first, last) = (kv.first().copied(), kv.last().copied());
    let joint = |x: f64, m: usize| Some(x) == first || Some(x) == last || m >= p;
    let mut smin = f64::INFINITY;
    for (&(x, mx), &(y, my)) in groups.iter().zip(groups.iter().skip(1)) {
        if y > x && !(joint(x, mx) && joint(y, my)) {
            smin = smin.min(y - x);
        }
    }
    (kmax, smin)
}

/// How far a computed homogeneous point of a piece can be from the exact one: each level is
/// a combination `(1 - a) x + a y` whose coefficient rounds relative to the knots it is made
/// of (`|da| <= gamma_3 (|t| + |u_i| + |u_j|) / (u_j - u_i)`) and whose result rounds by
/// `gamma_3`, so a level moves a coordinate by at most `gamma_3 (1 + 6 K / S) 2 M`, `K` the
/// largest knot, `S` the least span, `M` the net's largest coordinate. The weight's move is
/// the same with `M` the largest weight. `L` levels move a coordinate by `L` of these; the
/// Euclidean point `H / w` then by `sqrt3 (2 L c' + u) M_H w_max / w_min^2`.
#[derive(Debug, Clone, Copy)]
struct Rounding {
    /// The relative move of one level.
    level: f64,
    /// `M_H w_max / w_min^2`.
    scale: f64,
    /// The net's largest homogeneous point coordinate (`x, y, z`).
    homogeneous: f64,
    /// The net's largest weight.
    weights: f64,
}

impl Rounding {
    /// The rounding of the pieces of the iso at `fixed` over `[from, to]` alone: the knots
    /// read are only those near them, and the points only those `window` keeps.
    fn local(
        s: &NurbsSurface<3>,
        window: &Window,
        fixed: f64,
        from: f64,
        to: f64,
    ) -> Result<Self, AcrossError> {
        let (a_axis, h_axis) = if window.along_u {
            (ParamAxis::U, ParamAxis::V)
        } else {
            (ParamAxis::V, ParamAxis::U)
        };
        let (a, b) = (from.min(to), from.max(to));
        let (k1, s1) = decomposed_window(s.knots(a_axis), a, b, s.knot_vector(a_axis).degree());
        let (k2, s2) = extraction_window(s.knots(h_axis), fixed, s.knot_vector(h_axis).degree());
        let ratio = (k1.max(from.abs()).max(to.abs()) / s1).max(k2 / s2);
        Self::with_ratio_in(s, ratio, &|i, j| window.keeps(i, j))
    }

    /// The rounding of the whole net, every knot read (the least span of either direction),
    /// with the parameters `extra` among the knots.
    fn of(s: &NurbsSurface<3>, extra: &[f64]) -> Result<Self, AcrossError> {
        let (mut kmax, mut smin) = (0.0_f64, f64::INFINITY);
        for axis in [ParamAxis::U, ParamAxis::V] {
            let kv = s.knots(axis);
            for (&a, &b) in kv.iter().zip(kv.iter().skip(1)) {
                kmax = kmax.max(a.abs()).max(b.abs());
                if b > a {
                    smin = smin.min(b - a);
                }
            }
        }
        for &x in extra {
            kmax = kmax.max(x.abs());
        }
        Self::with_ratio_in(s, kmax / smin, &|_, _| true)
    }

    /// The rounding of a net whose coefficients' knots and parameters are at most `ratio`
    /// times the least span they divide by, over the control points `keep` names.
    fn with_ratio_in(
        s: &NurbsSurface<3>,
        ratio: f64,
        keep: &dyn Fn(usize, usize) -> bool,
    ) -> Result<Self, AcrossError> {
        let (mut h, mut wmin, mut wmax) = (0.0_f64, f64::INFINITY, 0.0_f64);
        for (i, j, [x, y, z, w]) in net_points(s) {
            if keep(i, j) {
                h = h.max(x.abs()).max(y.abs()).max(z.abs());
                wmin = wmin.min(w);
                wmax = wmax.max(w);
            }
        }
        let level = gamma(3) * (1.0 + 6.0 * ratio) * 2.0;
        let scale = h * wmax / (wmin * wmin);
        if level.is_finite() && scale.is_finite() && wmax.is_finite() {
            Ok(Self {
                level,
                scale,
                homogeneous: h,
                weights: wmax,
            })
        } else {
            Err(AcrossError::NotBounded)
        }
    }

    /// The error of a homogeneous coordinate after `levels` levels.
    #[allow(clippy::cast_precision_loss)] // a count of levels
    fn homogeneous(self, levels: usize) -> f64 {
        (1.0 + 1e-12) * (2.0 * levels as f64 * self.level + f64::EPSILON) * self.homogeneous
    }

    /// The error of a weight after `levels` levels.
    #[allow(clippy::cast_precision_loss)] // a count of levels
    fn weight(self, levels: usize) -> f64 {
        (1.0 + 1e-12) * (2.0 * levels as f64 * self.level + f64::EPSILON) * self.weights
    }

    /// The Euclidean error of a point after `levels` levels.
    #[allow(clippy::cast_precision_loss)] // a count of levels
    fn point(self, levels: usize) -> f64 {
        3f64.sqrt() * (1.0 + 1e-12) * (2.0 * levels as f64 * self.level + f64::EPSILON) * self.scale
    }
}

/// The Euclidean point of a homogeneous one.
fn euclid(h: H) -> [f64; 3] {
    let [x, y, z, w] = h;
    [x / w, y / w, z / w]
}

/// The distance between two points.
fn distance(a: [f64; 3], b: [f64; 3]) -> f64 {
    let (x, y, z) = (b[0] - a[0], b[1] - a[1], b[2] - a[2]);
    (x * x + y * y + z * z).sqrt()
}

/// The rounding a rational Bezier piece's length carries, from its homogeneous points as
/// computed, each of `x, y, z` within `made` and the weight within `made_w` of the exact
/// piece's (the pin's derivation, unchanged): the leaves' cuts (`2 p` de Casteljau levels,
/// `4 p gamma_4` of the piece's largest coordinate and weight), and the piece moved by
/// `made`, `(F + B L~) / (1 - B)` with `B = made_w / w_min`.
#[derive(Debug, Clone, Copy)]
struct PieceBounds {
    /// The degree.
    p: f64,
    /// The Euclidean error of a leaf's point from its cut.
    cut: f64,
    /// The part `F` of the move not proportional to the piece's length.
    fixed: f64,
    /// The move per unit of the exact piece's length, `B`.
    per_length: f64,
    /// A bound on `int |w'| / w^2` over the exact piece: the least of its weights' variation
    /// (widened by `2 made_w` a difference) over the square of their least, and `p` over it.
    inverse_weight: f64,
}

impl PieceBounds {
    /// `None` when a weight is not proved positive or a bound is not finite.
    fn of(piece: &[H], made: f64, made_w: f64) -> Option<Self> {
        let n = piece.len().checked_sub(1)?;
        #[allow(clippy::cast_precision_loss)] // a degree
        let p = n as f64;
        let (mut mh, mut m, mut wmin, mut wmax) = (0.0_f64, 0.0_f64, f64::INFINITY, 0.0_f64);
        for h in piece {
            let [x, y, z, w] = *h;
            mh = mh.max(x.abs()).max(y.abs()).max(z.abs());
            m = m.max(distance([0.0; 3], euclid(*h)));
            wmin = wmin.min(w);
            wmax = wmax.max(w.abs());
        }
        let mut variation = 0.0_f64;
        for (a, b) in piece.iter().zip(piece.iter().skip(1)) {
            variation += (b[3] - a[3]).abs();
        }
        // a few ulps on each bound computed here
        let slack = 1.0 + gamma(16);
        let sqrt3 = 3f64.sqrt() * slack;
        let cut_h = 4.0 * p * gamma(4) * mh;
        let cut_w = 4.0 * p * gamma(4) * wmax;
        let low = wmin - made_w - cut_w;
        if !(low > 0.0) {
            return None;
        }
        let cut = (sqrt3 * cut_h + m * cut_w) / low * slack;
        let point = (sqrt3 * made + m * made_w) / low * slack;
        let w1 = (variation + 2.0 * p * made_w) * slack;
        let fixed =
            (2.0 * p * sqrt3 * made + (m + point) * 2.0 * p * made_w + point * w1) / low * slack;
        let per_length = made_w / low * slack;
        let inverse_weight = (w1 / (low * low)).min(p / low) * slack;
        (cut.is_finite() && fixed.is_finite() && inverse_weight.is_finite() && per_length < 0.5)
            .then_some(Self {
                p,
                cut,
                fixed,
                per_length,
                inverse_weight,
            })
    }

    /// The bound on the length's move from the piece's rounding, `length` an upper bound of
    /// the computed piece's length.
    fn moved(self, length: f64) -> f64 {
        (self.fixed + self.per_length * length) / (1.0 - self.per_length) * (1.0 + gamma(4))
    }
}

/// The part `[lo, hi]` of `[0, 1]` of a Bezier piece ([`bezier::part`]: two cuts at most, `2 p`
/// levels).
fn cut(piece: &[H], lo: f64, hi: f64) -> Result<Piece, AcrossError> {
    bezier::part(piece, [lo, hi]).map_err(|_| {
        AcrossError::Surface(NurbsSurfaceError::Defect {
            why: "a part of a Bezier piece cannot be cut out",
        })
    })
}

/// The Bezier points of the span `[t_j, t_(j+1)]` of a curve of degree `p` (knots `kv`,
/// homogeneous points `pts`): point `i` the blossom of `p - i` copies of `t_j` and `i` of
/// `t_(j+1)` on the span's `p + 1` points, `p` de Boor levels each.
fn span_bezier(kv: &[f64], pts: &[H], p: usize, j: usize) -> Option<Piece> {
    let (s0, s1) = (*kv.get(j)?, *kv.get(j + 1)?);
    let local = kv.get((j + 1).checked_sub(p)?..=j + p)?;
    let span = pts.get(j.checked_sub(p)?..=j)?;
    let mut d: Vec<H> = Vec::with_capacity(p + 1);
    let mut out = Vec::with_capacity(p + 1);
    for i in 0..=p {
        d.clear();
        d.extend_from_slice(span);
        for r in 1..=p {
            let u = if r <= p - i { s0 } else { s1 };
            for k in (r..=p).rev() {
                let (lo, hi) = (*local.get(k - 1)?, *local.get(k + p - r)?);
                let a = if hi > lo { (u - lo) / (hi - lo) } else { 0.0 };
                let (x, y) = (*d.get(k - 1)?, *d.get(k)?);
                let slot = d.get_mut(k)?;
                for (s, (xi, yi)) in slot.iter_mut().zip(x.iter().zip(y)) {
                    *s = xi * (1.0 - a) + yi * a;
                }
            }
        }
        out.push(*d.get(p)?);
    }
    Some(out)
}

/// The Bezier pieces of the iso curve of `s` at `fixed` (constant v when `along_u`, else
/// constant u) between `from` and `to`, in order from `from`, and how many rounding levels
/// made them (the iso's `q + 1`, the blossom's `p` and the cut's `2 p`, the pin's count).
fn iso_pieces(
    s: &NurbsSurface<3>,
    along_u: bool,
    fixed: f64,
    from: f64,
    to: f64,
) -> Result<(Vec<Piece>, usize), AcrossError> {
    let held = if along_u { ParamAxis::V } else { ParamAxis::U };
    let iso = s.iso(held, fixed)?;
    let kv = iso.knots();
    let p = iso.degree();
    let pts: Vec<H> = match (iso.weighted_points(), iso.weights()) {
        (Some(wp), Some(w)) => wp
            .iter()
            .zip(w)
            .map(|(&[x, y, z], &w)| [x, y, z, w])
            .collect(),
        _ => iso
            .points()
            .iter()
            .map(|&[x, y, z]| [x, y, z, 1.0])
            .collect(),
    };
    let (a, b) = if from <= to { (from, to) } else { (to, from) };
    let mut out = Vec::new();
    for j in p..pts.len() {
        let (Some(&s0), Some(&s1)) = (kv.get(j), kv.get(j + 1)) else {
            continue;
        };
        let (lo, hi) = (a.max(s0), b.min(s1));
        if !(lo < hi) {
            continue;
        }
        let h =
            span_bezier(kv, &pts, p, j).ok_or(AcrossError::Surface(NurbsSurfaceError::Defect {
                why: "a span of a valid iso curve has no Bezier points",
            }))?;
        out.push(cut(&h, (lo - s0) / (s1 - s0), (hi - s0) / (s1 - s0))?);
    }
    if from > to {
        out.reverse();
        for piece in &mut out {
            piece.reverse();
        }
    }
    let q = s.knot_vector(held).degree();
    Ok((out, q + 1 + 3 * p))
}

/// The side's fixed parameter on `dom`, the middle of the side's line, and whether the side
/// is a `u = const` line (the pin's `BoxSide::at`, `point(dom, 0.5)`, `is_u`).
fn side_line(dom: &Extent2d, side: Boundary) -> (f64, f64, bool) {
    let middle = |a: f64, b: f64| a + 0.5 * (b - a);
    match side {
        Boundary::UMin => (dom.x_min(), middle(dom.y_min(), dom.y_max()), true),
        Boundary::UMax => (dom.x_max(), middle(dom.y_min(), dom.y_max()), true),
        Boundary::VMin => (dom.y_min(), middle(dom.x_min(), dom.x_max()), false),
        Boundary::VMax => (dom.y_max(), middle(dom.x_min(), dom.x_max()), false),
    }
}

impl NurbsSurface<3> {
    /// The diameter of side `side` of the box `dom`, as an enclosure (the pin's
    /// `Surface::side_diameter`).
    ///
    /// - **Upper:** the diameter of the control points of the side's iso curve, its Bezier
    ///   pieces cut to the side: a rational curve with positive weights lies in their hull. At
    ///   a pole the row collapses, so the bound is at rounding level.
    /// - **Lower:** the largest distance between the curve's points at the pieces' ends and
    ///   at the side's middle.
    ///
    /// Both are widened by the rounding of making the pieces (`Rounding`, sized on the whole
    /// net).
    ///
    /// # Errors
    ///
    /// [`AcrossError::Outside`] for a side reaching past the domain; [`AcrossError::NotBounded`]
    /// for a net whose rounding overflows; those of [`NurbsSurface::iso`] as
    /// [`AcrossError::Surface`].
    pub fn side_diameter(
        &self,
        dom: &Extent2d,
        side: Boundary,
    ) -> Result<SideDiameter, AcrossError> {
        let (fixed, _, is_u) = side_line(dom, side);
        let (from, to) = if is_u {
            (dom.y_min(), dom.y_max())
        } else {
            (dom.x_min(), dom.x_max())
        };
        let (h_axis, a_axis) = if is_u {
            (ParamAxis::U, ParamAxis::V)
        } else {
            (ParamAxis::V, ParamAxis::U)
        };
        for (x, axis) in [(fixed, h_axis), (from, a_axis), (to, a_axis)] {
            let (a, b) = self.knot_vector(axis).ends();
            if !(x >= a && x <= b) {
                return Err(AcrossError::Outside { at: x });
            }
        }
        let mid = 0.5 * (from + to);
        let rounding = Rounding::of(self, &[fixed, from, to])?;
        let mut pieces = Vec::new();
        let mut levels = 0;
        for (a, b) in [(from, mid), (mid, to)] {
            let (p, l) = iso_pieces(self, !is_u, fixed, a, b)?;
            pieces.extend(p);
            levels = levels.max(l);
        }
        let ends: Vec<[f64; 3]> = pieces
            .iter()
            .flat_map(|p| [p.first(), p.last()])
            .flatten()
            .map(|h| euclid(*h))
            .collect();
        let hull: Vec<[f64; 3]> = pieces.iter().flatten().map(|h| euclid(*h)).collect();
        if hull.is_empty() {
            return Err(AcrossError::NoExtent);
        }
        let diameter = |pts: &[[f64; 3]]| {
            let mut d = 0.0_f64;
            for (i, a) in pts.iter().enumerate() {
                for b in pts.iter().skip(i + 1) {
                    d = d.max(distance(*a, *b));
                }
            }
            d
        };
        let e = 2.0 * rounding.point(levels);
        let (dl, du) = (diameter(&ends), diameter(&hull));
        Ok(SideDiameter {
            lower: (dl * (1.0 - gamma(6)) - e).max(0.0),
            upper: du * (1.0 + gamma(6)) + e,
        })
    }

    /// The length of the iso curve through the middle of side `side` of the box `dom`, from
    /// the side across it to the end of the surface's domain: how far the surface runs past
    /// the side. As an enclosure whose width is about `rel` times the length, plus rounding
    /// (module docs).
    ///
    /// # Errors
    ///
    /// [`AcrossError::Rel`] for `rel` not in `(0, 1)`; [`AcrossError::Outside`] for a box
    /// reaching past the domain; [`AcrossError::Leaves`] past [`MAX_LEAVES`];
    /// [`AcrossError::NotBounded`] for a net whose rounding overflows; those of
    /// [`NurbsSurface::iso`] as [`AcrossError::Surface`].
    pub fn length_across_side(
        &self,
        dom: &Extent2d,
        side: Boundary,
        rel: f64,
    ) -> Result<Across, AcrossError> {
        if !(rel > 0.0 && rel < 1.0) {
            return Err(AcrossError::Rel { rel });
        }
        let (from, fixed, along_u) = side_line(dom, side);
        let natural = self.domain();
        let to = match side {
            Boundary::UMin => natural.x_min(),
            Boundary::UMax => natural.x_max(),
            Boundary::VMin => natural.y_min(),
            Boundary::VMax => natural.y_max(),
        };
        let (a_axis, h_axis) = if along_u {
            (ParamAxis::U, ParamAxis::V)
        } else {
            (ParamAxis::V, ParamAxis::U)
        };
        let inside = |x: f64, axis: ParamAxis| {
            let (a, b) = self.knot_vector(axis).ends();
            x >= a && x <= b
        };
        for (x, axis) in [(fixed, h_axis), (from, a_axis)] {
            if !inside(x, axis) {
                return Err(AcrossError::Outside { at: x });
            }
        }
        if from == to {
            return Ok(Across::NONE);
        }
        let window = Window::of(self, along_u, fixed, from, to);
        let rational = self.is_rational();
        let resolution = resolution_of(self, &window)?;
        // the reference column: the joint's, else the heaviest the pieces are made of
        let col = match window.joint {
            Some(s) => s,
            None => heaviest_column(self, &window),
        };
        // `C`: the iso's control point of the column as computed, and a bound on `|r|`
        let (c, r) = if rational {
            let rounding = Rounding::local(self, &window, fixed, from, to)?;
            let iso = self.iso(h_axis, fixed)?;
            let (Some(wp), Some(ws)) = (iso.weighted_points(), iso.weights()) else {
                return Err(AcrossError::Surface(NurbsSurfaceError::Defect {
                    why: "the iso curve of a rational surface is rational",
                }));
            };
            let (Some(&h), Some(&w)) = (wp.get(col), ws.get(col)) else {
                return Err(AcrossError::Surface(NurbsSurfaceError::Defect {
                    why: "the reference column is past the iso",
                }));
            };
            let c = [h[0] / w, h[1] / w, h[2] / w];
            // `r = H_s - C w_s`: each coordinate within `u |H~| + |dH| + |C| |dw|`, the
            // extraction's levels (at most the across degree + 1)
            let levels = self.knot_vector(h_axis).degree() + 1;
            let hmax = h[0].abs().max(h[1].abs()).max(h[2].abs());
            let cmax = c[0].abs().max(c[1].abs()).max(c[2].abs());
            let r = 3f64.sqrt()
                * (UNIT * hmax + rounding.homogeneous(levels) + cmax * rounding.weight(levels))
                * (1.0 + gamma(4));
            (c, r)
        } else {
            ([0.0; 3], 0.0)
        };
        if !(r.is_finite() && c.iter().all(|x| x.is_finite())) {
            return Err(AcrossError::NotBounded);
        }
        let (form, shift) = differenced(self, &window, col, c)?;
        let rounding = Rounding::local(&form, &window, fixed, from, to)?;
        let (pieces, levels) = iso_pieces(&form, along_u, fixed, from, to)?;
        // the pieces' homogeneous points as computed are within this of the exact ones (of
        // the net differenced exactly); the weights are not differenced
        let made = rounding.homogeneous(levels) + shift;
        let made_w = rounding.weight(levels);
        let (mut chords, mut polygons, mut leaves) = (0.0_f64, 0.0_f64, 0_usize);
        let (mut chord_cuts, mut polygon_cuts, mut moved) = (0.0_f64, 0.0_f64, 0.0_f64);
        let mut offset = 0.0_f64;
        let mut converged = true;
        for piece in &pieces {
            // a weight not proved positive past the rounding: no measurement
            let Some(bounds) = PieceBounds::of(piece, made, made_w) else {
                return Ok(Across::UNMEASURED);
            };
            let mut n = 0_usize;
            let mut piece_polygons = 0.0_f64;
            let mut work = vec![(0.0_f64, 1.0_f64)];
            while let Some((a, b)) = work.pop() {
                let leaf = cut(piece, a, b)?;
                let pts: Vec<[f64; 3]> = leaf.iter().map(|h| euclid(*h)).collect();
                let (Some(&first), Some(&last)) = (pts.first(), pts.last()) else {
                    continue;
                };
                let c = distance(first, last);
                let q: f64 = pts
                    .iter()
                    .zip(pts.iter().skip(1))
                    .map(|(a, b)| distance(*a, *b))
                    .sum();
                if q - c > rel * c {
                    if b - a > f64::EPSILON {
                        let m = 0.5 * (a + b);
                        work.push((m, b));
                        work.push((a, m));
                        continue;
                    }
                    // a leaf too short to cut again before it met `rel`
                    converged = false;
                }
                leaves += 1;
                n += 1;
                if leaves > MAX_LEAVES {
                    return Err(AcrossError::Leaves);
                }
                chords += c;
                polygons += q;
                piece_polygons += q;
            }
            let g_piece = gamma(n + 6 + piece.len());
            #[allow(clippy::cast_precision_loss)] // a count of leaves
            let n = n as f64;
            // each leaf's chord within 2 of its cut's point error, its polygon within 2 p
            chord_cuts += n * 2.0 * bounds.cut;
            polygon_cuts += n * 2.0 * bounds.p * bounds.cut;
            moved +=
                bounds.moved(piece_polygons * (1.0 + g_piece) + n * 2.0 * bounds.p * bounds.cut);
            // the measured curve is the iso translated by `C` less `r / w(t)`
            if rational {
                offset += r * bounds.inverse_weight;
            }
        }
        let g = gamma(leaves + 6 + pieces.iter().map(Vec::len).max().unwrap_or(0));
        let moved = moved + offset * (1.0 + gamma(4));
        let rounding = g * (chords + polygons) + chord_cuts + polygon_cuts + 2.0 * moved;
        Ok(Across {
            lower: (chords * (1.0 - g) - chord_cuts - moved).max(0.0),
            upper: polygons * (1.0 + g) + polygon_cuts + moved,
            truncation: polygons - chords,
            rounding,
            converged,
            resolution,
        })
    }
}
