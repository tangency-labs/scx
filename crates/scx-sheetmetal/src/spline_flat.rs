// Written for solidcorex. Apache-2.0.
//! The certificate that a B-spline surface lies flat (ported from the pin's
//! `develop/flat.rs`): its Gaussian curvature's numerator zero on every knot cell within its
//! enclosure, and no crease across a knot line. The certified class of a development: a
//! surface that is not a plane, a roll or a cone, but is proved developable, so a later step
//! may lay it flat.
//!
//! The surface's homogeneous Taylor form on each knot cell is enclosed in interval arithmetic,
//! the stored homogeneous coordinates widened by `γ(STORED_ROUNDINGS)` of the net's largest
//! coordinate (the representation's rounding: a surface stored in floating point is developable
//! only up to it). With `X` the cell's homogeneous polynomial in its scaled parameters
//! `(s, t) ∈ [-1, 1]²`, the unit-free normal is the cofactor vector `ν` of `[X_s, X_t, X]`, and
//! the Gaussian curvature's numerator is `D = D_ss D_tt − D_st²` with `D_ab = X_ab · ν`. `D`
//! vanishes identically on a cell exactly when K = 0 there (positive weights), so every
//! coefficient of `D` must enclose 0. Two cells meeting along a knot line are a crease unless
//! their normals agree on it: parallel (every 2×2 minor of the two restrictions zero) and with
//! a dot product proved positive over the whole line (Bernstein form, halved by de Casteljau at
//! most [`LINE_LEVELS`] times).
//!
//! The net is taken in its own frame: translated by the centre of its control box in interval
//! arithmetic (the translation enclosed) before the Taylor form, so the enclosures follow the
//! net's size, not its distance from the origin; the widening stays at the absolute
//! coordinates' size.
//!
//! | pin (`develop/flat.rs`) | here |
//! |---|---|
//! | `certify_flat(k, &Surface, domain) -> Result<Flat>` | [`certify_flat`]`(&NurbsSurface<3>, domain) -> Result<SplineFlat, FlatRefusal>` |
//! | `Flat { nurbs: Nurbs, cells }` (a copy of the net) | [`SplineFlat`] borrows the surface it certified |
//! | `NotSpline`: not a B-spline, bad knots, a weight not above 0, a non-finite control | not reachable: a [`NurbsSurface`] holds none of them |
//! | `NotFinite` (domain) | [`FlatRefusal::DomainNotFinite`] |
//! | `OffSurface { t }` | [`FlatRefusal::OffSurface`], naming the direction |
//! | `CurvatureNotZero { cell, coefficient, value, bound }` | [`FlatRefusal::CurvatureNotZero`] |
//! | `Crease { direction: 0 \| 1, knot }` | [`FlatRefusal::Crease`] with a [`ParamAxis`] |
//! | `station::ders_basis` in intervals | [`NurbsSurface::basis_derivatives`] |
//! | `k.check_cancelled` per cell | none: the work is bounded by the net's cells, and this layer has no context to cancel |
//! | an empty cell list refused as `NotSpline` | not reachable: a valid knot vector has a span over every domain inside it |
//!
//! References: M. P. do Carmo, *Differential Geometry of Curves and Surfaces* (1976), §3-4 and
//! §4-3 (the Gaussian curvature, Theorema Egregium); L. Piegl and W. Tiller, *The NURBS Book*
//! (1997), A2.3; G. Farin, *Curves and Surfaces for CAGD*, §5.2, §6.4 (the Bernstein form,
//! de Casteljau); N. J. Higham, *Accuracy and Stability of Numerical Algorithms* (2002), §3.5
//! (`γ_n`).

use core::fmt;

use scx_algo::bernstein::binomial;
use scx_num::certified::gamma;
use scx_num::interval::Ivl;
use scx_nurbs_surface::{EnclosureCause, NurbsSurface, NurbsSurfaceError, ParamAxis};

/// The rounded operations a stored homogeneous coordinate is taken to carry: one affine map of
/// the net, four products and three sums (Higham's standard model). The pin's
/// `STORED_ROUNDINGS`.
pub const STORED_ROUNDINGS: usize = 7;

/// The most halvings the sign test along a knot line makes: the pin's `LINE_LEVELS`, its
/// certificate's `SPAN_MAX_LEVEL`. A piece still unproved there is a crease.
pub const LINE_LEVELS: u32 = 6;

/// A B-spline surface with the knot cells on which it is certified to lie flat.
#[derive(Debug, Clone, PartialEq)]
pub struct SplineFlat<'s> {
    surface: &'s NurbsSurface<3>,
    cells: Vec<[usize; 2]>,
}

impl<'s> SplineFlat<'s> {
    /// The certified knot cells, `[u span, v span]`, u-major, ascending.
    #[must_use]
    pub fn cells(&self) -> &[[usize; 2]] {
        &self.cells
    }

    /// The surface the certificate read.
    #[must_use]
    pub const fn surface(&self) -> &'s NurbsSurface<3> {
        self.surface
    }

    /// Whether `cell` is one of the certified knot cells.
    #[must_use]
    pub fn covers(&self, cell: [usize; 2]) -> bool {
        self.cells.contains(&cell)
    }
}

/// Why [`certify_flat`] does not certify a surface flat.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum FlatRefusal {
    /// A domain end is not finite, or the ends are out of order.
    DomainNotFinite,
    /// The domain reaches past the knots in `axis`: the surface is its net over its knots only.
    OffSurface {
        /// The direction.
        axis: ParamAxis,
        /// The domain's range in it.
        range: [f64; 2],
    },
    /// On the knot cell `cell` the Gaussian curvature's numerator has a coefficient not proved
    /// zero: the surface does not lie flat there.
    CurvatureNotZero {
        /// The cell's `[u span, v span]`.
        cell: [usize; 2],
        /// The powers `[s, t]` of the coefficient.
        coefficient: [usize; 2],
        /// The middle of its enclosure.
        value: f64,
        /// Half its enclosure's width.
        bound: f64,
    },
    /// Two cells meet along the knot `knot` in `axis` with a lost continuity, a kink or a fold.
    Crease {
        /// The direction whose knot line it is.
        axis: ParamAxis,
        /// The knot.
        knot: f64,
    },
    /// A cell's basis was not enclosed ([`NurbsSurface::basis_derivatives`]'s refusal). Every
    /// cell read is an open span of the surface's own knots with a finite middle, so this
    /// passes on a refusal no valid surface is known to give, as does a cell whose controls are
    /// not all in the net.
    Basis(NurbsSurfaceError),
}

impl fmt::Display for FlatRefusal {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match *self {
            Self::DomainNotFinite => f.write_str("the domain is not finite and in order"),
            Self::OffSurface { axis, range } => {
                let [lo, hi] = range;
                write!(
                    f,
                    "the domain {lo} to {hi} in {axis} reaches past the knots"
                )
            }
            Self::CurvatureNotZero { value, bound, .. } => write!(
                f,
                "the surface does not lie flat: its curvature is {value} within {bound} on a knot cell"
            ),
            Self::Crease { axis, knot } => {
                write!(f, "the surface creases along its {axis} knot {knot}")
            }
            Self::Basis(e) => write!(f, "a cell's basis was not enclosed: {e}"),
        }
    }
}

impl core::error::Error for FlatRefusal {}

const fn zero() -> Ivl {
    Ivl::new(0.0, 0.0)
}

/// `n` as a float (a knot index or a degree: exact below 2^53).
#[expect(
    clippy::cast_precision_loss,
    reason = "degrees and indices, exact below 2^53"
)]
pub(crate) const fn as_f64(n: usize) -> f64 {
    n as f64
}

/// A four-component homogeneous quantity `(x, y, z, w)`.
type Hom<T> = [T; 4];

/// A polynomial in `(s, t)` of degrees `ds`, `dt`; `c[i * (dt + 1) + j]` is the coefficient of
/// `s^i t^j`, and a power outside the stored degrees has coefficient zero.
#[derive(Clone, Debug)]
struct Poly {
    ds: usize,
    dt: usize,
    c: Vec<Ivl>,
}

impl Poly {
    fn from_fn(ds: usize, dt: usize, f: impl Fn(usize, usize) -> Ivl) -> Self {
        let f = &f;
        let c = (0..=ds)
            .flat_map(move |i| (0..=dt).map(move |j| f(i, j)))
            .collect();
        Self { ds, dt, c }
    }

    fn at(&self, i: usize, j: usize) -> Ivl {
        if i > self.ds || j > self.dt {
            return zero();
        }
        self.c
            .get(i * (self.dt + 1) + j)
            .copied()
            .unwrap_or_else(zero)
    }

    fn times(&self, o: &Self) -> Self {
        Self::from_fn(self.ds + o.ds, self.dt + o.dt, |i, j| {
            (0..=i)
                .flat_map(|a| (0..=j).map(move |b| self.at(a, b) * o.at(i - a, j - b)))
                .fold(zero(), |s, x| s + x)
        })
    }

    fn plus(&self, o: &Self) -> Self {
        Self::from_fn(self.ds.max(o.ds), self.dt.max(o.dt), |i, j| {
            self.at(i, j) + o.at(i, j)
        })
    }

    fn minus(&self, o: &Self) -> Self {
        Self::from_fn(self.ds.max(o.ds), self.dt.max(o.dt), |i, j| {
            self.at(i, j) - o.at(i, j)
        })
    }

    fn neg(&self) -> Self {
        Self::from_fn(self.ds, self.dt, |i, j| zero() - self.at(i, j))
    }

    /// The derivative in s: coefficient `(i, j)` is `(i + 1) at(i + 1, j)`.
    fn d_s(&self) -> Self {
        Self::from_fn(self.ds.saturating_sub(1), self.dt, |i, j| {
            Ivl::from(as_f64(i + 1)) * self.at(i + 1, j)
        })
    }

    /// The derivative in t: coefficient `(i, j)` is `(j + 1) at(i, j + 1)`.
    fn d_t(&self) -> Self {
        Self::from_fn(self.ds, self.dt.saturating_sub(1), |i, j| {
            Ivl::from(as_f64(j + 1)) * self.at(i, j + 1)
        })
    }
}

/// `Σ a_k b_k` over the four components.
fn dot(a: &Hom<Poly>, b: &Hom<Poly>) -> Poly {
    let [ax, ay, az, aw] = a;
    let [bx, by, bz, bw] = b;
    ax.times(bx)
        .plus(&ay.times(by))
        .plus(&az.times(bz))
        .plus(&aw.times(bw))
}

/// The 3×3 determinant of three rows of polynomials.
fn det3(r0: [&Poly; 3], r1: [&Poly; 3], r2: [&Poly; 3]) -> Poly {
    let [a0, a1, a2] = r0;
    let [b0, b1, b2] = r1;
    let [c0, c1, c2] = r2;
    let t0 = b1.times(c2).minus(&b2.times(c1));
    let t1 = b0.times(c2).minus(&b2.times(c0));
    let t2 = b0.times(c1).minus(&b1.times(c0));
    a0.times(&t0).minus(&a1.times(&t1)).plus(&a2.times(&t2))
}

/// The cofactor vector `ν` of `[X_s, X_t, X]`: `Y · ν = det[Y, X_s, X_t, X]` for every `Y`.
fn cofactor(xs: &Hom<Poly>, xt: &Hom<Poly>, x: &Hom<Poly>) -> Hom<Poly> {
    let [sx, sy, sz, sw] = xs;
    let [tx, ty, tz, tw] = xt;
    let [px, py, pz, pw] = x;
    [
        det3([sy, sz, sw], [ty, tz, tw], [py, pz, pw]),
        det3([sx, sz, sw], [tx, tz, tw], [px, pz, pw]).neg(),
        det3([sx, sy, sw], [tx, ty, tw], [px, py, pw]),
        det3([sx, sy, sz], [tx, ty, tz], [px, py, pz]).neg(),
    ]
}

/// Whether the enclosure `c` is finite and holds zero.
fn encloses_zero(c: Ivl) -> bool {
    c.lo.is_finite() && c.hi.is_finite() && c.lo <= 0.0 && 0.0 <= c.hi
}

/// The first coefficient of `p` (s-major) whose enclosure does not hold zero, with its powers.
fn first_nonzero(p: &Poly) -> Option<(usize, usize, Ivl)> {
    (0..=p.ds)
        .flat_map(|i| (0..=p.dt).map(move |j| (i, j)))
        .find_map(|(i, j)| {
            let c = p.at(i, j);
            (!encloses_zero(c)).then_some((i, j, c))
        })
}

/// A knot span `k` with its knot values.
#[derive(Clone, Copy, Debug)]
struct Span {
    k: usize,
    lo: f64,
    hi: f64,
}

/// A knot cell: its span indices and the knot values of its two spans.
#[derive(Clone, Copy, Debug)]
struct Cell {
    ku: usize,
    kv: usize,
    u: [f64; 2],
    v: [f64; 2],
}

/// The spans of degree `p` over `n` controls on `knots` that the domain `d` meets (a domain one
/// point wide meets the spans holding it).
fn spans_over(knots: &[f64], p: usize, n: usize, d: [f64; 2]) -> Vec<Span> {
    let [d0, d1] = d;
    knots
        .windows(2)
        .enumerate()
        .filter_map(|(k, w)| match *w {
            [lo, hi] if k >= p && k < n && lo < hi => Some(Span { k, lo, hi }),
            _ => None,
        })
        .filter(|s| {
            if d0 == d1 {
                s.lo <= d0 && d0 <= s.hi
            } else {
                s.lo < d1 && s.hi > d0
            }
        })
        .collect()
}

/// `h^a / a!` for `a` in `0..=n`, enclosed.
fn taylor_scale(h: f64, n: usize) -> Vec<Ivl> {
    (0..=n)
        .scan(Ivl::from(1.0), |s, a| {
            let out = *s;
            *s = *s * Ivl::from(h) / Ivl::from(as_f64(a) + 1.0);
            Some(out)
        })
        .collect()
}

/// The homogeneous Taylor form of the surface on `cell`, in the scaled parameters `(s, t)`:
/// `Σ_ij N_i^(a)(m_u) N_j^(b)(m_v) P_ij h_u^a / a! h_v^b / b!` over the cell's widened controls.
fn cell_taylor(
    surface: &NurbsSurface<3>,
    grid: &[Vec<Hom<Ivl>>],
    cell: &Cell,
) -> Result<Hom<Poly>, FlatRefusal> {
    let p = surface.degree(ParamAxis::U);
    let q = surface.degree(ParamAxis::V);
    let [u0, u1] = cell.u;
    let [v0, v1] = cell.v;
    let (um, ha) = (0.5 * (u0 + u1), 0.5 * (u1 - u0));
    let (vm, hb) = (0.5 * (v0 + v1), 0.5 * (v1 - v0));
    let nb_u = surface
        .basis_derivatives(ParamAxis::U, cell.ku, um)
        .map_err(FlatRefusal::Basis)?;
    let nb_v = surface
        .basis_derivatives(ParamAxis::V, cell.kv, vm)
        .map_err(FlatRefusal::Basis)?;
    // A piece's span k has p <= k < n, so its p + 1 controls each way lie in the net.
    let not_a_piece = |axis, span| {
        FlatRefusal::Basis(NurbsSurfaceError::Enclosure(EnclosureCause::NotAPiece {
            axis,
            span,
        }))
    };
    let rows = cell
        .ku
        .checked_sub(p)
        .and_then(|first| grid.get(first..=cell.ku))
        .ok_or_else(|| not_a_piece(ParamAxis::U, cell.ku))?;
    let local: Vec<&[Hom<Ivl>]> = rows
        .iter()
        .map(|row| {
            cell.kv
                .checked_sub(q)
                .and_then(|first| row.get(first..=cell.kv))
                .ok_or_else(|| not_a_piece(ParamAxis::V, cell.kv))
        })
        .collect::<Result<_, _>>()?;
    let su = taylor_scale(ha, p);
    let sv = taylor_scale(hb, q);
    let mut coef: Vec<Hom<Ivl>> = Vec::with_capacity((p + 1) * (q + 1));
    for (ra, &sa) in nb_u.iter().zip(&su) {
        for (rb, &sb) in nb_v.iter().zip(&sv) {
            let mut acc = [zero(); 4];
            for (row, &ni) in local.iter().zip(ra) {
                for (ctrl, &mj) in row.iter().zip(rb) {
                    let wgt = ni * mj;
                    for (a, &c) in acc.iter_mut().zip(ctrl) {
                        *a = *a + wgt * c;
                    }
                }
            }
            let s = sa * sb;
            coef.push(acc.map(|c| c * s));
        }
    }
    let mut cs: [Vec<Ivl>; 4] = Default::default();
    for h in coef {
        for (c, v) in cs.iter_mut().zip(h) {
            c.push(v);
        }
    }
    Ok(cs.map(|c| Poly { ds: p, dt: q, c }))
}

/// The cofactor normal and the Gaussian curvature's numerator `D` of a cell's Taylor form.
fn cell_curvature(x: &Hom<Poly>) -> (Hom<Poly>, Poly) {
    let xs = x.each_ref().map(Poly::d_s);
    let xt = x.each_ref().map(Poly::d_t);
    let xss = xs.each_ref().map(Poly::d_s);
    let xst = xs.each_ref().map(Poly::d_t);
    let xtt = xt.each_ref().map(Poly::d_t);
    let nu = cofactor(&xs, &xt, x);
    let d_ss = dot(&xss, &nu);
    let d_st = dot(&xst, &nu);
    let d_tt = dot(&xtt, &nu);
    let d = d_ss.times(&d_tt).minus(&d_st.times(&d_st));
    (nu, d)
}

/// The restriction of a cell's normal to one edge: the line `s = ±1` (a u knot line; `-1`, the
/// sum with `(-1)^i`, when `alternate`) or `t = ±1` (a v knot line).
fn restrict(nu: &Poly, axis: ParamAxis, alternate: bool) -> Poly {
    let term = |k: usize, v: Ivl| {
        if alternate && k % 2 == 1 {
            zero() - v
        } else {
            v
        }
    };
    match axis {
        ParamAxis::U => Poly::from_fn(0, nu.dt, |_, j| {
            (0..=nu.ds).fold(zero(), |acc, i| acc + term(i, nu.at(i, j)))
        }),
        ParamAxis::V => Poly::from_fn(nu.ds, 0, |i, _| {
            (0..=nu.dt).fold(zero(), |acc, j| acc + term(j, nu.at(i, j)))
        }),
    }
}

/// Whether two cells' normals on their shared knot line are proved the same direction: their
/// restrictions' 2×2 minors vanish, so they are parallel along the line, and their dot product
/// is proved positive over the whole line ([`positive_on_line`]), which also proves neither
/// normal vanishes there. One point of the line decides nothing: a piece may turn over along
/// part of it.
fn same_plane(left: &Hom<Poly>, right: &Hom<Poly>, axis: ParamAxis) -> bool {
    let l = left.each_ref().map(|p| restrict(p, axis, false));
    let r = right.each_ref().map(|p| restrict(p, axis, true));
    let comps: Vec<(&Poly, &Poly)> = l.iter().zip(&r).collect();
    let parallel = comps.iter().enumerate().all(|(i, &(li, ri))| {
        comps
            .iter()
            .skip(i + 1)
            .all(|&(lj, rj)| first_nonzero(&li.times(rj).minus(&lj.times(ri))).is_none())
    });
    parallel && positive_on_line(&dot(&l, &r), axis)
}

/// Whether a polynomial on a knot line (in `t` for a u line, in `s` for a v line), over the
/// line's whole scaled parameter `[-1, 1]`, is proved above 0: on its Bernstein form over
/// `[0, 1]` (`τ = 2x − 1`), every coefficient above 0 on each piece, the pieces halved by de
/// Casteljau where one is not, at most [`LINE_LEVELS`] times. A polynomial with an end value
/// not above 0 is not positive there, whatever the halvings.
fn positive_on_line(p: &Poly, axis: ParamAxis) -> bool {
    let a: Vec<Ivl> = match axis {
        ParamAxis::U => (0..=p.dt).map(|k| p.at(0, k)).collect(),
        ParamAxis::V => (0..=p.ds).map(|k| p.at(k, 0)).collect(),
    };
    let mut pieces: Vec<(Vec<Ivl>, u32)> = vec![(bernstein_on_unit(&a), 0)];
    while let Some((b, level)) = pieces.pop() {
        let (Some(first), Some(last)) = (b.first(), b.last()) else {
            return false;
        };
        if !(first.hi > 0.0 && last.hi > 0.0) {
            return false;
        }
        if b.iter().all(|c| c.lo > 0.0) {
            continue;
        }
        if level == LINE_LEVELS {
            return false;
        }
        let (left, right) = de_casteljau_half(&b);
        pieces.push((left, level + 1));
        pieces.push((right, level + 1));
    }
    true
}

/// The last row of Pascal's triangle whose every entry [`binomial`] gives exactly.
const EXACT_ROW: usize = 56;

/// The binomials to one degree, enclosed: the numbers themselves to row [`EXACT_ROW`], past it
/// Pascal's sums rounded outward. A line of a sheet of degree 10 along it reaches row 58.
struct Binomials {
    /// The rows from `EXACT_ROW + 1` on.
    past: Vec<Vec<Ivl>>,
}

impl Binomials {
    /// The rows to `n`.
    fn to(n: usize) -> Self {
        let mut past: Vec<Vec<Ivl>> = Vec::new();
        for _ in EXACT_ROW..n {
            let next = {
                let first: Vec<Ivl>;
                let row = if let Some(row) = past.last() {
                    row
                } else {
                    first = (0..=EXACT_ROW)
                        .map(|k| Ivl::from(binomial(EXACT_ROW, k)))
                        .collect();
                    &first
                };
                let sums = row.iter().zip(row.iter().skip(1));
                core::iter::once(Ivl::from(1.0))
                    .chain(sums.map(|(&a, &b)| a.add_ulp(b)))
                    .chain(core::iter::once(Ivl::from(1.0)))
                    .collect()
            };
            past.push(next);
        }
        Self { past }
    }

    /// `C(n, k)`; the whole line for a row that was not made.
    fn at(&self, n: usize, k: usize) -> Ivl {
        match n.checked_sub(EXACT_ROW + 1) {
            None => Ivl::from(binomial(n, k)),
            Some(row) => {
                let row = self.past.get(row);
                row.and_then(|r| r.get(k))
                    .copied()
                    .unwrap_or_else(Ivl::whole)
            }
        }
    }
}

/// The Bernstein coefficients over `x ∈ [0, 1]` of `Σ a_k τ^k`, `τ = 2x − 1`: first the power
/// coefficients in `x`, `b_m = Σ_{k ≥ m} a_k C(k, m) 2^m (−1)^(k−m)`, then
/// `β_i = Σ_{m ≤ i} C(i, m) / C(n, m) b_m` (Farin §5.2), each in interval arithmetic.
fn bernstein_on_unit(a: &[Ivl]) -> Vec<Ivl> {
    let n = a.len().saturating_sub(1);
    let choose = Binomials::to(n);
    let b: Vec<Ivl> = (0..=n)
        .map(|m| {
            a.iter().enumerate().skip(m).fold(zero(), |acc, (k, &ak)| {
                let sign = if (k - m) % 2 == 0 { 1.0 } else { -1.0 };
                let two_m = (0..m).fold(1.0, |t, _| t * 2.0);
                // (a power of two and a sign: no rounding)
                let (c, by) = (choose.at(k, m), sign * two_m);
                let (x, y) = (c.lo * by, c.hi * by);
                acc + ak * Ivl::new(x.min(y), x.max(y))
            })
        })
        .collect();
    (0..=n)
        .map(|i| {
            b.iter()
                .enumerate()
                .take(i + 1)
                .fold(zero(), |acc, (m, &bm)| {
                    acc + bm * choose.at(i, m) / choose.at(n, m)
                })
        })
        .collect()
}

/// A Bernstein form over `[0, 1]` cut at its middle by de Casteljau: its two halves' forms.
fn de_casteljau_half(b: &[Ivl]) -> (Vec<Ivl>, Vec<Ivl>) {
    let half = Ivl::from(0.5);
    let mut level: Vec<Ivl> = b.to_vec();
    let mut left: Vec<Ivl> = Vec::with_capacity(b.len());
    let mut right: Vec<Ivl> = Vec::with_capacity(b.len());
    while let (Some(&first), Some(&last)) = (level.first(), level.last()) {
        left.push(first);
        right.push(last);
        level = level
            .iter()
            .zip(level.iter().skip(1))
            .map(|(&x, &y)| (x + y) * half)
            .collect();
    }
    right.reverse();
    (left, right)
}

/// The crease between two adjacent cells sharing a knot line of multiplicity `m` in a
/// degree-`deg` direction, if any: a lost continuity (`m > deg`) or a kink or fold (`m == deg`
/// and the normals not proved one plane along it).
fn crease_at(
    axis: ParamAxis,
    m: usize,
    deg: usize,
    left: &Hom<Poly>,
    right: &Hom<Poly>,
    knot: f64,
) -> Option<FlatRefusal> {
    let continuity_lost = m > deg;
    let kink = m == deg && !same_plane(left, right, axis);
    (continuity_lost || kink).then_some(FlatRefusal::Crease { axis, knot })
}

/// The centre of the box of the net's points.
fn box_centre(surface: &NurbsSurface<3>) -> [f64; 3] {
    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    for p in surface.points().points() {
        for ((l, u), &c) in lo.iter_mut().zip(hi.iter_mut()).zip(p) {
            *l = l.min(c);
            *u = u.max(c);
        }
    }
    let [l0, l1, l2] = lo;
    let [h0, h1, h2] = hi;
    [0.5 * (l0 + h0), 0.5 * (l1 + h1), 0.5 * (l2 + h2)]
}

/// The stored homogeneous controls `(w P, w)`, rows along u: `w P` as stored for a rational
/// surface (the pin reads its stored homogeneous net), `(P, 1)` for a polynomial one.
fn homogeneous(surface: &NurbsSurface<3>) -> Vec<Vec<[f64; 4]>> {
    let points = surface.points();
    let hom = |i: usize, j: usize| -> [f64; 4] {
        match (surface.weighted_points(), surface.weights()) {
            (Some(wp), Some(w)) => {
                let (Some(&[x, y, z]), Some(&w)) = (wp.get(i, j), w.get(i, j)) else {
                    return [f64::NAN; 4];
                };
                [x, y, z, w]
            }
            _ => points
                .get(i, j)
                .map_or([f64::NAN; 4], |&[x, y, z]| [x, y, z, 1.0]),
        }
    };
    (0..points.nrows())
        .map(|i| (0..points.ncols()).map(|j| hom(i, j)).collect())
        .collect()
}

/// A stored control in the net's own frame, as an enclosure: its coordinates less `centre`
/// times the weight (rounded outward, so the translation is enclosed), widened by `delta` (the
/// representation's rounding at the absolute size), the weight exact.
fn widen(h: [f64; 4], centre: [f64; 3], delta: f64) -> Hom<Ivl> {
    let [x, y, z, w] = h;
    let [cx, cy, cz] = centre;
    let wide =
        |c: f64, o: f64| Ivl::from(c) - Ivl::from(o) * Ivl::from(w) + Ivl::new(-delta, delta);
    [wide(x, cx), wide(y, cy), wide(z, cz), Ivl::from(w)]
}

/// Certifies that `surface` lies flat over `domain = [[u_lo, u_hi], [v_lo, v_hi]]`: on every
/// knot cell of the domain the Gaussian curvature's numerator vanishes within its enclosure,
/// and two cells meeting along a knot line are one plane there.
///
/// # Errors
/// [`FlatRefusal::DomainNotFinite`] for a domain whose ends are not finite and in order,
/// [`FlatRefusal::OffSurface`] for a domain past the knots (u before v),
/// [`FlatRefusal::CurvatureNotZero`] for the first cell (u-major) whose curvature is not
/// proved zero, then [`FlatRefusal::Crease`] at the first knot line that is one.
pub fn certify_flat(
    surface: &NurbsSurface<3>,
    domain: [[f64; 2]; 2],
) -> Result<SplineFlat<'_>, FlatRefusal> {
    let domain_finite = domain
        .iter()
        .all(|&[lo, hi]| lo.is_finite() && hi.is_finite() && lo <= hi);
    if !domain_finite {
        return Err(FlatRefusal::DomainNotFinite);
    }
    for (axis, d) in [ParamAxis::U, ParamAxis::V].into_iter().zip(domain) {
        let kv = surface.knot_vector(axis);
        let knots = kv.knots();
        let past = match (knots.get(kv.degree()), knots.get(kv.point_count())) {
            (Some(&first), Some(&last)) => d[0] < first || d[1] > last,
            _ => true,
        };
        if past {
            return Err(FlatRefusal::OffSurface { axis, range: d });
        }
    }

    let rows = homogeneous(surface);
    // The stored coordinates widened by γ(STORED_ROUNDINGS) of the net's largest coordinate.
    let largest = rows
        .iter()
        .flatten()
        .flat_map(|h| h.iter().take(3))
        .fold(0.0_f64, |m, c| m.max(c.abs()));
    let delta = gamma(STORED_ROUNDINGS) * largest;
    let centre = box_centre(surface);
    let grid: Vec<Vec<Hom<Ivl>>> = rows
        .iter()
        .map(|row| row.iter().map(|&h| widen(h, centre, delta)).collect())
        .collect();

    let (ukv, vkv) = (
        surface.knot_vector(ParamAxis::U),
        surface.knot_vector(ParamAxis::V),
    );
    let (p, q) = (ukv.degree(), vkv.degree());
    let spans_u = spans_over(ukv.knots(), p, ukv.point_count(), domain[0]);
    let spans_v = spans_over(vkv.knots(), q, vkv.point_count(), domain[1]);

    let mut done: Vec<(Cell, Hom<Poly>)> = Vec::with_capacity(spans_u.len() * spans_v.len());
    for su in &spans_u {
        for sv in &spans_v {
            let cell = Cell {
                ku: su.k,
                kv: sv.k,
                u: [su.lo, su.hi],
                v: [sv.lo, sv.hi],
            };
            let x = cell_taylor(surface, &grid, &cell)?;
            let (nrm, d) = cell_curvature(&x);
            if let Some((i, j, c)) = first_nonzero(&d) {
                return Err(FlatRefusal::CurvatureNotZero {
                    cell: [cell.ku, cell.kv],
                    coefficient: [i, j],
                    value: c.mid(),
                    bound: 0.5 * (c.hi - c.lo),
                });
            }
            done.push((cell, nrm));
        }
    }

    for (a, (ca, na)) in done.iter().enumerate() {
        for (cb, nb) in done.iter().skip(a + 1) {
            let refusal = if ca.kv == cb.kv && ca.ku < cb.ku && ca.u[1] == cb.u[0] {
                crease_at(ParamAxis::U, cb.ku - ca.ku, p, na, nb, cb.u[0])
            } else if ca.ku == cb.ku && ca.kv < cb.kv && ca.v[1] == cb.v[0] {
                crease_at(ParamAxis::V, cb.kv - ca.kv, q, na, nb, cb.v[0])
            } else {
                None
            };
            if let Some(failure) = refusal {
                return Err(failure);
            }
        }
    }

    Ok(SplineFlat {
        surface,
        cells: done.iter().map(|(c, _)| [c.ku, c.kv]).collect(),
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_sign_on_a_line_is_proved_or_refused_at_the_level_cap() {
        // On t in [-1, 1]: 2 + t is proved positive at once; 1 + t is 0 at its end, refused
        // without halving; t^2 + 1e-18 is positive but never proved so by 6 halvings (its
        // middle piece's coefficients straddle 0), so it reaches the cap and is refused: a
        // crease, never an accept. (Pin: flat.rs, the same test.)
        let line = |c: Vec<f64>| Poly {
            ds: 0,
            dt: c.len() - 1,
            c: c.into_iter().map(Ivl::from).collect(),
        };
        assert!(positive_on_line(&line(vec![2.0, 1.0]), ParamAxis::U));
        assert!(!positive_on_line(&line(vec![1.0, 1.0]), ParamAxis::U));
        assert!(!positive_on_line(
            &line(vec![1e-18, 0.0, 1.0]),
            ParamAxis::U
        ));
    }

    /// Each enclosed binomial holds the whole number, against integer arithmetic: a point to row
    /// 56, narrow past it. `C(58, 25)` is a double that Pascal's rounded sums miss by one place.
    #[test]
    fn every_binomial_is_held_by_its_interval() {
        let whole = |n: u128, k: u128| (0..k).fold(1_u128, |c, i| c * (n - i) / (i + 1));
        let all = Binomials::to(100);
        for n in 0..=100_u8 {
            for k in 0..=n {
                let (c, x) = (all.at(n.into(), k.into()), whole(n.into(), k.into()));
                let held = c.lo.ceil() as u128 <= x && x <= c.hi.floor() as u128;
                assert!(held, "C({n}, {k}) = {x}, not in {c:?}");
                let wide = c.hi - c.lo;
                assert!(
                    if n <= 56 {
                        wide == 0.0
                    } else {
                        wide <= 1e-13 * c.hi
                    },
                    "{n} {k} {c:?}"
                );
            }
        }
        let (c, x) = (Binomials::to(58).at(58, 25), 17_451_799_771_031_262.0);
        assert_eq!(whole(58, 25), 17_451_799_771_031_262);
        assert!(c.lo <= x && x <= c.hi, "{c:?}");
        assert_ne!(binomial(58, 25), x);
    }

    /// `(2x - 1)^n = (x - (1 - x))^n` has the Bernstein coefficients `(-1)^(n - i)`, held by
    /// their intervals either side of the last exact row.
    #[test]
    fn the_bernstein_form_of_a_high_power_holds_its_signs() {
        for n in [2, 9, 56, 57, 58, 60] {
            let mut a = vec![zero(); n];
            a.push(Ivl::from(1.0));
            for (i, c) in bernstein_on_unit(&a).iter().enumerate() {
                let want = if (n - i) % 2 == 0 { 1.0 } else { -1.0 };
                assert!(c.lo <= want && want <= c.hi, "{n} {i}: {c:?}");
            }
        }
    }

    #[test]
    fn bernstein_form_and_halves_agree_with_the_power_form() {
        // 1 + 2τ + 3τ², τ = 2x - 1: at x = 0 it is 2, at x = 1 it is 6, at x = 1/2 it is 1.
        let b = bernstein_on_unit(&[1.0, 2.0, 3.0].map(Ivl::from));
        let ends = (b[0].mid(), b[2].mid());
        assert_eq!(ends, (2.0, 6.0));
        let (l, r) = de_casteljau_half(&b);
        assert_eq!(l[2].mid(), 1.0);
        assert_eq!(r[0].mid(), 1.0);
    }
}
