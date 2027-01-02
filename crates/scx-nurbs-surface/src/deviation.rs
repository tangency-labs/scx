// Written for solidcorex. Apache-2.0.
//! A certified bound of how far apart two NURBS surfaces are at the same parameters, for any
//! two on one domain (the pin's `nurbs::srf_deviation`).
//!
//! Where the lines along one direction pair up (one knot vector across it) the bound is
//! [`NurbsSurface::distance_along`]'s, a convex combination of the lines' distances. Otherwise
//! both surfaces are cut into Bézier patches over the union of their breakpoints in u and in
//! v, each patch raised to the higher degrees, and on a common patch the difference of two
//! patches of one pair of degrees is the patch of the differences of their control points,
//! which lies in their convex hull (Farouki and Rajan 1987; Piegl and Tiller, *The NURBS
//! Book*, 2nd ed., §5.6): at no parameter of the patch are the surfaces farther apart than the
//! largest difference.
//!
//! A patch's control points are read straight off the local control points by the blossom,
//! along v on each of its `p + 1` rows, then along u on each of the `q + 1` columns those give
//! (de Boor's recurrence with the patch's ends as arguments), as `scx_nurbs::deviation` reads a
//! curve's pieces: no knot is inserted into a copy of a surface.
//!
//! # Rounding
//!
//! As the pin counts it (docs/definitions-and-certificates §4.4, restated): both nets are
//! moved into their own frame (minus the first surface's first control point; `gamma_2` of the
//! size `M`, the largest coordinate of the moved nets). A patch point is a chain of `p + q`
//! convex combinations, each adding at most `gamma_12 M`: `gamma_(12 (p + q))` of `2 M`
//! (the pin's `gamma_(12 (I + 1))` for `I` insertions, here only the point's own chain); the
//! elevations `gamma_(8 (q_u + q_v))` of `M` plus that error; each difference's length is
//! rounded up ([`norm_up`]); a coordinate error `e` moves a point by at most
//! `ceil(sqrt(D)) e`; the sum and its product `gamma_2`.
//!
//! **Rational surfaces** (the pin refuses them) are bounded on each common patch through
//! the cross form `S_a - S_b = (P_a w_b - P_b w_a) / (w_a w_b)`, with `P` the homogeneous
//! numerators and `w` the weights, all polynomial on the patch. The numerators are moved into
//! the frame as `H - w o` from the stored homogeneous points `H`, which are what the surface
//! evaluates: `H` and the product of the stored point and weight differ by the rounding of the
//! surface's place, a real gap (weights 1.3 at `y = 3 2^26` move a flat patch by `1.1e-8`). The
//! difference is taken with error-free transforms, so its own error is of the moved net's size,
//! and is counted in `e_P`. Each surface's homogeneous points and weights are first multiplied by the
//! power of two that brings its largest weight into `[1, 2)` ([`scx_nurbs::weights_near_one`]): the
//! same surface, and no product of two weights near `2^-530` is lost below the floating range.
//! Weights so far apart that this is not exact have no cross form. The numerator and the
//! denominator are products of Bézier patches, whose coefficients are the products' (Farouki and Rajan 1988, *Algorithms for polynomials in
//! Bernstein form*): `c_i = sum_k C(q, k) C(q, i - k) / C(2q, i) a_k b_(i-k)` each way. The numerator is
//! `sum B N_ij` and the denominator `sum B W_ij` with every `W_ij` positive, so the quotient is a
//! convex combination of the points `N_ij / W_ij` (*The NURBS Book* §4.2), and the longest of
//! them bounds the patch (the pin's `hull_bound`). That hull closes on the gap as a patch
//! shrinks, so [`NurbsSurface::distance_within`] quarters a patch whose bound is above the
//! caller's `want` (de Casteljau at the middle), at most [`RATIONAL_DEPTH`] times and
//! [`RATIONAL_SPLITS`] times a call; every piece's bound is a bound of its own, so the caps keep
//! the work bounded, not the bound sound. The cross form is zero for one surface with its weights
//! scaled and is measured where the surfaces are, so a polynomial refit of a rational surface
//! is bounded near its true gap; dividing the homogeneous gaps by the least weight
//! (`(dP + R dw) / wmin`, [`NurbsSurface::distance_along`]) is not, and is kept only for a
//! patch whose denominator is not proved positive, weights with no exact scaling, or degrees past
//! [`CROSS_MAX_DEGREE`]. Each product coefficient's rounding is a sum of `n` products of up
//! to ten roundings each, `gamma(n + 10)` of the sum of the terms' sizes; the patches'
//! coordinate errors (above) enter each product as `e_P |w| + e_w |P| + e_P e_w`. Halving a line
//! of `n + 1` coefficients rounds each of them at most `n` times, `gamma_n` of the largest, once
//! each way. The least normal number added to each error, those of the products `N_ij` and `W_ij`
//! included, covers what rounds in the subnormal range or to nothing.
//!
//! | solidcore at the pin (`nurbs::srf_deviation`) | here |
//! |---|---|
//! | `certified_distance` | [`NurbsSurface::distance`] |
//! | `certified_rational_distance` (a rational surface and a polynomial one) | [`NurbsSurface::distance_within`], either surface rational or both |
//! | `piece_bound`, `hull_bound`, `RATIONAL_DEPTH`, `RATIONAL_SPLITS` | the same names |
//! | `patches` (`insert_knots`, `decompose_to_bez`, `elevate_degree` on copies) | private `patch`: the blossom of each common patch, then `scx_nurbs::bezier::elevate` |
//! | `missing` (the knots one surface lacks) | private `common_spans`: the union of both breakpoints |
//! | `largest_coordinate` | private `size` (the moved nets' largest coordinate) |
//! | `check`: a rational or 2D surface, numbers not finite, degree and knot count, knots not clamped | rational and any `D` taken; the rest are [`NurbsSurface`] invariants; unclamped knots are read through their local points |
//! | `clamped` | none: clamping is not needed (above) |
//! | `InvalidInput` for surfaces on different domains | [`NurbsSurfaceError::Deviation`] over `Domains`, the direction named |
//! | `QueryFailure::BoundOverflows` | [`NurbsSurfaceError::Deviation`] over `BoundOverflows` |

use scx_algo::bernstein::binomial;
use scx_num::budget::{Budget, Stop};
use scx_num::certified::{UNIT, gamma};
use scx_num::eft::{two_prod, two_sum};
use scx_nurbs::deviation::{DeviationError, norm_up};
use scx_nurbs::{Approach, KnotVector, bezier, weights_near_one};

use crate::{Net, NurbsSurface, NurbsSurfaceError, ParamAxis, Result};

/// `gamma` terms per convex combination of a blossom (the pin's `gamma_12` per insertion).
const LEVEL_UNITS: usize = 12;
/// `gamma` terms per degree of a Bézier elevation (the pin's `gamma_(8 (q_u + q_v))`).
const ELEVATION_UNITS: usize = 8;
/// `gamma` terms of a coordinate moved into the frame (the pin's `gamma_2`).
const FRAME_UNITS: usize = 2;

const fn defect(why: &'static str) -> NurbsSurfaceError {
    NurbsSurfaceError::Defect { why }
}

const fn overflow() -> NurbsSurfaceError {
    NurbsSurfaceError::Deviation {
        axis: ParamAxis::U,
        cause: DeviationError::BoundOverflows,
    }
}

impl<const D: usize> NurbsSurface<D> {
    /// A bound `d >= |self(u, v) - other(u, v)|` at every parameter of the surfaces' common
    /// domain, every rounding counted (module docs; the pin's
    /// `srf_deviation::certified_distance`). A surface and itself, with knots inserted or
    /// degrees raised, are within rounding.
    ///
    /// # Errors
    ///
    /// [`NurbsSurfaceError::Deviation`] over `Domains` for surfaces on different domains (the
    /// first direction that differs), over `BoundOverflows` for a bound past the floating
    /// range, and the causes [`NurbsSurface::distance_along`] gives for paired lines.
    pub fn distance(&self, other: &Self) -> Result<f64> {
        self.distance_within(other, f64::INFINITY)
    }

    /// [`NurbsSurface::distance`], refined where either surface is rational until it is within
    /// `want`, the bound the caller needs, as far as [`RATIONAL_DEPTH`] and [`RATIONAL_SPLITS`]
    /// allow (module docs; the pin's `certified_rational_distance`). The bound returned is the
    /// one reached, sound whether or not it is within `want`; an infinite `want` refines
    /// only a patch that has no bound as it is. Two polynomial surfaces are bounded as [`NurbsSurface::distance`] bounds them.
    ///
    /// # Errors
    ///
    /// As [`NurbsSurface::distance`].
    pub fn distance_within(&self, other: &Self, want: f64) -> Result<f64> {
        self.distance_by(other, want, &mut |_| Ok(()))
    }

    /// [`NurbsSurface::distance`] within `budget`: a unit for each control point and knot of both, and for every cell
    /// of their common spans, before it is read, one for each coefficient compared there: of the product form, or of
    /// the patch raised to the larger degrees, once more for the weights where the product form is not to be had.
    /// A patch of the product form that has to be quartered pays for its quarters likewise.
    /// Surfaces compared line by line (one knot vector across) have no more spans than knots on a line: the first
    /// payment is for them too. `stop` is asked at each payment and before each line.
    ///
    /// # Errors
    ///
    /// As [`NurbsSurface::distance`]; [`NurbsSurfaceError::Exhausted`] and [`NurbsSurfaceError::Stopped`].
    pub fn distance_paid(&self, other: &Self, budget: &mut Budget, stop: &Stop) -> Result<f64> {
        self.distance_by(other, f64::INFINITY, &mut |n| {
            stop.check().map_err(NurbsSurfaceError::Stopped)?;
            budget
                .charge(n as u64)
                .map_err(NurbsSurfaceError::Exhausted)
        })
    }

    /// How much there is of it to read: its control points and its knots.
    pub(crate) fn stored(&self) -> usize {
        let knots = |a| self.knots(a).len();
        self.points().points().len() + knots(ParamAxis::U) + knots(ParamAxis::V)
    }

    fn distance_by(
        &self,
        other: &Self,
        want: f64,
        pay: &mut dyn FnMut(usize) -> Result<()>,
    ) -> Result<f64> {
        pay(self.stored() + other.stored())?;
        for axis in [ParamAxis::U, ParamAxis::V] {
            let (a, b) = (
                self.knot_vector(axis).ends(),
                other.knot_vector(axis).ends(),
            );
            if a != b {
                return Err(NurbsSurfaceError::Deviation {
                    axis,
                    cause: DeviationError::Domains {
                        a: [a.0, a.1],
                        b: [b.0, b.1],
                    },
                });
            }
        }
        let cells = CommonCells::of(self, other);
        if (self.is_rational() || other.is_rational())
            && let Some(bound) = cross_gap(self, other, &cells, want, pay)?
        {
            return Ok(bound);
        }
        for axis in [ParamAxis::U, ParamAxis::V] {
            if self.knot_vector(axis.opposite()) == other.knot_vector(axis.opposite()) {
                let (from, to) = self.knot_vector(axis).ends();
                return self.lines_bound(other, axis, [from, to], &mut || pay(0));
            }
        }
        if !(self.is_rational() || other.is_rational()) {
            return patch_gap(
                Side::of(self, self.points()),
                Side::of(other, other.points()),
                &cells,
                pay,
            );
        }
        let numerators = |s: &Self| s.weighted_points().unwrap_or_else(|| s.points()).clone();
        let weights = |s: &Self| {
            s.weights()
                .map_or_else(|| s.points().map(|_| [1.0]), |w| w.map(|&x| [x]))
        };
        let (pa, pb) = (numerators(self), numerators(other));
        let dp = patch_gap(Side::of(self, &pa), Side::of(other, &pb), &cells, pay)?;
        let (wa, wb) = (weights(self), weights(other));
        let dw = patch_gap(Side::of(self, &wa), Side::of(other, &wb), &cells, pay)?;
        self.rational_bound(other, dp, dw).ok_or_else(overflow)
    }
}

/// The highest degree each way the cross form takes: its binomials, up to `C(2q, q)`, are then
/// exact integers in an `f64`.
pub const CROSS_MAX_DEGREE: usize = 24;

/// The most times [`NurbsSurface::distance_within`] quarters a patch: each piece a sixteenth of
/// the patch's width each way at the deepest (the pin's).
pub const RATIONAL_DEPTH: usize = 4;

/// The most quarterings one [`NurbsSurface::distance_within`] makes, its patches together: past
/// it, every piece is bounded as it is (the pin's).
pub const RATIONAL_SPLITS: usize = 4096;

/// The weights of a product of two Bézier pieces of degree `q`: `w[i][k] = C(q, k) C(q, i - k)
/// / C(2q, i)` for `k` from `max(0, i - q)` to `min(i, q)`, zero elsewhere.
fn product_weights(q: usize) -> Vec<Vec<f64>> {
    (0..=2 * q)
        .map(|i| {
            (0..=q)
                .map(|k| {
                    if k > i || i - k > q {
                        0.0
                    } else {
                        binomial(q, k) * binomial(q, i - k) / binomial(2 * q, i)
                    }
                })
                .collect()
        })
        .collect()
}

/// A surface's homogeneous net, its largest weight brought into `[1, 2)` by a power of two, moved
/// into the frame of an origin.
struct Moved<const D: usize> {
    /// `H - w origin`, the numerators moved: `H` the stored homogeneous points of a rational
    /// surface, the points of a polynomial one.
    n: Net<[f64; D]>,
    /// The weights, 1 for a polynomial surface: the stored numbers scaled, exact.
    w: Net<[f64; 1]>,
    /// What each coordinate of `n` may be off by, at most.
    e_n: f64,
}

/// The homogeneous net of `s` moved into the frame of `origin`, read from the stored homogeneous
/// points: they are the surface, and the points times the weights are only within rounding
/// of them. That rounding is of the size of the surface's place, not of the moved net's, so it
/// is no part of the counts below (module docs). `None` where the weights have no exact scaling
/// ([`weights_near_one`]).
///
/// # Errors
///
/// `BoundOverflows` for a net past the floating range.
fn moved_homogeneous<const D: usize>(
    s: &NurbsSurface<D>,
    origin: [f64; D],
) -> Result<Option<Moved<D>>> {
    // the largest sum of the sizes of what the two roundings of a coordinate left
    let mut rounded = 0.0_f64;
    let mut finite = true;
    let mut from = |h: &[f64; D], w: f64| {
        let mut out = [0.0; D];
        for ((o, &x), c) in out.iter_mut().zip(h).zip(origin) {
            // x - w c = (x - p) - e = (d + t) - e, each pair exact
            let (p, e) = two_prod(w, c);
            let (d, t) = two_sum(x, -p);
            let low = t - e;
            *o = d + low;
            finite &= o.is_finite() && low.is_finite();
            rounded = rounded.max(low.abs() + o.abs());
        }
        out
    };
    let (n, w) = match (s.weighted_points(), s.weights()) {
        (Some(h), Some(w)) => {
            let Some(near) = weights_near_one(w.points()) else {
                return Ok(None);
            };
            // the power of two, exactly: a quotient of a weight's scaled and stored numbers
            let (Some(n0), Some(w0)) = (near.first(), w.points().first()) else {
                return Err(defect("a rational surface has a weight"));
            };
            let k = n0 / w0;
            // exact but for a coordinate that lands in the subnormal range, counted in `e_n`
            (
                h.zip_map(w, |h, &w| from(&h.map(|x| x * k), w * k)),
                w.map(|&x| [x * k]),
            )
        }
        _ => (s.points().map(|p| from(p, 1.0)), s.points().map(|_| [1.0])),
    };
    // the least normal number covers a scaling or product whose own rounding is below the range
    let e_n = UNIT * rounded * (1.0 + gamma(4)) + f64::MIN_POSITIVE;
    if finite && e_n.is_finite() {
        Ok(Some(Moved { n, w, e_n }))
    } else {
        Err(overflow())
    }
}

/// The largest coordinate size of nets.
fn largest<const E: usize>(nets: &[&Net<[f64; E]>]) -> f64 {
    nets.iter()
        .flat_map(|n| n.points().iter().flatten())
        .fold(0.0_f64, |m, x| m.max(x.abs()))
}

/// The cross-form bound of two surfaces of which one at least is rational (module docs);
/// `None` where it cannot be taken (degrees past [`CROSS_MAX_DEGREE`], weights with no exact
/// scaling, or a patch whose denominator is not proved positive), so the homogeneous bound is taken instead.
fn cross_gap<const D: usize>(
    a: &NurbsSurface<D>,
    b: &NurbsSurface<D>,
    cells: &CommonCells,
    want: f64,
    pay: &mut dyn FnMut(usize) -> Result<()>,
) -> Result<Option<f64>> {
    let (qu, qv) = (
        a.degree(ParamAxis::U).max(b.degree(ParamAxis::U)),
        a.degree(ParamAxis::V).max(b.degree(ParamAxis::V)),
    );
    if qu > CROSS_MAX_DEGREE || qv > CROSS_MAX_DEGREE {
        return Ok(None);
    }
    let origin = *a
        .points()
        .points()
        .first()
        .ok_or(defect("a surface has a control point"))?;
    let (Some(ma), Some(mb)) = (moved_homogeneous(a, origin)?, moved_homogeneous(b, origin)?)
    else {
        return Ok(None);
    };
    let (pa, wa, pb, wb) = (&ma.n, &ma.w, &mb.n, &mb.w);
    let (size_p, size_w) = (largest(&[pa, pb]), largest(&[wa, wb]));
    let degrees = (qu, qv);
    let (sa, sb) = (Side::of(a, pa), Side::of(b, pb));
    let (ta, tb) = (Side::of(a, wa), Side::of(b, wb));
    // the moved nets' own errors pass through the patches' convex combinations no larger
    let e_p = (sa.error(degrees, size_p).max(sb.error(degrees, size_p))
        + ma.e_n.max(mb.e_n)
        + f64::MIN_POSITIVE)
        * (1.0 + gamma(4));
    let e_w = ta.error(degrees, size_w).max(tb.error(degrees, size_w)) + f64::MIN_POSITIVE;
    let (cu, cv) = (product_weights(qu), product_weights(qv));
    let terms = (qu + 1) * (qv + 1);
    let g = gamma(terms + 10);
    let rows = qv + 1;
    let mut bound = 0.0_f64;
    let mut splits = RATIONAL_SPLITS;
    for &us in &cells.u {
        for &vs in &cells.v {
            pay((2 * qu + 1) * (2 * qv + 1))?;
            let zero = [0.0; 1];
            let (xa, xb) = (
                sa.patch([0.0; D], us, vs, degrees)?,
                sb.patch([0.0; D], us, vs, degrees)?,
            );
            let (ya, yb) = (
                ta.patch(zero, us, vs, degrees)?,
                tb.patch(zero, us, vs, degrees)?,
            );
            let (pm, wm) = (
                size(&xa).max(size(&xb)) + e_p,
                size(&ya).max(size(&yb)) + e_w,
            );
            // the patches' own errors through the two products of each term; the least normal
            // number covers every product lost below the range, a few of at most 2^-1074 a term
            let input =
                2.0 * (e_p * wm + e_w * pm + e_p * e_w) * (1.0 + gamma(8)) + f64::MIN_POSITIVE;
            let input_w = (2.0 * e_w * wm + e_w * e_w) * (1.0 + gamma(8)) + f64::MIN_POSITIVE;
            let count = (2 * qu + 1) * (2 * qv + 1);
            let mut piece = Piece {
                degrees: (2 * qu, 2 * qv),
                n: Vec::with_capacity(count),
                w: Vec::with_capacity(count),
                e_n: 0.0,
                e_w: 0.0,
            };
            for i in 0..=2 * qu {
                for j in 0..=2 * qv {
                    let mut n = [0.0_f64; D];
                    let mut mag = [0.0_f64; D];
                    let (mut den, mut den_mag) = (0.0_f64, 0.0_f64);
                    for (k, &fu) in cu.get(i).into_iter().flatten().enumerate() {
                        if fu == 0.0 {
                            continue;
                        }
                        for (m, &fv) in cv.get(j).into_iter().flatten().enumerate() {
                            if fv == 0.0 {
                                continue;
                            }
                            let c = fu * fv;
                            let at = k * rows + m;
                            let other = (i - k) * rows + (j - m);
                            let get = |v: &[[f64; D]], x: usize| {
                                v.get(x).copied().ok_or(defect("a patch holds its points"))
                            };
                            let getw = |v: &[[f64; 1]], x: usize| {
                                v.get(x)
                                    .map(|w| w[0])
                                    .ok_or(defect("a patch holds its weights"))
                            };
                            let (p1, p2) = (get(&xa, at)?, get(&xb, at)?);
                            let (w1, w2) = (getw(&ya, other)?, getw(&yb, other)?);
                            let (v1, v2) = (getw(&ya, at)?, getw(&yb, other)?);
                            for (((nd, md), x), y) in n.iter_mut().zip(&mut mag).zip(p1).zip(p2) {
                                *nd += c * (x * w2 - y * w1);
                                *md += c * (x.abs() * w2.abs() + y.abs() * w1.abs());
                            }
                            let t = c * v1 * v2;
                            den += t;
                            den_mag += t.abs();
                        }
                    }
                    piece.e_n = mag
                        .iter()
                        .fold(piece.e_n, |e, s| e.max(g * s * (1.0 + g) + input));
                    piece.e_w = piece.e_w.max(g * den_mag * (1.0 + g) + input_w);
                    piece.n.push(n);
                    piece.w.push([den]);
                }
            }
            let Some(here) = piece_bound(&piece, want, 0, &mut splits, pay)? else {
                return Ok(None);
            };
            bound = bound.max(here);
        }
    }
    let bound = bound * (1.0 + gamma(FRAME_UNITS));
    if bound.is_finite() {
        Ok(Some(bound))
    } else {
        Err(overflow())
    }
}

/// The cross form over one piece of a common patch: the Bernstein coefficients of its numerator
/// and of its denominator, one pair of degrees, each within its error.
struct Piece<const D: usize> {
    /// The degrees along u and v: `(du + 1) (dv + 1)` coefficients, rows by u.
    degrees: (usize, usize),
    n: Vec<[f64; D]>,
    w: Vec<[f64; 1]>,
    /// The error of each coordinate of `n`.
    e_n: f64,
    /// The error of each of `w`.
    e_w: f64,
}

impl<const D: usize> Piece<D> {
    /// The four quarters of the piece, split at the middle each way.
    fn quarters(&self) -> [Self; 4] {
        let (du, dv) = self.degrees;
        let rounds = gamma(du.saturating_add(dv));
        let e_n = self.e_n + rounds * (size(&self.n) + self.e_n) + f64::MIN_POSITIVE;
        let e_w = self.e_w + rounds * (size(&self.w) + self.e_w) + f64::MIN_POSITIVE;
        let of = |n, w| Self {
            degrees: self.degrees,
            n,
            w,
            e_n,
            e_w,
        };
        let [n0, n1, n2, n3] = quartered(&self.n, self.degrees);
        let [w0, w1, w2, w3] = quartered(&self.w, self.degrees);
        [of(n0, w0), of(n1, w1), of(n2, w2), of(n3, w3)]
    }

    /// The longest point `N_ij / W_ij` of the piece, each coordinate moved by its error and
    /// each denominator taken at its least (the pin's `hull_bound`); `None` where a denominator
    /// is not proved positive, so the hull is not the piece's.
    fn hull_bound(&self) -> Result<Option<f64>> {
        let moved = (D as f64).sqrt().ceil() * self.e_n * (1.0 + gamma(4));
        let mut longest = 0.0_f64;
        if !(moved.is_finite() && self.e_w.is_finite()) {
            return Err(overflow());
        }
        for (n, &[w]) in self.n.iter().zip(&self.w) {
            // an overflowed denominator would divide its point to nothing
            if !w.is_finite() {
                return Err(overflow());
            }
            let least = (w - self.e_w) * (1.0 - gamma(2));
            if least <= 0.0 {
                return Ok(None);
            }
            let length = norm_up(n).ok_or_else(overflow)?;
            longest = longest.max((length + moved) / least);
        }
        let bound = longest * (1.0 + gamma(4));
        if bound.is_finite() {
            Ok(Some(bound))
        } else {
            Err(overflow())
        }
    }
}

/// The largest coordinate size of points.
fn size<const E: usize>(points: &[[f64; E]]) -> f64 {
    points.iter().flatten().fold(0.0_f64, |m, x| m.max(x.abs()))
}

/// Bernstein coefficients of `degrees` (rows by u) over the four quarters of their square, by
/// de Casteljau at the middle each way.
fn quartered<const E: usize>(points: &[[f64; E]], (du, dv): (usize, usize)) -> [Vec<[f64; E]>; 4] {
    let (low, high) = halved(points, du + 1, dv + 1);
    // each half's columns as rows, so the same halving splits it along v
    let along_v = |half: &[[f64; E]]| {
        let (a, b) = halved(&turned(half, dv + 1), dv + 1, du + 1);
        (turned(&a, du + 1), turned(&b, du + 1))
    };
    let ((a, b), (c, d)) = (along_v(&low), along_v(&high));
    [a, b, c, d]
}

/// A row-major grid of `cols` columns, its columns as rows.
fn turned<const E: usize>(points: &[[f64; E]], cols: usize) -> Vec<[f64; E]> {
    (0..cols)
        .flat_map(|c| points.iter().skip(c).step_by(cols).copied())
        .collect()
}

/// The two halves, at the middle of the first direction, of `rows` rows of `cols` coefficients.
fn halved<const E: usize>(
    points: &[[f64; E]],
    rows: usize,
    cols: usize,
) -> (Vec<[f64; E]>, Vec<[f64; E]>) {
    let mut work = points.to_vec();
    let mut low = Vec::with_capacity(points.len());
    let mut last = Vec::with_capacity(points.len());
    for level in (0..rows).rev() {
        // the first row of a level is the lower half's next, its last row the upper half's
        low.extend(work.iter().take(cols));
        last.extend(work.iter().skip(level * cols).take(cols));
        for at in 0..level * cols {
            let next = work.get(at + cols).copied();
            if let (Some(x), Some(y)) = (work.get_mut(at), next) {
                for (p, q) in x.iter_mut().zip(y) {
                    *p = 0.5 * *p + 0.5 * q;
                }
            }
        }
    }
    let high = last.chunks(cols.max(1)).rev().flatten().copied().collect();
    (low, high)
}

/// The bound of one piece ([`Piece::hull_bound`]) or, where that is above `want` (or there is
/// none) and the caps allow, the smaller of it and the largest of its quarters' (the pin's
/// `piece_bound`). The quarters' coefficients are paid for before they are made. Where the piece has a bound and a quarter has none, the piece's stands.
fn piece_bound<const D: usize>(
    piece: &Piece<D>,
    want: f64,
    depth: usize,
    splits: &mut usize,
    pay: &mut dyn FnMut(usize) -> Result<()>,
) -> Result<Option<f64>> {
    let here = piece.hull_bound()?;
    if here.is_some_and(|b| b <= want) || depth >= RATIONAL_DEPTH || *splits == 0 {
        return Ok(here);
    }
    pay(4 * piece.n.len())?;
    *splits -= 1;
    let mut worst = 0.0_f64;
    for quarter in piece.quarters() {
        match piece_bound(&quarter, want, depth + 1, splits, pay) {
            Ok(Some(b)) => worst = worst.max(b),
            Ok(None) => return Ok(here),
            Err(e @ (NurbsSurfaceError::Exhausted(_) | NurbsSurfaceError::Stopped(_))) => {
                return Err(e);
            }
            Err(e) => return here.map(Some).ok_or(e),
        }
    }
    Ok(Some(here.map_or(worst, |b| b.min(worst))))
}

/// One surface's knots and a net on them (its points, its homogeneous points or its
/// weights).
#[derive(Clone, Copy)]
struct Side<'a, const E: usize> {
    u: &'a KnotVector,
    v: &'a KnotVector,
    net: &'a Net<[f64; E]>,
}

impl<'a, const E: usize> Side<'a, E> {
    fn of<const D: usize>(s: &'a NurbsSurface<D>, net: &'a Net<[f64; E]>) -> Self {
        Self {
            u: s.knot_vector(ParamAxis::U),
            v: s.knot_vector(ParamAxis::V),
            net,
        }
    }

    /// The coordinate error of a patch point of this side raised to `(qu, qv)`, moved into
    /// the frame (module docs).
    fn error(&self, (qu, qv): (usize, usize), size: f64) -> f64 {
        let (p, q) = (self.u.degree(), self.v.degree());
        let mut err = gamma(p.saturating_add(q).saturating_mul(LEVEL_UNITS)) * 2.0 * size;
        if qu > p || qv > q {
            err += gamma(qu.saturating_add(qv).saturating_mul(ELEVATION_UNITS)) * (size + err);
        }
        err + gamma(FRAME_UNITS) * size
    }

    /// The Bézier control points of the patch over `[us, ue] × [vs, ve]` (inside one span
    /// each way), moved by `-origin` and raised to `(qu, qv)`: `qu + 1` rows of `qv + 1`, in
    /// one buffer.
    fn patch(
        &self,
        origin: [f64; E],
        [us, ue]: [f64; 2],
        [vs, ve]: [f64; 2],
        (qu, qv): (usize, usize),
    ) -> Result<Vec<[f64; E]>> {
        let (p, q) = (self.u.degree(), self.v.degree());
        let span = |k: &KnotVector, t: f64| {
            k.span(t, Approach::Above)
                .map_err(|_| defect("a common span starts at a finite knot"))
        };
        let (ku, kv) = (span(self.u, us)?, span(self.v, vs)?);
        let (fu, fv) = (
            ku.checked_sub(p)
                .ok_or(defect("a span has its degree of rows before it"))?,
            kv.checked_sub(q)
                .ok_or(defect("a span has its degree of columns before it"))?,
        );
        // along v on each of the p + 1 rows
        let mut grid: Vec<Vec<[f64; E]>> = Vec::with_capacity(p + 1);
        for i in fu..=ku {
            let row = self
                .net
                .row(i)
                .and_then(|r| r.get(fv..=kv))
                .ok_or(defect("a span's rows are inside the net"))?;
            let moved: Vec<[f64; E]> = row.iter().map(|x| sub(*x, origin)).collect();
            grid.push(piece(&moved, self.v.knots(), kv, q, [vs, ve])?);
        }
        // along u on each of the q + 1 columns, raised in u
        let mut columns: Vec<Vec<[f64; E]>> = Vec::with_capacity(q + 1);
        for c in 0..=q {
            let column: Vec<[f64; E]> = grid
                .iter()
                .map(|r| r.get(c).copied())
                .collect::<Option<_>>()
                .ok_or(defect("a row's piece has q + 1 points"))?;
            let along_u = piece(&column, self.u.knots(), ku, p, [us, ue])?;
            columns.push(raise(along_u, qu)?);
        }
        // the rows of the patch, raised in v
        let mut out = Vec::with_capacity((qu + 1) * (qv + 1));
        for r in 0..=qu {
            let row: Vec<[f64; E]> = columns
                .iter()
                .map(|c| c.get(r).copied())
                .collect::<Option<_>>()
                .ok_or(defect("a column's piece has qu + 1 points"))?;
            out.extend(raise(row, qv)?);
        }
        Ok(out)
    }
}

fn sub<const E: usize>(mut x: [f64; E], o: [f64; E]) -> [f64; E] {
    for (a, b) in x.iter_mut().zip(o) {
        *a -= b;
    }
    x
}

/// A Bézier piece's points raised to degree `q` (as they are for `q` its degree).
fn raise<const E: usize>(points: Vec<[f64; E]>, q: usize) -> Result<Vec<[f64; E]>> {
    let p = points.len().saturating_sub(1);
    if q <= p {
        return Ok(points);
    }
    bezier::elevate(&points, q - p).map_err(|_| defect("a Bézier piece raised to at most the cap"))
}

/// The Bézier control points over `[s, e]` of the span `k` of degree `p` on `knots`, whose
/// `p + 1` local points are `local`: the blossom at `s` taken `p - m` times and `e` `m` times.
fn piece<const E: usize>(
    local: &[[f64; E]],
    knots: &[f64],
    k: usize,
    p: usize,
    [s, e]: [f64; 2],
) -> Result<Vec<[f64; E]>> {
    let first = k
        .checked_sub(p)
        .ok_or(defect("a span has its degree of points before it"))?;
    let knot = |i: usize| {
        knots
            .get(i)
            .copied()
            .ok_or(defect("a span's knots are inside the knot vector"))
    };
    let mut out = Vec::with_capacity(p + 1);
    for m in 0..=p {
        let mut buf = local.to_vec();
        for r in 1..=p {
            let x = if r + m <= p { s } else { e };
            for t in 0..=(p - r) {
                let j = first + r + t;
                let (lo, hi) = (knot(j)?, knot(j + p + 1 - r)?);
                if hi <= lo {
                    return Err(defect("a span of non-zero length has distinct end knots"));
                }
                // past the floating range a finite numerator over it is 0, not the factor
                let length = hi - lo;
                if !length.is_finite() {
                    return Err(overflow());
                }
                let alpha = ((x - lo) / length).clamp(0.0, 1.0);
                let next = *buf.get(t + 1).ok_or(defect("a level holds its points"))?;
                let cur = buf.get_mut(t).ok_or(defect("a level holds its points"))?;
                for (a, b) in cur.iter_mut().zip(next) {
                    *a = (1.0 - alpha) * *a + alpha * b;
                }
            }
        }
        out.push(*buf.first().ok_or(defect("the recurrence leaves a point"))?);
    }
    Ok(out)
}

/// The common spans of two knot vectors on one domain: the union of their breakpoints, in
/// order, as windows.
fn common_spans(a: &KnotVector, b: &KnotVector) -> Vec<[f64; 2]> {
    let (lo, hi) = a.ends();
    let mut breaks: Vec<f64> = a
        .knots()
        .iter()
        .chain(b.knots())
        .copied()
        .filter(|&t| t > lo && t < hi)
        .collect();
    breaks.push(lo);
    breaks.push(hi);
    breaks.sort_by(f64::total_cmp);
    breaks.dedup();
    breaks
        .windows(2)
        .filter_map(|w| Some([*w.first()?, *w.get(1)?]))
        .collect()
}

/// The cells two surfaces on one domain have in common: their common spans each way.
struct CommonCells {
    u: Vec<[f64; 2]>,
    v: Vec<[f64; 2]>,
}

impl CommonCells {
    fn of<const D: usize>(a: &NurbsSurface<D>, b: &NurbsSurface<D>) -> Self {
        let along = |axis| common_spans(a.knot_vector(axis), b.knot_vector(axis));
        Self {
            u: along(ParamAxis::U),
            v: along(ParamAxis::V),
        }
    }
}

/// The polynomial patch form of the module docs for two nets of `E` coordinates on one
/// domain, over the `cells` they have in common: each is paid for before its patches are made, a unit for each
/// control point compared.
fn patch_gap<const E: usize>(
    a: Side<'_, E>,
    b: Side<'_, E>,
    cells: &CommonCells,
    pay: &mut dyn FnMut(usize) -> Result<()>,
) -> Result<f64> {
    let origin = *a
        .net
        .points()
        .first()
        .ok_or(defect("a surface has a control point"))?;
    let size = a
        .net
        .points()
        .iter()
        .chain(b.net.points())
        .flat_map(|x| x.iter().zip(origin).map(|(c, o)| (c - o).abs()))
        .fold(0.0_f64, f64::max);
    let degrees = (
        a.u.degree().max(b.u.degree()),
        a.v.degree().max(b.v.degree()),
    );
    let err = (E as f64).sqrt().ceil() * (a.error(degrees, size) + b.error(degrees, size));
    let mut gap = 0.0_f64;
    let mut diff = [0.0_f64; E];
    for &us in &cells.u {
        for &vs in &cells.v {
            pay((degrees.0 + 1) * (degrees.1 + 1))?;
            let pa = a.patch(origin, us, vs, degrees)?;
            let pb = b.patch(origin, us, vs, degrees)?;
            if pa.len() != pb.len() {
                return Err(defect("two patches raised to one pair of degrees pair up"));
            }
            for (x, y) in pa.iter().zip(&pb) {
                for ((d, s), t) in diff.iter_mut().zip(x).zip(y) {
                    *d = s - t;
                }
                gap = gap.max(norm_up(&diff).ok_or_else(overflow)?);
            }
        }
    }
    let bound = (gap + err) * (1.0 + gamma(FRAME_UNITS));
    if bound.is_finite() {
        Ok(bound)
    } else {
        Err(overflow())
    }
}

#[cfg(test)]
mod tests;
