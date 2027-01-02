// Moved from solidcore `solidcore/crates/solidcore/src/offset/construction/bernstein.rs`, with
// `bernstein_roots` and `bernstein_halves` from
// `solidcore/crates/solidcore/src/query/tangent_edge.rs`, at commit
// 03e16c9ee766de5b9b1ced845e5149d62ff493b8.
// Upstream record (verbatim from those files): bernstein.rs: Upstream: none (not upstream;
// solidcore-native, tangency-labs/solidcore#2350 §1.1). tangent_edge.rs: Upstream: none (not
// in SMLib; SMLib's `IsTangentSector` samples five fixed stations,
// [`crate::topology::edgeuse::p2::is_tangent_sector`]).
// Changes: only these items of tangent_edge.rs moved (the rest needs curves, surfaces and the
// kernel). The binomial table is one shared table built on first use (`binomial`), so
// `Binomials` (`new`, `get`, `Default`) is gone and no operation takes it (`mul`, `elevate`,
// `add_scaled`, `add`, `sub` and the vector and bounded forms): the same Pascal sums, so the
// same values. The vector of three polynomials is the struct `Poly3` (`Bernstein3` and
// `Bounded3` its aliases) where the pin had `[Bernstein2; 3]` and `[Bounded; 3]`, and the
// pin's free functions are its methods: `dot`/`dot_bounded` are `Poly3::dot`,
// `cross`/`cross_bounded` `Poly3::cross`, `sub3`/`sub3_bounded` `Poly3::sub`,
// `mul3`/`mul3_bounded` `Poly3::mul_each`, `deriv_u3`/`deriv_u3_bounded` and
// `deriv_v3`/`deriv_v3_bounded` `Poly3::deriv_u` and `Poly3::deriv_v`, `restrict3`
// `Poly3::restrict`, `eval3` `Poly3::eval` and `unbounded3` `Poly3::unbounded`, over the
// trait `Algebra` that `Bernstein2` and `Bounded` implement (each method the type's own).
// `Bounded::quarter` takes two `Half`s where the pin took the bools `upper_u` and
// `upper_v`. `bernstein_roots` takes `RootLimits` and returns `Roots` (the places and
// whether all were isolated) where the pin took a depth, a `&mut usize` work budget and a
// `&mut Vec` it appended to and returned the flag; the recursion is the private
// `roots_in`, unchanged but for those, and its `bernstein_value` is this file's
// `eval_1d` (the same de Casteljau levels, `(1 - s) x + s y` for `x (1 - s) + y s`: the same
// products and sums, so the same bits). Errors are `NumError::InvalidInput` with the pin's
// operation and reasons. `gamma` is `scx_num::certified::gamma`, `Vec3`
// `scx_num::vector3d::Vec3`. The tests are in the difftest (`t_bern`), checked against exact
// rationals. Results unchanged bit for bit, but for `bernstein_roots`' simple roots: where
// the pin bisects an isolated root from the whole piece (64 de Casteljau evaluations at
// most), `simple_root` refines it by safeguarded Newton in O(n) a step, certifies it by
// de Casteljau's signs four units in the last place either side, and bisects between those
// to rounding, falling back to the pin's bisection where either step fails, then halving the
// count of floats left until two neighbouring ones are (62 more at most). The place moves only
// where the pin's 64 halvings stop short of rounding (a root within about 5e-4 of
// the piece's start) or the sign of de Casteljau's value changes more than once near the
// root; the difftest judges those against the exact polynomial (`bern_roots`).
//! Tensor-product Bernstein polynomials on the unit square: the exact algebra the offset
//! certificates bound (products, derivatives, subdivision, coefficient bounds), and the
//! roots of a polynomial in one variable in Bernstein form.
//!
//! Upstream: none (not upstream; solidcore-native, tangency-labs/solidcore#2350 §1.1, and
//! solidcore's tangent-edge proof).
//!
//! | Rust | Upstream |
//! |------|----------|
//! | [`Bernstein2`], [`binomial`], [`Bounded`], [`Poly3`], [`Half`] | none |
//! | [`bernstein_roots`], [`RootLimits`], [`Roots`] | none |
//!
//! A polynomial of degrees `(du, dv)` is `sum c[i][j] B_i^du(s) B_j^dv(t)` on `[0, 1]^2`.
//! Its values lie in the convex hull of its coefficients, so [`Bernstein2::min_coefficient`]
//! and [`Bernstein2::max_coefficient`] bound it (Farouki & Rajan 1987); subdividing tightens
//! the bound. The product of degrees `(du, dv)` has the coefficients
//! `sum C(a_u, i_a) C(a_v, j_a) C(b_u, i_b) C(b_v, j_b) a_(i_a j_a) b_(i_b j_b) / (C(du, i) C(dv, j))`
//! over `i_a + i_b = i`, `j_a + j_b = j`; elevation is a product with the polynomial whose
//! coefficients are all 1; a derivative's coefficients are `n (c_(i+1) - c_i)`; a split is
//! de Casteljau's (Farin, *Curves and Surfaces for CAGD*, §5).
//!
//! A [`Bounded`] polynomial carries, beside the coefficients floating point gave it, a bound
//! of their distance from the exact polynomial's: a running error bound (Higham 2002, §3.3),
//! each operation's rounding counted as `gamma` of the magnitudes it combines
//! ([`product_rounding`]) and the errors of its operands carried through.
//!
//! [`bernstein_roots`] isolates the roots of a polynomial in one variable by the variation
//! diminishing property: no sign change in the coefficients means no root, exactly one
//! means one simple root (refined by safeguarded Newton, certified by a sign change a few
//! units in the last place either side and bisected between those to rounding), otherwise
//! the halves are
//! searched, to the depth and number of subdivisions [`RootLimits`] allows. Each root is
//! reported once, in increasing order along the interval: a zero coefficient at an end of a
//! piece is a root at that end, which the piece's parent (or the call, for the ends of the
//! whole interval) reports, so a root on a split point is not reported again by each half
//! and each level below it.
//!
//! Deviations: none (new code). Degrees are bounded by [`MAX_DEGREE`], as the pin's are,
//! unless asked wide ([`Bernstein2::new_wide`], [`Bernstein2::mul_wide`],
//! [`Bernstein2::elevate_wide`]), up to [`MAX_WIDE_DEGREE`]; a sum takes its terms' degrees. From the pin's
//! `bernstein_roots`: a simple root is refined by Newton's method before it is bisected,
//! which moves it only where it is more exact (the header above). A root on a split point is
//! reported once, in order, where the pin repeated it once per halving level.

pub use scx_num::binomial::binomial;
use scx_num::binomial::binomials;
use scx_num::certified::gamma;
use scx_num::error::Invalid;
use scx_num::vector3d::Vec3;
use scx_num::{NumError, Result};
use std::borrow::Cow;

/// The operation the refusals report (solidcore's `offset::construction::bernstein`).
pub const OP: &str = "offset::construction::bernstein";

/// The largest degree in either direction a polynomial or product may reach
/// ([`Bernstein2::new`], [`Bernstein2::mul`], [`Bernstein2::elevate`]), as in the pin: above
/// the certificates' degrees, the highest of which is the regularity test's tangent bound on
/// a G2 round's rational septic net, `q1 (x2 + c^2)` of degree 100. A guard on the work a
/// product may take, not a limit of the representation ([`MAX_WIDE_DEGREE`]).
pub const MAX_DEGREE: usize = 128;

/// The largest degree in either direction a polynomial asked wide may have
/// ([`Bernstein2::new_wide`], [`Bernstein2::mul_wide`], [`Bernstein2::elevate_wide`]): the largest `n` whose binomials `C(2 n, k)` (the
/// products' scalings) are all finite in `f64` (`C(1024, 512)` is about `4.5e306`). Reached by
/// the setback fill's normal-field certificate, whose discriminant on a degree `(12, 9)`
/// rational patch beside two curved faces is of degree about `(450, 340)` (the pin's tensors
/// have no bound), and by the patch tangent's bound across a side, whose two normals' products
/// are of degree up to 184 on a patch of a curve's highest degree (scx-make `patch::join`).
pub const MAX_WIDE_DEGREE: usize = 512;

const _: () = assert!(
    2 * MAX_DEGREE <= scx_num::binomial::COMMON_MAX_ROW
        && 2 * MAX_WIDE_DEGREE <= scx_num::binomial::MAX_ROW
);

const fn invalid(reason: Invalid) -> NumError {
    NumError::invalid_input(OP, reason)
}

/// [`Bernstein2::mul_within`] of two bicubics scaled by their binomials
/// ([`Bernstein2::bicubic`]): the same sums in the same order as [`accumulate_any`] (`a`'s row,
/// `b`'s row, `a`'s column), in arrays of the known sizes, then over the product's
/// binomials; the coefficients row by row (row SD157: the patches a NURBS inversion bounds
/// are bicubic, and the general loop's slices and allocations were most of its work).
fn bicubic_product(a: &[[f64; 4]; 4], b: &[[f64; 4]; 4]) -> Vec<f64> {
    let mut out = [[0.0_f64; 7]; 7];
    for (ia, ra) in a.iter().enumerate() {
        for (ib, rb) in b.iter().enumerate() {
            let Some(row) = out.get_mut(ia + ib) else {
                continue;
            };
            for (ja, &x) in ra.iter().enumerate() {
                let Some(slots) = row.get_mut(ja..ja + 4) else {
                    continue;
                };
                for (slot, &y) in slots.iter_mut().zip(rb) {
                    *slot += x * y;
                }
            }
        }
    }
    let b6 = binomials(6);
    let mut flat = Vec::with_capacity(49);
    for (row, &bi) in out.iter().zip(b6) {
        flat.extend(row.iter().zip(b6).map(|(&x, &bj)| x / (bi * bj)));
    }
    flat
}

/// [`Bernstein2::mul_within`]'s sums for `b`'s rows `N` long: `a`'s coefficients times their
/// binomials, each times all of `b` (scaled already), into `out`'s rows `w` long. The terms of
/// a coefficient of the product come in `a`'s order, row by row.
// perf: `b`'s rows run inside `a`'s columns. With these two loops the other way round, a run
// of `out` overlaps the run written just before it, and its read waits for that write.
// Inlined, the loops lose that the slices are apart, and take up to 1.7 times as long.
#[inline(never)]
fn accumulate<const N: usize>(a: &Bernstein2, b: &[f64], w: usize, out: &mut [f64]) {
    let finite = b.iter().all(|y| y.is_finite());
    let (bu, bv) = (binomials(a.du), binomials(a.dv));
    for (ia, (ra, &bi)) in a.rows().zip(bu).enumerate() {
        for (ja, (&x, &bj)) in ra.iter().zip(bv).enumerate() {
            // perf: a patch's share of one height is mostly zeros; the sums are the same bits, as
            // none is `-0` and every number of `b` is finite
            if x == 0.0 && finite {
                continue;
            }
            let x = x * bi * bj;
            for (ib, rb) in b.as_chunks::<N>().0.iter().enumerate() {
                let at = (ia + ib) * w + ja;
                let Some(slots) = out
                    .get_mut(at..at + N)
                    .and_then(|s| <&mut [f64; N]>::try_from(s).ok())
                else {
                    continue;
                };
                for (slot, &y) in slots.iter_mut().zip(rb) {
                    *slot += x * y;
                }
            }
        }
    }
}

/// [`accumulate`] for `b`'s rows of any length `wb` and `a`'s rows `wa` long, `a` scaled too.
// perf: `b`'s rows run outside `a`'s columns here, as these rows are long: the wait for the
// run before is then a small part, and all of `b` at each column would leave the first cache.
fn accumulate_any(a: &[f64], b: &[f64], (wa, wb, w): (usize, usize, usize), out: &mut [f64]) {
    if wa == 0 || wb == 0 {
        return;
    }
    let finite = b.iter().all(|y| y.is_finite());
    for (ia, ra) in a.chunks_exact(wa).enumerate() {
        // perf: a row of zeros, and a zero, as in [`accumulate`]
        if finite && ra.iter().all(|x| *x == 0.0) {
            continue;
        }
        for (ib, rb) in b.chunks_exact(wb).enumerate() {
            let row = (ia + ib) * w;
            let Some(dst) = out.get_mut(row..row + w) else {
                continue;
            };
            for (ja, &x) in ra.iter().enumerate() {
                if x == 0.0 && finite {
                    continue;
                }
                let Some(slots) = dst.get_mut(ja..ja + wb) else {
                    continue;
                };
                for (slot, &y) in slots.iter_mut().zip(rb) {
                    *slot += x * y;
                }
            }
        }
    }
}

/// The operations a polynomial and a bounded polynomial share, so [`Poly3`] serves both.
pub trait Algebra: Sized {
    /// The product.
    ///
    /// # Errors
    ///
    /// `InvalidInput` when a degree of the product exceeds [`MAX_DEGREE`].
    fn mul(&self, other: &Self) -> Result<Self>;
    /// The sum, in the larger degrees.
    ///
    /// # Errors
    ///
    /// Those of the elevation.
    fn add(&self, other: &Self) -> Result<Self>;
    /// The difference, in the larger degrees.
    ///
    /// # Errors
    ///
    /// Those of the elevation.
    fn sub(&self, other: &Self) -> Result<Self>;
    /// `self + x * other`, in the larger degrees.
    ///
    /// # Errors
    ///
    /// Those of the elevation.
    fn add_scaled(&self, other: &Self, x: f64) -> Result<Self>;
    /// The constant `x`, exact.
    #[must_use]
    fn constant(x: f64) -> Self;
    /// The partial derivative in the first parameter.
    #[must_use]
    fn deriv_u(&self) -> Self;
    /// The partial derivative in the second parameter.
    #[must_use]
    fn deriv_v(&self) -> Self;
    /// `x` times the polynomial.
    #[must_use]
    fn scale(&self, x: f64) -> Self;
    /// The polynomial with its two parameters swapped.
    #[must_use]
    fn transpose_uv(&self) -> Self;
    /// The polynomial with its second parameter reversed.
    #[must_use]
    fn flip_v(&self) -> Self;
    /// The exact quotient by `1 - v` where the polynomial vanishes on `v = 1`.
    #[must_use]
    fn div_v1(&self) -> Option<Self>;
}

/// A tensor-product Bernstein polynomial on `[0, 1]^2`.
#[derive(Debug, Clone, PartialEq)]
pub struct Bernstein2 {
    du: usize,
    dv: usize,
    /// `c[i * (dv + 1) + j]`.
    c: Vec<f64>,
}

impl Bernstein2 {
    /// The polynomial of degrees `(du, dv)` with coefficients `c` (row `i` holds
    /// `c[i][0..=dv]`).
    ///
    /// # Errors
    ///
    /// `InvalidInput` when `c` does not hold `(du + 1) (dv + 1)` values or a degree
    /// exceeds [`MAX_DEGREE`].
    pub fn new(du: usize, dv: usize, c: Vec<f64>) -> Result<Self> {
        Self::new_within(du, dv, c, MAX_DEGREE)
    }

    /// [`Self::new`] for degrees up to [`MAX_WIDE_DEGREE`] (the forms of
    /// [`Self::mul_wide`]).
    ///
    /// # Errors
    ///
    /// `InvalidInput` when `c` does not hold `(du + 1) (dv + 1)` values or a degree
    /// exceeds [`MAX_WIDE_DEGREE`].
    pub fn new_wide(du: usize, dv: usize, c: Vec<f64>) -> Result<Self> {
        Self::new_within(du, dv, c, MAX_WIDE_DEGREE)
    }

    /// [`Self::new`] with degrees up to `bound`.
    fn new_within(du: usize, dv: usize, c: Vec<f64>, bound: usize) -> Result<Self> {
        if du > bound || dv > bound {
            return Err(invalid(Invalid::Unrepresentable));
        }
        if c.len() != (du + 1) * (dv + 1) {
            return Err(invalid(Invalid::SizeMismatch));
        }
        Ok(Self { du, dv, c })
    }

    /// The constant `x`.
    #[must_use]
    pub fn constant(x: f64) -> Self {
        Self {
            du: 0,
            dv: 0,
            c: vec![x],
        }
    }

    /// The degrees `(du, dv)`.
    #[must_use]
    pub const fn degrees(&self) -> (usize, usize) {
        (self.du, self.dv)
    }

    /// The coefficients, row by row.
    #[must_use]
    pub fn coefficients(&self) -> &[f64] {
        &self.c
    }

    fn rows(&self) -> impl Iterator<Item = &[f64]> + '_ {
        self.c.chunks(self.dv + 1)
    }

    /// A bicubic's coefficients times their binomials, as [`Self::mul_within`] scales them
    /// (`(c C(3, i)) C(3, j)`); `None` for other degrees.
    fn bicubic(&self) -> Option<[[f64; 4]; 4]> {
        if (self.du, self.dv) != (3, 3) {
            return None;
        }
        let b = binomials(3);
        let mut out = [[0.0; 4]; 4];
        for ((row, r), &bi) in out.iter_mut().zip(self.rows()).zip(b) {
            for ((slot, &x), &bj) in row.iter_mut().zip(r).zip(b) {
                *slot = x * bi * bj;
            }
        }
        Some(out)
    }

    /// The smallest coefficient: a lower bound of the polynomial on the square.
    #[must_use]
    pub fn min_coefficient(&self) -> f64 {
        self.c.iter().copied().fold(f64::INFINITY, f64::min)
    }

    /// The largest coefficient: an upper bound of the polynomial on the square.
    #[must_use]
    pub fn max_coefficient(&self) -> f64 {
        self.c.iter().copied().fold(f64::NEG_INFINITY, f64::max)
    }

    /// The largest coefficient magnitude: a bound of `|f|` on the square.
    #[must_use]
    pub fn max_abs_coefficient(&self) -> f64 {
        self.c.iter().fold(0.0, |m, x| m.max(x.abs()))
    }

    /// `x * self`.
    #[must_use]
    pub fn scale(&self, x: f64) -> Self {
        Self {
            du: self.du,
            dv: self.dv,
            c: self.c.iter().map(|c| c * x).collect(),
        }
    }

    /// The product `self * other`, of degrees the sums of theirs.
    ///
    /// # Errors
    ///
    /// `InvalidInput` when a degree of the product exceeds [`MAX_DEGREE`].
    pub fn mul(&self, other: &Self) -> Result<Self> {
        self.mul_within(other, MAX_DEGREE)
    }

    /// [`Self::mul`] for a product of degrees up to [`MAX_WIDE_DEGREE`]: the same arithmetic,
    /// for the certificates that need it (its work grows with the square of the
    /// coefficients' count).
    ///
    /// # Errors
    ///
    /// `InvalidInput` when a degree of the product exceeds [`MAX_WIDE_DEGREE`].
    pub fn mul_wide(&self, other: &Self) -> Result<Self> {
        self.mul_within(other, MAX_WIDE_DEGREE)
    }

    /// The coefficient `(i, j)` of [`Self::mul`]'s product, alone and with the same bits: the
    /// same terms (each factor's coefficient times its binomials) summed in the same order,
    /// `self`'s coefficients row by row, then over the product's binomials.
    ///
    /// # Errors
    ///
    /// `InvalidInput` when a degree of the product exceeds [`MAX_DEGREE`] (as
    /// [`Self::mul`]), or where `(i, j)` is past the product's degrees.
    pub fn mul_coefficient(&self, other: &Self, i: usize, j: usize) -> Result<f64> {
        let (du, dv) = (self.du + other.du, self.dv + other.dv);
        if du > MAX_DEGREE || dv > MAX_DEGREE {
            return Err(invalid(Invalid::Unrepresentable));
        }
        if i > du || j > dv {
            return Err(invalid(Invalid::SizeMismatch));
        }
        let at = |f: &Self, r: usize, c: usize| -> Result<f64> {
            let x =
                f.c.get(r * (f.dv + 1) + c)
                    .copied()
                    .ok_or_else(|| invalid(Invalid::SizeMismatch))?;
            Ok(x * binomial(f.du, r) * binomial(f.dv, c))
        };
        let mut sum = 0.0;
        for ia in i.saturating_sub(other.du)..=i.min(self.du) {
            for ja in j.saturating_sub(other.dv)..=j.min(self.dv) {
                sum += at(self, ia, ja)? * at(other, i - ia, j - ja)?;
            }
        }
        Ok(sum / (binomial(du, i) * binomial(dv, j)))
    }

    /// The product, refused past `bound` in either direction.
    ///
    /// Each coefficient of the product sums its terms in the same order as
    /// [`Self::mul_coefficient`]: `self`'s coefficients row by row. The loops run `self`'s
    /// row, then `other`'s, then `self`'s column, so a row of `other` adds into a run of the
    /// product's row at once; a coefficient's terms still come in that order, the same bits
    /// (row SD157: the loop it replaces sliced the product once per pair of rows and
    /// coefficient, and scaled a square's factor twice).
    fn mul_within(&self, other: &Self, bound: usize) -> Result<Self> {
        let (du, dv) = (self.du + other.du, self.dv + other.dv);
        if du > bound || dv > bound {
            return Err(invalid(Invalid::Unrepresentable));
        }
        if dv == 0 || du == 0 {
            // A polynomial in just one direction (e.g. the weights of a
            // section's fourth derivative). The other binomials are all
            // one. Convolve the coefficients in the tensor product's
            // order without building either scaled table.
            let (a, b) = (binomials(self.du + self.dv), binomials(other.du + other.dv));
            let mut out = vec![0.0; du + dv + 1];
            for (i, (&x, &bi)) in self.c.iter().zip(a).enumerate() {
                let Some(dst) = out.get_mut(i..) else {
                    continue;
                };
                let x = x * bi;
                for ((slot, &y), &bj) in dst.iter_mut().zip(&other.c).zip(b) {
                    *slot += x * (y * bj);
                }
            }
            for (slot, &bi) in out.iter_mut().zip(binomials(du + dv)) {
                *slot /= bi;
            }
            return Self::new_within(du, dv, out, bound);
        }
        if let Some(a) = self.bicubic() {
            // a square's factors are one: scaled once
            let b = if core::ptr::eq(self, other) {
                Some(a)
            } else {
                other.bicubic()
            };
            if let Some(b) = b {
                return Self::new_within(du, dv, bicubic_product(&a, &b), bound);
            }
        }
        // a factor's coefficients times their binomials: `(c C(du, i)) C(dv, j)`
        let scaled = |f: &Self| -> Vec<f64> {
            let (bu, bv) = (binomials(f.du), binomials(f.dv));
            let mut out = f.c.clone();
            for (row, &bi) in out.chunks_mut(f.dv + 1).zip(bu) {
                for (x, &bj) in row.iter_mut().zip(bv) {
                    *x = *x * bi * bj;
                }
            }
            out
        };
        let (wa, wb, w) = (self.dv + 1, other.dv + 1, dv + 1);
        let b = scaled(other);
        let mut out = vec![0.0; (du + 1) * w];
        match wb {
            2 => accumulate::<2>(self, &b, w, &mut out),
            3 => accumulate::<3>(self, &b, w, &mut out),
            4 => accumulate::<4>(self, &b, w, &mut out),
            5 => accumulate::<5>(self, &b, w, &mut out),
            6 => accumulate::<6>(self, &b, w, &mut out),
            7 => accumulate::<7>(self, &b, w, &mut out),
            8 => accumulate::<8>(self, &b, w, &mut out),
            9 => accumulate::<9>(self, &b, w, &mut out),
            10 => accumulate::<10>(self, &b, w, &mut out),
            11 => accumulate::<11>(self, &b, w, &mut out),
            12 => accumulate::<12>(self, &b, w, &mut out),
            13 => accumulate::<13>(self, &b, w, &mut out),
            _ => accumulate_any(&scaled(self), &b, (wa, wb, w), &mut out),
        }
        let (bu, bv) = (binomials(du), binomials(dv));
        for (row, &bi) in out.chunks_mut(w).zip(bu) {
            for (slot, &bj) in row.iter_mut().zip(bv) {
                *slot /= bi * bj;
            }
        }
        Self::new_within(du, dv, out, bound)
    }

    /// The same polynomial written in degrees `(du, dv)` (at least its own).
    ///
    /// # Errors
    ///
    /// `InvalidInput` for a degree below the polynomial's own or above [`MAX_DEGREE`].
    pub fn elevate(&self, du: usize, dv: usize) -> Result<Self> {
        self.elevate_within(du, dv, MAX_DEGREE)
    }

    /// [`Self::elevate`] to degrees up to [`MAX_WIDE_DEGREE`].
    ///
    /// # Errors
    ///
    /// `InvalidInput` for a degree below the polynomial's own or above
    /// [`MAX_WIDE_DEGREE`].
    pub fn elevate_wide(&self, du: usize, dv: usize) -> Result<Self> {
        self.elevate_within(du, dv, MAX_WIDE_DEGREE)
    }

    /// [`Self::elevate`] to degrees up to `bound`.
    fn elevate_within(&self, du: usize, dv: usize, bound: usize) -> Result<Self> {
        if du < self.du || dv < self.dv {
            return Err(invalid(Invalid::SizeMismatch));
        }
        if du == self.du && dv == self.dv {
            return Ok(self.clone());
        }
        // Before the ones are counted: their number can be too large for a `usize`.
        if du > bound || dv > bound {
            return Err(invalid(Invalid::Unrepresentable));
        }
        let ones = Self::new_within(
            du - self.du,
            dv - self.dv,
            vec![1.0; (du - self.du + 1) * (dv - self.dv + 1)],
            bound,
        )?;
        self.mul_within(&ones, bound)
    }

    /// `self + x * other`, in the larger of the two degrees (wide where either is: the
    /// degrees of a sum are its terms').
    ///
    /// # Errors
    ///
    /// Those of [`Self::elevate_wide`].
    pub fn add_scaled(&self, other: &Self, x: f64) -> Result<Self> {
        let (du, dv) = (self.du.max(other.du), self.dv.max(other.dv));
        let (a, o) = (self.raised(du, dv)?, other.raised(du, dv)?);
        let c = a.c.iter().zip(&o.c).map(|(p, q)| p + x * q).collect();
        Self::new_wide(du, dv, c)
    }

    /// [`Self::elevate_wide`], read as it is where already in degrees `(du, dv)` (the
    /// elevation is then a copy; row SD157).
    fn raised(&self, du: usize, dv: usize) -> Result<Cow<'_, Self>> {
        if (self.du, self.dv) == (du, dv) {
            Ok(Cow::Borrowed(self))
        } else {
            self.elevate_wide(du, dv).map(Cow::Owned)
        }
    }

    /// `self + other`.
    ///
    /// # Errors
    ///
    /// Those of [`Self::elevate`].
    pub fn add(&self, other: &Self) -> Result<Self> {
        self.add_scaled(other, 1.0)
    }

    /// `self - other`.
    ///
    /// # Errors
    ///
    /// Those of [`Self::elevate`].
    pub fn sub(&self, other: &Self) -> Result<Self> {
        self.add_scaled(other, -1.0)
    }

    /// The partial derivative in the first parameter (degree `du - 1`; the zero
    /// polynomial of degree `(0, dv)` for a constant in it).
    #[must_use]
    pub fn deriv_u(&self) -> Self {
        if self.du == 0 {
            return Self {
                du: 0,
                dv: self.dv,
                c: vec![0.0; self.dv + 1],
            };
        }
        #[allow(clippy::cast_precision_loss)] // a degree, at most `MAX_DEGREE`
        let k = self.du as f64;
        // perf: one vector filled in place, no vector per row (row PF6106: a field trace
        // takes these partials of every square)
        let w = self.dv + 1;
        let c = self
            .c
            .iter()
            .zip(self.c.iter().skip(w))
            .map(|(x, y)| k * (y - x))
            .collect();
        Self {
            du: self.du - 1,
            dv: self.dv,
            c,
        }
    }

    /// The partial derivative in the second parameter.
    #[must_use]
    pub fn deriv_v(&self) -> Self {
        if self.dv == 0 {
            return Self {
                du: self.du,
                dv: 0,
                c: vec![0.0; self.du + 1],
            };
        }
        #[allow(clippy::cast_precision_loss)] // a degree, at most `MAX_DEGREE`
        let k = self.dv as f64;
        // perf: one vector filled in place, no vector per row (row PF6106)
        let mut c = Vec::with_capacity(self.c.len() - (self.du + 1));
        for r in self.rows() {
            c.extend(r.windows(2).map(|w| match *w {
                [x, y] => k * (y - x),
                _ => 0.0,
            }));
        }
        Self {
            du: self.du,
            dv: self.dv - 1,
            c,
        }
    }

    fn transpose(&self) -> Self {
        let mut c = Vec::with_capacity(self.c.len());
        for j in 0..=self.dv {
            c.extend(self.c.iter().skip(j).step_by(self.dv + 1));
        }
        Self {
            du: self.dv,
            dv: self.du,
            c,
        }
    }

    /// `self(v, u)`: swaps the two parameters.
    #[must_use]
    pub fn transpose_uv(&self) -> Self {
        self.transpose()
    }

    /// `self(u, 1 - v)`: reverses the second parameter.
    #[must_use]
    pub fn flip_v(&self) -> Self {
        let mut c = Vec::with_capacity(self.c.len());
        for row in self.rows() {
            c.extend(row.iter().rev().copied());
        }
        Self {
            du: self.du,
            dv: self.dv,
            c,
        }
    }

    /// The linear polynomial `1 - v` on `[0, 1]^2`.
    #[must_use]
    pub fn one_minus_v() -> Self {
        Self {
            du: 0,
            dv: 1,
            c: vec![1.0, 0.0],
        }
    }

    /// The exact quotient `self(u, v) / (1 - v)`, when `dv >= 1` and every `v = 1`
    /// coefficient is `0.0` (so `1 - v` divides the polynomial): each surviving coefficient
    /// is `c[i][j] dv / (dv - j)`. `None` otherwise.
    #[must_use]
    pub fn div_v1(&self) -> Option<Self> {
        if self.dv == 0 {
            return None;
        }
        #[allow(clippy::cast_precision_loss)] // a degree, at most `MAX_DEGREE`
        let dv_f = self.dv as f64;
        let mut c = Vec::with_capacity(self.du.saturating_add(1) * self.dv);
        for row in self.rows() {
            let (&last, head) = row.split_last()?;
            if last != 0.0 {
                return None;
            }
            for (j, &val) in head.iter().enumerate() {
                #[allow(clippy::cast_precision_loss)] // a degree, at most `MAX_DEGREE`
                let denom = (self.dv - j) as f64;
                c.push((val * dv_f) / denom);
            }
        }
        Some(Self {
            du: self.du,
            dv: self.dv - 1,
            c,
        })
    }

    /// The two halves of the polynomial split at `t` of the second parameter, each
    /// reparametrised to `[0, 1]` (de Casteljau).
    #[must_use]
    pub fn split_v(&self, t: f64) -> (Self, Self) {
        let (mut left, mut right) = (self.c.clone(), self.c.clone());
        halve_rows(&mut left, &mut right, self.dv + 1, t);
        (
            Self {
                du: self.du,
                dv: self.dv,
                c: left,
            },
            Self {
                du: self.du,
                dv: self.dv,
                c: right,
            },
        )
    }

    /// The two halves split at `t` of the first parameter, each reparametrised to `[0, 1]`.
    #[must_use]
    pub fn split_u(&self, t: f64) -> (Self, Self) {
        let (mut left, mut right) = (self.c.clone(), self.c.clone());
        halve_columns(&mut left, &mut right, self.dv + 1, t);
        (
            Self {
                du: self.du,
                dv: self.dv,
                c: left,
            },
            Self {
                du: self.du,
                dv: self.dv,
                c: right,
            },
        )
    }

    /// The polynomial on `[u0, u1] x [v0, v1]` (inside the square), reparametrised to
    /// the unit square.
    #[must_use]
    pub fn restrict(&self, u0: f64, u1: f64, v0: f64, v1: f64) -> Self {
        let mut p = self.clone();
        if u0 > 0.0 {
            p = p.split_u(u0).1;
        }
        if u1 < 1.0 {
            p = p.split_u((u1 - u0) / (1.0 - u0)).0;
        }
        if v0 > 0.0 {
            p = p.split_v(v0).1;
        }
        if v1 < 1.0 {
            p = p.split_v((v1 - v0) / (1.0 - v0)).0;
        }
        p
    }

    /// The value at `(u, v)` (de Casteljau).
    #[must_use]
    pub fn eval(&self, u: f64, v: f64) -> f64 {
        let mut scratch = Vec::new();
        let column: Vec<f64> = self.rows().map(|r| eval_1d(r, v, &mut scratch)).collect();
        eval_1d(&column, u, &mut scratch)
    }
}

/// What [`Bernstein2::nonneg`] decides of a polynomial on the square.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Nonneg {
    /// Every coefficient of every piece is at least `-eps`: proved.
    Proved,
    /// A corner coefficient of a piece, a value of the polynomial, is below `-eps`.
    Refuted,
    /// Neither, at the depth given.
    Undecided,
}

impl Bernstein2 {
    /// Whether `self >= -eps` on the whole square: decided from the coefficients of the
    /// pieces got by halving each way (at `u = 1/2`, then each half at `v = 1/2`) up to
    /// `depth` times. A piece whose corner coefficient (a value) is below `-eps` refutes; one
    /// whose least coefficient is at least `-eps` holds; one at the depth with neither leaves
    /// the answer undecided unless another refutes.
    ///
    /// Undecided too where a coefficient or `eps` is not finite: what has overflowed bounds
    /// nothing, and the comparisons above would pass over a NaN.
    #[must_use]
    pub fn nonneg(&self, eps: f64, depth: usize) -> Nonneg {
        // (halving finite coefficients keeps them finite, so the pieces need no such test)
        if !(eps.is_finite() && self.c.iter().all(|x| x.is_finite())) {
            return Nonneg::Undecided;
        }
        nonneg(&self.c, self.dv + 1, eps, depth)
    }

    /// The determinant of a 3 x 3 matrix of polynomials, by its first row:
    /// `sum_j m[0][j] (m[1][j + 1] m[2][j + 2] - m[1][j + 2] m[2][j + 1])`, the columns
    /// taken cyclically, summed from zero in that order.
    ///
    /// # Errors
    ///
    /// Those of [`Self::mul`] and [`Self::add_scaled`].
    pub fn det3(m: [[&Self; 3]; 3]) -> Result<Self> {
        det3(m)
    }

    /// The 3 x 3 minors of the first three rows `rows` of a 4 x 4 matrix of polynomials, minor
    /// `c` without column `c` ([`Self::det3`]): a determinant whose first three rows recur
    /// ([`Self::det4_along`]) takes them once.
    ///
    /// # Errors
    ///
    /// Those of [`Self::det3`].
    pub fn det4_minors(rows: [&[Self; 4]; 3]) -> Result<[Self; 4]> {
        det4_minors(rows)
    }

    /// The determinant of a 4 x 4 matrix of polynomials along its last row `last`, from the
    /// minors of its other rows ([`Self::det4_minors`]):
    /// `sum_c (-1)^(3 + c) last[c] minors[c]`, summed from zero in that order.
    ///
    /// # Errors
    ///
    /// Those of [`Self::mul`] and [`Self::add_scaled`].
    pub fn det4_along(last: [&Self; 4], minors: &[Self; 4]) -> Result<Self> {
        det4_along(last, minors)
    }
}

/// [`Bernstein2::det3`] for either algebra: the same products and sums in the same order.
fn det3<P: Algebra>(m: [[&P; 3]; 3]) -> Result<P> {
    fn at<P>([x, y, z]: [&P; 3], k: usize) -> &P {
        match k % 3 {
            0 => x,
            1 => y,
            _ => z,
        }
    }
    let [r0, r1, r2] = m;
    let mut s = P::constant(0.0);
    for j in 0..3 {
        let minor = at(r1, j + 1)
            .mul(at(r2, j + 2))?
            .add_scaled(&at(r1, j + 2).mul(at(r2, j + 1))?, -1.0)?;
        s = s.add_scaled(&at(r0, j).mul(&minor)?, 1.0)?;
    }
    Ok(s)
}

/// [`Bernstein2::det4_minors`] for either algebra.
fn det4_minors<P: Algebra>(rows: [&[P; 4]; 3]) -> Result<[P; 4]> {
    fn without<P>(r: &[P; 4], c: usize) -> [&P; 3] {
        let [a, b, x, y] = r;
        match c {
            0 => [b, x, y],
            1 => [a, x, y],
            2 => [a, b, y],
            _ => [a, b, x],
        }
    }
    let minor = |c: usize| det3(rows.map(|r| without(r, c)));
    Ok([minor(0)?, minor(1)?, minor(2)?, minor(3)?])
}

/// [`Bernstein2::det4_along`] for either algebra.
fn det4_along<P: Algebra>(last: [&P; 4], minors: &[P; 4]) -> Result<P> {
    let mut s = P::constant(0.0);
    for (c, (x, minor)) in last.into_iter().zip(minors).enumerate() {
        let sign = if c % 2 == 1 { 1.0 } else { -1.0 };
        s = s.add_scaled(&x.mul(minor)?, sign)?;
    }
    Ok(s)
}

impl Algebra for Bernstein2 {
    fn mul(&self, other: &Self) -> Result<Self> {
        Self::mul(self, other)
    }
    fn add_scaled(&self, other: &Self, x: f64) -> Result<Self> {
        Self::add_scaled(self, other, x)
    }
    fn constant(x: f64) -> Self {
        Self::constant(x)
    }
    fn add(&self, other: &Self) -> Result<Self> {
        Self::add(self, other)
    }
    fn sub(&self, other: &Self) -> Result<Self> {
        Self::sub(self, other)
    }
    fn deriv_u(&self) -> Self {
        Self::deriv_u(self)
    }
    fn deriv_v(&self) -> Self {
        Self::deriv_v(self)
    }
    fn scale(&self, x: f64) -> Self {
        Self::scale(self, x)
    }
    fn transpose_uv(&self) -> Self {
        Self::transpose_uv(self)
    }
    fn flip_v(&self) -> Self {
        Self::flip_v(self)
    }
    fn div_v1(&self) -> Option<Self> {
        Self::div_v1(self)
    }
}

/// [`Bernstein2::nonneg`] of the coefficients `c`, the rows `w` long.
fn nonneg(c: &[f64], w: usize, eps: f64, depth: usize) -> Nonneg {
    let last = c.len().saturating_sub(1);
    let corners = [0, w - 1, c.len().saturating_sub(w), last];
    if corners.iter().any(|&i| c.get(i).is_some_and(|&x| x < -eps)) {
        return Nonneg::Refuted;
    }
    // the first least coefficient by `<`
    let least = c.iter().skip(1).fold(
        c.first().copied().unwrap_or(0.0),
        |m, &x| {
            if x < m { x } else { m }
        },
    );
    if least >= -eps {
        return Nonneg::Proved;
    }
    let Some(depth) = depth.checked_sub(1) else {
        return Nonneg::Undecided;
    };
    let (mut low, mut high, mut left) = (c.to_vec(), c.to_vec(), c.to_vec());
    halve_columns(&mut low, &mut high, w, 0.5);
    let mut out = Nonneg::Proved;
    for right in [&mut low, &mut high] {
        halve_rows(&mut left, right, w, 0.5);
        for piece in [&left, &*right] {
            match nonneg(piece, w, eps, depth) {
                Nonneg::Refuted => return Nonneg::Refuted,
                Nonneg::Undecided => out = Nonneg::Undecided,
                Nonneg::Proved => {}
            }
        }
    }
    out
}

/// de Casteljau's halves at `t` of each row of `right`, the rows `w` long: `right` becomes the
/// upper halves, `left` (of the same length, its values not read) the lower ones.
fn halve_rows(left: &mut [f64], right: &mut [f64], w: usize, t: f64) {
    // The levels run in place over a row of `right`: level `k` writes its values over the first
    // `w - k`, so the slot `w - 1 - k` keeps level `k`'s last value, which is the upper half's
    // coefficient there; the lower half takes each level's first. Each value is
    // `(1 - t) a + t b` of the level before.
    let s = 1.0 - t;
    for (low, row) in left.chunks_mut(w).zip(right.chunks_mut(w)) {
        for (k, slot) in low.iter_mut().enumerate() {
            if k > 0 {
                let level = row.get_mut(..w - k + 1).unwrap_or(&mut []);
                for i in 1..level.len() {
                    if let Some([a, b]) = level.get_mut(i - 1..=i) {
                        *a = s * *a + t * *b;
                    }
                }
            }
            *slot = row.first().copied().unwrap_or(0.0);
        }
    }
}

/// [`halve_rows`] of each column of `right`: the same levels run on whole rows, each
/// coefficient by the same arithmetic as along a row.
fn halve_columns(left: &mut [f64], right: &mut [f64], w: usize, t: f64) {
    let s = 1.0 - t;
    let mut len = right.len();
    for (k, low) in left.chunks_mut(w).enumerate() {
        if k > 0 {
            let mut rows = right.get_mut(..len).unwrap_or(&mut []).chunks_mut(w);
            if let Some(mut a) = rows.next() {
                for b in rows {
                    for (x, &y) in a.iter_mut().zip(&*b) {
                        *x = s * *x + t * y;
                    }
                    a = b;
                }
            }
            len -= w;
        }
        for (slot, &x) in low.iter_mut().zip(&*right) {
            *slot = x;
        }
    }
}

/// The value at `t` of the Bernstein coefficients `c` (de Casteljau; 0 for none), reduced
/// in place in `cur` (its contents are replaced; passed in so one buffer serves many
/// calls). Each level replaces `cur[i]` by `(1 - t) cur[i] + t cur[i + 1]`, walking down
/// from the end so each right neighbour is still the previous level's.
fn eval_1d(c: &[f64], t: f64, cur: &mut Vec<f64>) -> f64 {
    cur.clear();
    cur.extend_from_slice(c);
    let mut len = cur.len();
    while len > 1 {
        len -= 1;
        let Some((last, head)) = cur.get_mut(..=len).and_then(<[f64]>::split_last_mut) else {
            break;
        };
        let mut right = *last;
        for x in head.iter_mut().rev() {
            let a = *x;
            *x = (1.0 - t) * a + t * right;
            right = a;
        }
    }
    cur.first().copied().unwrap_or(0.0)
}

/// A vector of three polynomials: a polynomial map of the square into space
/// ([`Bernstein3`]), or the same with error bounds ([`Bounded3`]).
#[derive(Debug, Clone, PartialEq)]
pub struct Poly3<P> {
    /// The first component.
    pub x: P,
    /// The second component.
    pub y: P,
    /// The third component.
    pub z: P,
}

/// A polynomial map of the square into space.
pub type Bernstein3 = Poly3<Bernstein2>;

/// A [`Bernstein3`] with each component's error bound.
pub type Bounded3 = Poly3<Bounded>;

impl<P> Poly3<P> {
    /// The vector of `x`, `y` and `z`.
    pub const fn new(x: P, y: P, z: P) -> Self {
        Self { x, y, z }
    }

    /// Each component mapped by `f`.
    pub fn map<Q>(&self, mut f: impl FnMut(&P) -> Q) -> Poly3<Q> {
        Poly3 {
            x: f(&self.x),
            y: f(&self.y),
            z: f(&self.z),
        }
    }
}

impl<P: Algebra> Poly3<P> {
    /// `self . other`: `x x' + y y'`, then `+ z z'`.
    ///
    /// # Errors
    ///
    /// Those of [`Algebra::mul`] and [`Algebra::add`].
    pub fn dot(&self, other: &Self) -> Result<P> {
        self.x
            .mul(&other.x)?
            .add(&self.y.mul(&other.y)?)?
            .add(&self.z.mul(&other.z)?)
    }

    /// `self x other`.
    ///
    /// # Errors
    ///
    /// Those of [`Algebra::mul`] and [`Algebra::sub`].
    pub fn cross(&self, other: &Self) -> Result<Self> {
        let (a, b) = (self, other);
        Ok(Self {
            x: a.y.mul(&b.z)?.sub(&a.z.mul(&b.y)?)?,
            y: a.z.mul(&b.x)?.sub(&a.x.mul(&b.z)?)?,
            z: a.x.mul(&b.y)?.sub(&a.y.mul(&b.x)?)?,
        })
    }

    /// `self - other`, componentwise.
    ///
    /// # Errors
    ///
    /// Those of [`Algebra::sub`].
    pub fn sub(&self, other: &Self) -> Result<Self> {
        Ok(Self {
            x: self.x.sub(&other.x)?,
            y: self.y.sub(&other.y)?,
            z: self.z.sub(&other.z)?,
        })
    }

    /// Each component times the scalar polynomial `s`.
    ///
    /// # Errors
    ///
    /// Those of [`Algebra::mul`].
    pub fn mul_each(&self, s: &P) -> Result<Self> {
        Ok(Self {
            x: self.x.mul(s)?,
            y: self.y.mul(s)?,
            z: self.z.mul(s)?,
        })
    }

    /// The componentwise first-parameter derivative.
    #[must_use]
    pub fn deriv_u(&self) -> Self {
        self.map(Algebra::deriv_u)
    }

    /// The componentwise second-parameter derivative.
    #[must_use]
    pub fn deriv_v(&self) -> Self {
        self.map(Algebra::deriv_v)
    }

    /// `self + other`, componentwise.
    ///
    /// # Errors
    ///
    /// Those of [`Algebra::add`].
    pub fn add(&self, other: &Self) -> Result<Self> {
        Ok(Self {
            x: self.x.add(&other.x)?,
            y: self.y.add(&other.y)?,
            z: self.z.add(&other.z)?,
        })
    }

    /// `x * self`, componentwise.
    #[must_use]
    pub fn scale(&self, x: f64) -> Self {
        self.map(|p| Algebra::scale(p, x))
    }

    /// The map with its second parameter reversed, `self(u, 1 - v)`, componentwise.
    #[must_use]
    pub fn flip_v(&self) -> Self {
        self.map(Algebra::flip_v)
    }

    /// The map with its parameters swapped, `self(v, u)`, componentwise.
    #[must_use]
    pub fn transpose_uv(&self) -> Self {
        self.map(Algebra::transpose_uv)
    }

    /// `self / (1 - v)` componentwise, when every component vanishes on `v = 1`
    /// ([`Algebra::div_v1`]); `None` otherwise.
    #[must_use]
    pub fn div_v1(&self) -> Option<Self> {
        Some(Self {
            x: self.x.div_v1()?,
            y: self.y.div_v1()?,
            z: self.z.div_v1()?,
        })
    }
}

impl Bernstein3 {
    /// The componentwise restriction ([`Bernstein2::restrict`]).
    #[must_use]
    pub fn restrict(&self, u0: f64, u1: f64, v0: f64, v1: f64) -> Self {
        self.map(|p| p.restrict(u0, u1, v0, v1))
    }

    /// The value at `(u, v)`.
    #[must_use]
    pub fn eval(&self, u: f64, v: f64) -> Vec3 {
        Vec3::new(self.x.eval(u, v), self.y.eval(u, v), self.z.eval(u, v))
    }
}

impl Bounded3 {
    /// The polynomials, without their bounds.
    #[must_use]
    pub fn unbounded(self) -> Bernstein3 {
        Poly3 {
            x: self.x.f,
            y: self.y.f,
            z: self.z.f,
        }
    }

    /// [`Poly3::dot`] with each product wide ([`Bounded::mul_wide`]): the same terms in the
    /// same order, for degrees up to [`MAX_WIDE_DEGREE`].
    ///
    /// # Errors
    ///
    /// Those of [`Bounded::mul_wide`] and [`Bounded::add`].
    pub fn dot_wide(&self, other: &Self) -> Result<Bounded> {
        self.x
            .mul_wide(&other.x)?
            .add(&self.y.mul_wide(&other.y)?)?
            .add(&self.z.mul_wide(&other.z)?)
    }

    /// [`Poly3::cross`] with each product wide ([`Bounded::mul_wide`]): the same terms in
    /// the same order, for degrees up to [`MAX_WIDE_DEGREE`].
    ///
    /// # Errors
    ///
    /// Those of [`Bounded::mul_wide`] and [`Bounded::sub`].
    pub fn cross_wide(&self, other: &Self) -> Result<Self> {
        let (a, b) = (self, other);
        Ok(Self {
            x: a.y.mul_wide(&b.z)?.sub(&a.z.mul_wide(&b.y)?)?,
            y: a.z.mul_wide(&b.x)?.sub(&a.x.mul_wide(&b.z)?)?,
            z: a.x.mul_wide(&b.y)?.sub(&a.y.mul_wide(&b.x)?)?,
        })
    }
}

/// The rounded operations behind one coefficient of a Bernstein product of degrees
/// `(du, dv)` ([`Bernstein2::mul`]), relative to the product of the factors' largest
/// coefficient magnitudes. Each of the at most `(du + 1)(dv + 1)` terms multiplies each
/// factor's coefficient by two binomials and the two together, five products; the binomials
/// come from Pascal's triangle, sums of positive numbers rounded past `2^53`, so one of row
/// `n` is within `gamma(n)`, and the four of a term are of rows adding to `du + dv`. The sum
/// takes a rounding per term, and the quotient two binomials of rows `du` and `dv` and two
/// divisions. By Vandermonde's identity the weights of each sum add to 1, so the terms'
/// magnitudes add to at most the factors' largest magnitudes multiplied. A degree elevation
/// is a product with ones and counts the same.
#[must_use]
pub fn product_rounding(du: usize, dv: usize) -> usize {
    let terms = du.saturating_add(1).saturating_mul(dv.saturating_add(1));
    du.saturating_add(dv)
        .saturating_mul(2)
        .saturating_add(terms)
        .saturating_add(7)
}

/// `x` raised past the rounding of the few operations that computed it from nonnegative
/// terms (at most 8, each within the unit roundoff of its value), so a bound computed in
/// floating point is a bound, and past underflow. Below the normal range a rounding is
/// absolute, at most half the least subnormal, in the operation counted as well as in the
/// bound's own arithmetic; one `f64::MIN_POSITIVE` (2^-1022) covers far more of them than
/// any form takes (2^51 times the least subnormal).
fn rounded_up(x: f64) -> f64 {
    x * (1.0 + gamma(16)) + f64::MIN_POSITIVE
}

/// Which half of `[0, 1]` a [`Bounded::quarter`] keeps in one parameter.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Half {
    /// `[0, 1/2]`.
    Lower,
    /// `[1/2, 1]`.
    Upper,
}

impl Half {
    /// The half's ends.
    #[must_use]
    pub const fn range(self) -> (f64, f64) {
        match self {
            Self::Lower => (0.0, 0.5),
            Self::Upper => (0.5, 1.0),
        }
    }
}

/// A polynomial as floating point computed it, and `err`, a bound of every coefficient's
/// distance from the coefficient the same operations on the exact operands give (a running
/// error bound, Higham 2002, §3.3; underflow aside, as in the standard model).
#[derive(Debug, Clone, PartialEq)]
pub struct Bounded {
    /// The polynomial as computed.
    pub f: Bernstein2,
    /// The bound of its coefficients' distance from the exact ones.
    pub err: f64,
}

impl Bounded {
    /// `f`, exact.
    #[must_use]
    pub const fn exact(f: Bernstein2) -> Self {
        Self { f, err: 0.0 }
    }

    /// [`Bernstein2::det3`] with its rounding counted: the same products and sums, so `f`
    /// is the same polynomial bit for bit.
    ///
    /// # Errors
    ///
    /// Those of [`Self::mul`] and [`Self::add_scaled`].
    pub fn det3(m: [[&Self; 3]; 3]) -> Result<Self> {
        det3(m)
    }

    /// [`Bernstein2::det4_minors`] with its rounding counted.
    ///
    /// # Errors
    ///
    /// Those of [`Self::det3`].
    pub fn det4_minors(rows: [&[Self; 4]; 3]) -> Result<[Self; 4]> {
        det4_minors(rows)
    }

    /// [`Bernstein2::det4_along`] with its rounding counted.
    ///
    /// # Errors
    ///
    /// Those of [`Self::mul`] and [`Self::add_scaled`].
    pub fn det4_along(last: [&Self; 4], minors: &[Self; 4]) -> Result<Self> {
        det4_along(last, minors)
    }

    /// [`Bernstein2::nonneg`] of `f` at a slack of at least its own rounding: `eps`, raised
    /// to `err` plus the rounding of the halvings, so a refutation is of the exact
    /// polynomial and not of the arithmetic. Each halving is a [`Self::quarter`], within
    /// `gamma(du + dv)` of the largest magnitude (which halving does not raise), and
    /// `depth` of them add to at most `gamma(depth (du + dv))` of it.
    ///
    /// Undecided where `f`, `err` or `eps` is not finite ([`Self::is_finite`]).
    #[must_use]
    pub fn nonneg(&self, eps: f64, depth: usize) -> Nonneg {
        // before the two maxima below, which pass over a NaN
        if !(eps.is_finite() && self.is_finite()) {
            return Nonneg::Undecided;
        }
        let (du, dv) = self.f.degrees();
        let halvings = gamma(depth.saturating_mul(du.saturating_add(dv)));
        let rounding = rounded_up(self.err + halvings * self.f.max_abs_coefficient());
        self.f.nonneg(eps.max(rounding), depth)
    }

    /// Whether every coefficient and the bound are finite. An overflow leaves an infinite
    /// or NaN coefficient, which the coefficients' extremes pass over, so a form that is
    /// not finite bounds nothing.
    #[must_use]
    pub fn is_finite(&self) -> bool {
        self.err.is_finite() && self.f.coefficients().iter().all(|x| x.is_finite())
    }

    /// The product: the operands' errors carried (`|a| e_b + e_a |b| + e_a e_b`) and the
    /// product's own rounding ([`product_rounding`]).
    ///
    /// # Errors
    ///
    /// Those of [`Bernstein2::mul`].
    pub fn mul(&self, other: &Self) -> Result<Self> {
        Ok(self.mul_bounded(other, self.f.mul(&other.f)?))
    }

    /// [`Self::mul`] up to [`MAX_WIDE_DEGREE`] ([`Bernstein2::mul_wide`]), its rounding
    /// counted the same way.
    ///
    /// # Errors
    ///
    /// Those of [`Bernstein2::mul_wide`].
    pub fn mul_wide(&self, other: &Self) -> Result<Self> {
        Ok(self.mul_bounded(other, self.f.mul_wide(&other.f)?))
    }

    /// The product `f` of `self` and `other` with its error bound.
    fn mul_bounded(&self, other: &Self, f: Bernstein2) -> Self {
        let (ma, mb) = (self.f.max_abs_coefficient(), other.f.max_abs_coefficient());
        let (du, dv) = f.degrees();
        let carried = ma * other.err + self.err * mb + self.err * other.err;
        // `ma * mb` first: `gamma * ma` alone can underflow before the larger factor
        let err = rounded_up(carried + gamma(product_rounding(du, dv)) * (ma * mb));
        Self { f, err }
    }

    /// `self + x * other` ([`Bernstein2::add_scaled`]): both raised to the larger degrees
    /// (a product with ones each), then two roundings per coefficient.
    ///
    /// # Errors
    ///
    /// Those of [`Bernstein2::add_scaled`].
    pub fn add_scaled(&self, other: &Self, x: f64) -> Result<Self> {
        let f = self.f.add_scaled(&other.f, x)?;
        let (du, dv) = f.degrees();
        let size = self.f.max_abs_coefficient() + x.abs() * other.f.max_abs_coefficient();
        let ops = product_rounding(du, dv).saturating_add(2);
        let err = rounded_up(self.err + x.abs() * other.err + gamma(ops) * size);
        Ok(Self { f, err })
    }

    /// [`Self::add_scaled`] taking `self`: the same coefficients and error bit for bit, written
    /// over `self`'s where the degrees agree (row SD157: a sum of products, such as a NURBS
    /// inversion's squared distance, made a new form per term).
    ///
    /// # Errors
    ///
    /// Those of [`Bernstein2::add_scaled`].
    pub fn plus_scaled(mut self, other: &Self, x: f64) -> Result<Self> {
        if self.f.degrees() != other.f.degrees() {
            return self.add_scaled(other, x);
        }
        let (du, dv) = self.f.degrees();
        let size = self.f.max_abs_coefficient() + x.abs() * other.f.max_abs_coefficient();
        let ops = product_rounding(du, dv).saturating_add(2);
        let err = rounded_up(self.err + x.abs() * other.err + gamma(ops) * size);
        for (p, q) in self.f.c.iter_mut().zip(&other.f.c) {
            *p += x * q;
        }
        self.err = err;
        Ok(self)
    }

    /// `self - other`.
    ///
    /// # Errors
    ///
    /// Those of [`Bernstein2::add_scaled`].
    pub fn sub(&self, other: &Self) -> Result<Self> {
        self.add_scaled(other, -1.0)
    }

    /// `self + other`.
    ///
    /// # Errors
    ///
    /// Those of [`Bernstein2::add_scaled`].
    pub fn add(&self, other: &Self) -> Result<Self> {
        self.add_scaled(other, 1.0)
    }

    /// `x * self`: one rounding.
    #[must_use]
    pub fn scale(&self, x: f64) -> Self {
        let f = self.f.scale(x);
        let err = rounded_up(x.abs() * self.err + gamma(1) * f.max_abs_coefficient());
        Self { f, err }
    }

    /// The first-parameter derivative: each coefficient `n (c_(i+1) - c_i)`, two roundings
    /// of its own value, and twice `n` times the carried error.
    #[must_use]
    pub fn deriv_u(&self) -> Self {
        let f = self.f.deriv_u();
        #[allow(clippy::cast_precision_loss)] // a degree, at most `MAX_DEGREE`
        let n = self.f.degrees().0 as f64;
        let err = rounded_up(2.0 * n * self.err + gamma(2) * f.max_abs_coefficient());
        Self { f, err }
    }

    /// The second-parameter derivative, as [`Self::deriv_u`].
    #[must_use]
    pub fn deriv_v(&self) -> Self {
        let f = self.f.deriv_v();
        #[allow(clippy::cast_precision_loss)] // a degree, at most `MAX_DEGREE`
        let n = self.f.degrees().1 as f64;
        let err = rounded_up(2.0 * n * self.err + gamma(2) * f.max_abs_coefficient());
        Self { f, err }
    }

    /// Both halves in the first parameter, lower then upper, from one de Casteljau
    /// split. As for [`Self::quarter`], each of the `du` levels carries the input
    /// error unchanged and adds one rounding. No level is taken in the second parameter.
    #[must_use]
    pub fn halves_u(&self) -> [Self; 2] {
        let (lo, hi) = self.f.split_u(0.5);
        let err = self.halving_error(self.f.degrees().0);
        [Self { f: lo, err }, Self { f: hi, err }]
    }

    fn halving_error(&self, levels: usize) -> f64 {
        rounded_up(self.err + gamma(levels) * self.f.max_abs_coefficient())
    }

    /// One quarter of the square, the half `u` of the first parameter by the half `v` of
    /// the second ([`Bernstein2::restrict`]): one de Casteljau split at 1/2 in each
    /// parameter, `du + dv` levels that each halve exactly and add with one rounding,
    /// convex combinations that carry the error unchanged.
    #[must_use]
    pub fn quarter(&self, u: Half, v: Half) -> Self {
        let ((u0, u1), (v0, v1)) = (u.range(), v.range());
        let f = self.f.restrict(u0, u1, v0, v1);
        let (du, dv) = f.degrees();
        let err = self.halving_error(du + dv);
        Self { f, err }
    }

    /// `self(v, u)` with the same error bound.
    #[must_use]
    pub fn transpose_uv(&self) -> Self {
        Self {
            f: self.f.transpose_uv(),
            err: self.err,
        }
    }

    /// `self(u, 1 - v)` with the same error bound.
    #[must_use]
    pub fn flip_v(&self) -> Self {
        Self {
            f: self.f.flip_v(),
            err: self.err,
        }
    }

    /// The exact quotient `self / (1 - v)` where the exact polynomial vanishes identically
    /// on `v = 1` ([`Bernstein2::div_v1`]). Each surviving coefficient is multiplied by
    /// `dv / (dv - j) <= dv`, so the carried error grows by at most `dv`, plus two roundings
    /// of the quotient.
    #[must_use]
    pub fn div_v1(&self) -> Option<Self> {
        let f = self.f.div_v1()?;
        #[allow(clippy::cast_precision_loss)] // a degree, at most `MAX_DEGREE`
        let dv = self.f.degrees().1 as f64;
        let err = rounded_up(dv * self.err + gamma(2) * f.max_abs_coefficient());
        Some(Self { f, err })
    }
}

impl Algebra for Bounded {
    fn mul(&self, other: &Self) -> Result<Self> {
        Self::mul(self, other)
    }
    fn add_scaled(&self, other: &Self, x: f64) -> Result<Self> {
        Self::add_scaled(self, other, x)
    }
    fn constant(x: f64) -> Self {
        Self::exact(Bernstein2::constant(x))
    }
    fn add(&self, other: &Self) -> Result<Self> {
        Self::add(self, other)
    }
    fn sub(&self, other: &Self) -> Result<Self> {
        Self::sub(self, other)
    }
    fn deriv_u(&self) -> Self {
        Self::deriv_u(self)
    }
    fn deriv_v(&self) -> Self {
        Self::deriv_v(self)
    }
    fn scale(&self, x: f64) -> Self {
        Self::scale(self, x)
    }
    fn transpose_uv(&self) -> Self {
        Self::transpose_uv(self)
    }
    fn flip_v(&self) -> Self {
        Self::flip_v(self)
    }
    fn div_v1(&self) -> Option<Self> {
        Self::div_v1(self)
    }
}

/// How far [`bernstein_roots`] searches: the deepest halving, and the most halvings in all.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct RootLimits {
    /// The most times a piece is halved.
    pub depth: u32,
    /// The most halvings in all.
    pub subdivisions: usize,
}

impl RootLimits {
    /// Solidcore's limits for a rail crossing (`query::tangent_edge`'s `MAX_DEPTH` and
    /// `MAX_SUBDIVISIONS`).
    pub const DEFAULT: Self = Self {
        depth: 48,
        subdivisions: 4096,
    };
}

impl Default for RootLimits {
    fn default() -> Self {
        Self::DEFAULT
    }
}

/// The roots [`bernstein_roots`] found.
#[derive(Debug, Clone, PartialEq)]
pub struct Roots {
    /// The roots, each once, in increasing order from `lo` toward `hi`. Where `isolated` is
    /// false, the ends of each piece left undecided stand for the roots it holds.
    pub places: Vec<f64>,
    /// False where the limits ran out on a piece and left it in [`Self::undecided`]: it can
    /// hold a root of even multiplicity, or roots closer than the depth resolves. True does
    /// not prove that [`Self::places`] is right: rounding can hide two very close roots, and
    /// coefficients that are not finite, or whose sums overflow, can give wrong places. Where
    /// every coefficient is zero, the two ends are the only places.
    pub isolated: bool,
    /// The pieces left undecided, in increasing order: the two ends of each are in
    /// [`Self::places`], and stand for one group of roots together.
    pub undecided: Vec<[f64; 2]>,
}

/// The roots in `[lo, hi]` of the polynomial with Bernstein coefficients `c` there: none
/// where the coefficients keep one sign, exactly one where they change sign once (refined
/// by safeguarded Newton, certified by a sign change and bisected to rounding), the end
/// where an end coefficient is zero, otherwise those of each half, within `limits`.
///
/// A root is reported once, in increasing order. The pin's recursion reports each piece's zero
/// ends, so a root on a split point (0.5 of a polynomial with a root there, whose rounded
/// coefficients keep it exact) was reported by both halves and again by each level of halving
/// that ends there, ahead of the roots of the piece it ends: Wilkinson 5 gave 5 places for
/// its 5 roots and Chebyshev 5 gave 8 for 5 (the pin's `DUPLICATES` of research T6). Here the
/// ends of the whole interval are reported by this call and a split point by the piece split,
/// between its halves' roots, so no place repeats, and the cause is fixed where it arose, not
/// removed afterwards. This changes results against the pin on those inputs (a difftest pin
/// defect, checked against the polynomial's exact zeros); the work is the same halvings with
/// fewer comparisons. Where the limits run out, a piece's undecided ends stand for its roots
/// and a place shared by two such pieces is reported once.
#[must_use]
pub fn bernstein_roots(c: &[f64], lo: f64, hi: f64, limits: RootLimits) -> Roots {
    let mut found = Roots {
        places: Vec::new(),
        isolated: true,
        undecided: Vec::new(),
    };
    let mut work = limits.subdivisions;
    if c.first() == Some(&0.0) {
        push_new(&mut found.places, lo);
    }
    roots_in(c, [lo, hi], limits.depth, &mut work, &mut found);
    if c.last() == Some(&0.0) {
        push_new(&mut found.places, hi);
    }
    found.isolated = found.undecided.is_empty();
    found
}

/// Appends `x` unless it is the place just appended: the places are in increasing order, so a
/// repeat is always the last one, and a place is reported once (two undecided pieces share
/// the end between them).
fn push_new(out: &mut Vec<f64>, x: f64) {
    if out.last() != Some(&x) {
        out.push(x);
    }
}

/// [`bernstein_roots`] on one piece `[lo, hi]`, `work` the halvings left, the roots appended
/// to `out`. A root at an end of the piece is not reported here: an end of the whole
/// interval is the caller's, and a split point is reported once, by the piece that was
/// split, between its halves' roots.
fn roots_in(c: &[f64], [lo, hi]: [f64; 2], depth: u32, work: &mut usize, out: &mut Roots) {
    let (Some(&first), Some(&last)) = (c.first(), c.last()) else {
        return;
    };
    let signs: Vec<bool> = c.iter().filter(|x| **x != 0.0).map(|x| *x > 0.0).collect();
    let changes = signs
        .windows(2)
        .filter(|w| matches!(w, [x, y] if x != y))
        .count();
    if changes == 0 {
        return;
    }
    if changes == 1 && first != 0.0 && last != 0.0 {
        push_new(&mut out.places, lo + (hi - lo) * simple_root(c, first));
        return;
    }
    if depth == 0 || *work == 0 {
        push_new(&mut out.places, lo);
        push_new(&mut out.places, hi);
        out.undecided.push([lo, hi]);
        return;
    }
    *work -= 1;
    let mid = 0.5 * (lo + hi);
    let (l, r) = bernstein_halves(c);
    roots_in(&l, [lo, mid], depth - 1, work, out);
    if l.last() == Some(&0.0) {
        push_new(&mut out.places, mid);
    }
    roots_in(&r, [mid, hi], depth - 1, work, out);
}

/// The most steps [`newton_root`] takes before it gives the root up to bisection.
const NEWTON_STEPS: usize = 64;

/// How many units in the last place on each side of the refined root the certificate
/// looks for the sign change.
const CERTIFICATE_ULPS: usize = 4;

/// The one root in `[0, 1]` of the coefficients `c`, which change sign once and whose ends
/// `first` and the last are not zero: a safeguarded Newton refinement ([`newton_root`]),
/// certified by de Casteljau's signs a few units in the last place either side of it
/// ([`CERTIFICATE_ULPS`]) and bisected between those two to rounding. Where the refinement
/// gives up or the certificate fails, bisection from the whole of `[0, 1]`. Either way the
/// place returned lies between two adjacent values at which [`eval_1d`] has the sign of
/// `first` and not.
fn simple_root(c: &[f64], first: f64) -> f64 {
    let mut scratch = Vec::with_capacity(c.len());
    simple_root_by(c, first, |t| eval_1d(c, t, &mut scratch))
}

/// [`simple_root`], with the value of `c` at a place given by `value`, which it asks at most
/// `2 + PIN_HALVINGS + 62` times.
fn simple_root_by(c: &[f64], first: f64, mut value: impl FnMut(f64) -> f64) -> f64 {
    let mut side = |t: f64| (value(t) > 0.0) == (first > 0.0);
    if let Some(x) = newton_root(c, first) {
        let (mut a, mut b) = (x, x);
        for _ in 0..CERTIFICATE_ULPS {
            a = a.next_down().max(0.0);
            b = b.next_up().min(1.0);
        }
        if side(a) && !side(b) {
            return bisect(c, a, b, side);
        }
    }
    bisect(c, 0.0, 1.0, side)
}

/// The halvings by value [`bisect`] takes first, all the pin takes.
const PIN_HALVINGS: usize = 64;

/// Bisection of `[a, b]` in `[0, 1]`, at whose ends `side` (whether `c` has the sign of its
/// first coefficient there) is true and false, to rounding, however near 0 the root is: the
/// midpoint of the last bracket, two neighbouring numbers.
fn bisect(c: &[f64], mut a: f64, mut b: f64, mut side: impl FnMut(f64) -> bool) -> f64 {
    for _ in 0..PIN_HALVINGS {
        let m = 0.5 * (a + b);
        if !(m > a && m < b) {
            break;
        }
        if side(m) {
            a = m;
        } else {
            b = m;
        }
    }
    // Coefficients that are not finite have no root to come nearer to.
    if c.iter().all(|x| x.is_finite()) {
        // Numbers from 0 up are ordered as their bit patterns are, so the middle pattern halves how
        // many numbers are left, where the middle value takes a halving for each power of two on
        // the way to 0. `[0, 1]` holds fewer than 2^62: at most 62 halvings.
        let (mut low, mut high) = (a.to_bits(), b.to_bits());
        while high.saturating_sub(low) > 1 {
            let middle = low + (high - low) / 2;
            if side(f64::from_bits(middle)) {
                low = middle;
            } else {
                high = middle;
            }
        }
        (a, b) = (f64::from_bits(low), f64::from_bits(high));
    }
    0.5 * (a + b)
}

/// The root of `c` (as [`simple_root`] takes it) by Newton's method kept inside a bracket
/// (Press et al., *Numerical Recipes*, `rtsafe`): a step that leaves the bracket, or that
/// does not shrink to half the one before, is a bisection instead. It starts where the
/// control polygon crosses zero and evaluates in O(n) ([`value_and_slope`]). `None` where
/// a coefficient is not finite, the degree is past the binomial table, or the steps run
/// out; the caller then bisects.
fn newton_root(c: &[f64], first: f64) -> Option<f64> {
    if c.len() > 2 * MAX_DEGREE + 1 || !c.iter().all(|x| x.is_finite()) {
        return None;
    }
    // perf: the two rows are read once, not at every step.
    let n = c.len().checked_sub(1)?;
    let rows = [binomials(n), binomials(n.checked_sub(1)?)];
    let side = |v: f64| (v > 0.0) == (first > 0.0);
    let (mut a, mut b) = (0.0_f64, 1.0_f64);
    let mut x = polygon_crossing(c, first).unwrap_or(0.5);
    let mut step_before = 1.0_f64;
    for _ in 0..NEWTON_STEPS {
        let (v, d) = value_and_slope(c, rows, x);
        if v == 0.0 {
            return Some(x);
        }
        if side(v) {
            a = x;
        } else {
            b = x;
        }
        let step = v / d;
        let newton = x - step;
        let next = if newton > a && newton < b && 2.0 * step.abs() <= step_before.abs() {
            newton
        } else {
            0.5 * (a + b)
        };
        if !(next > a && next < b) {
            // `a` and `b` are adjacent
            return Some(x);
        }
        step_before = next - x;
        if step_before.abs() <= 2.0 * (next.next_up() - next) {
            return Some(next);
        }
        x = next;
    }
    None
}

/// Where the control polygon of `c` first leaves the sign of `first`: between the last
/// coefficient of that sign and the next, `(i + c_i / (c_i - c_(i+1))) / n`, if inside
/// `(0, 1)`.
fn polygon_crossing(c: &[f64], first: f64) -> Option<f64> {
    let n = (c.len() - 1) as f64;
    let side = |v: f64| (v > 0.0) == (first > 0.0);
    let (i, w) = c
        .windows(2)
        .enumerate()
        .find(|(_, w)| matches!(**w, [p, q] if side(p) && !side(q)))?;
    let [p, q] = *w else {
        return None;
    };
    let t = (i as f64 + p / (p - q)) / n;
    (t > 0.0 && t < 1.0).then_some(t)
}

/// The value and the derivative at `t` in `[0, 1]` of the Bernstein coefficients `c` (at
/// least two), `rows` the binomials of its degree `n` and of `n - 1`, in O(n): Horner's rule on the scaled
/// basis, `v_k = v_(k-1) (1 - t) + C(n, k) t^k c_k`, which sums `C(n, k) t^k (1 - t)^(n-k)
/// c_k` without a division (Schumaker and Volk 1986, CAGD 3(2)); the derivative the same
/// over `n (c_(k+1) - c_k)` at degree `n - 1`. Every term is a product of non-negative
/// factors and a coefficient, so the rounding is of de Casteljau's order.
fn value_and_slope(c: &[f64], [row, row_d]: [&[f64]; 2], t: f64) -> (f64, f64) {
    let n = c.len() - 1;
    let s = 1.0 - t;
    let mut v = c.first().copied().unwrap_or(0.0);
    let mut d = 0.0;
    let mut tk = 1.0;
    for (k, ((w, &cn), &cd)) in c.windows(2).zip(row.iter().skip(1)).zip(row_d).enumerate() {
        let [p, q] = *w else {
            break;
        };
        // `tk` is t^k here: the derivative's term k, then the value's term k + 1
        d = if k == 0 {
            q - p
        } else {
            d * s + cd * tk * (q - p)
        };
        tk *= t;
        v = v * s + cn * tk * q;
    }
    (v, n as f64 * d)
}

/// The Bernstein coefficients of the polynomial `c` on `[0, 1/2]` and `[1/2, 1]`.
fn bernstein_halves(c: &[f64]) -> (Vec<f64>, Vec<f64>) {
    let mut left = Vec::new();
    let mut right = Vec::new();
    let mut b = c.to_vec();
    while let (Some(&f), Some(&l)) = (b.first(), b.last()) {
        left.push(f);
        right.push(l);
        b = b
            .windows(2)
            .map(|w| if let [x, y] = w { 0.5 * (x + y) } else { 0.0 })
            .collect();
    }
    right.reverse();
    (left, right)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A root far below the pin's 64 halvings is found to its own digits in at most 128 values of
    /// the polynomial. One coefficient of -1e-300 and `n` of 1: the root is
    /// `1 - (1 + 1e-300)^(-1/n)`, which is `1e-300 / n` to a part in 1e300.
    #[test]
    fn a_root_very_near_the_start_takes_a_bounded_number_of_values() {
        for degree in [64_u32, 128] {
            for sign in [1.0, -1.0] {
                let mut c = vec![sign; degree as usize + 1];
                if let Some(first) = c.first_mut() {
                    *first = -1e-300 * sign;
                }
                let mut asked = 0;
                let mut scratch = Vec::new();
                let place = simple_root_by(&c, -sign, |t| {
                    asked += 1;
                    eval_1d(&c, t, &mut scratch)
                });
                assert!(asked <= 128, "degree {degree}, sign {sign}: {asked} values");
                let root = 1e-300 / f64::from(degree);
                assert!(
                    (place - root).abs() <= 1e-14 * root,
                    "degree {degree}, sign {sign}: {place:e} for {root:e}"
                );
                let none = RootLimits {
                    depth: 0,
                    subdivisions: 0,
                };
                let found = bernstein_roots(&c, 0.0, 1.0, none);
                assert!(found.isolated, "degree {degree}, sign {sign}");
                assert_eq!(found.places, [place], "degree {degree}, sign {sign}");
            }
        }
    }
}
