// Written for solidcorex. Apache-2.0.
// Ported from solidcore `solidcore/crates/solidcore-kernel/src/geom/form_fill/regularity.rs`
// (pin 08ddd4cd09), which has no upstream.
// Changes: the pin's ray-proof interval is `Ivl` with its one-ulp operations (the same
// widening; a product by an exact 1 is also kept exact); its fixed `&mut usize` work limit is
// a `Budget` of the same size, running out as `FormsError::Exhausted`; its size and
// allocation caps are `FormsError::TooLarge`. The exact corner cross product is an
// `scx_num::expansion::Expansion`, whose exponent is unbounded, so a corner whose product
// underflows or overflows a double is still decided exactly (the pin refuses it) and its
// enclosure is the two doubles about the exact value. The public entry takes a
// `NurbsSurface<3>`; the pin's homogeneous form is [`certify_net`] inside the crate.
//! Conservative regularity proof for a positive rational tensor cap.
//!
//! Bernstein convex hulls enclose the reduced rational normal everywhere.
//! Exact input knot restrictions use outward interval insertion (the private `tiles`).
//! A work limit or uncertain sign refuses the chart; samples never establish acceptance.
//!
//! An exactly zero normal is permitted only at an original chart corner. Every
//! open piece is proved, including pieces inside a vertex's positional tolerance.
//! A rounded boundary that reverses its planar corner normal can have another
//! boundary crossing nearby; distance from a vertex cannot certify regularity.

mod tiles;

use scx_num::budget::Budget;
use scx_num::expansion::Expansion;
use scx_num::interval::Ivl;
use scx_num::vector3d::Vec3;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

use self::tiles::{Axis, Control, Grid, MAX_CONTROLS};
use crate::error::{FormsError, Result, invalid};

const OP: &str = "fill::regularity";
/// The proof's work limit (the pin's `MAX_WORK`).
const MAX_WORK: u64 = 20_000_000;
/// The most halvings of an ordinary piece (the pin's `MAX_DEPTH`).
const MAX_DEPTH: usize = 24;
/// A regular but microscopic corner normal may need this many halvings before its
/// coefficient bounds separate from zero. No piece is omitted at this depth (the pin's
/// `MAX_CORNER_DEPTH`).
const MAX_CORNER_DEPTH: usize = 96;
/// Halvings left to a piece cut off such a corner piece beyond [`MAX_DEPTH`] (the pin's
/// `BESIDE_CORNER_SPLITS`).
const BESIDE_CORNER_SPLITS: usize = 6;
/// On fully inserted clamped axes `nu = p spans_u + 1` and `nv = q spans_v + 1`. Three
/// reduced-normal components hold `3 (3p) (3q)` coefficients per tile, so their total is
/// strictly below 27 times the already bounded native grid (the pin's
/// `MAX_RETAINED_NORMAL_COEFFICIENTS`).
const MAX_RETAINED_NORMAL_COEFFICIENTS: usize = 27 * MAX_CONTROLS;
/// The most coefficients of one polynomial (the pin's `MAX_COEFFICIENTS`).
const MAX_COEFFICIENTS: usize = 10_000;
/// The highest degree of one polynomial (the pin's `MAX_DEGREE`).
const MAX_DEGREE: usize = 96;

fn bad(why: &'static str) -> FormsError {
    invalid(OP, why)
}

const fn too_large() -> FormsError {
    FormsError::TooLarge { op: OP }
}

/// Charges `cost` units of work.
fn charge(budget: &mut Budget, cost: usize) -> Result<()> {
    budget
        .charge(u64::try_from(cost).unwrap_or(u64::MAX))
        .map_err(FormsError::Exhausted)
}

/// An empty vector with room for `count`, or [`FormsError::TooLarge`].
fn reserved<T>(count: usize) -> Result<Vec<T>> {
    let mut output = Vec::new();
    output.try_reserve_exact(count).map_err(|_| too_large())?;
    Ok(output)
}

/// `count` copies of `value`, at most [`MAX_COEFFICIENTS`].
fn filled<T: Clone>(count: usize, value: T) -> Result<Vec<T>> {
    if count > MAX_COEFFICIENTS {
        return Err(too_large());
    }
    let mut output = reserved(count)?;
    output.resize(count, value);
    Ok(output)
}

/// The point interval `[x, x]`.
fn at(x: f64) -> Ivl {
    Ivl::from(x)
}

/// `x` times `factor`, rounded outward; exact for `1` and `-1`.
fn scale(x: Ivl, factor: f64) -> Ivl {
    if factor == -1.0 {
        Ivl::new(-x.hi, -x.lo)
    } else {
        x.mul_ulp(at(factor))
    }
}

/// The middle of an interval, without overflow for finite ends (a candidate only).
fn centre(x: Ivl) -> f64 {
    x.lo * 0.5 + x.hi * 0.5
}

/// A bivariate Bernstein polynomial of interval coefficients, `u` varying fastest.
#[derive(Clone)]
struct Poly {
    degree: [usize; 2],
    values: Vec<Ivl>,
}

impl Poly {
    fn new(degree: [usize; 2], values: Vec<Ivl>) -> Result<Self> {
        let [p, q] = degree;
        if p > MAX_DEGREE
            || q > MAX_DEGREE
            || (p + 1).checked_mul(q + 1) != Some(values.len())
            || values.len() > MAX_COEFFICIENTS
            || values.iter().any(|x| !x.is_finite())
        {
            return Err(bad("invalid bounded regularity polynomial"));
        }
        Ok(Self { degree, values })
    }

    fn at(&self, u: usize, v: usize) -> Result<Ivl> {
        let [p, q] = self.degree;
        if u > p || v > q {
            return Err(bad("regularity polynomial index"));
        }
        self.values
            .get(u + (p + 1) * v)
            .copied()
            .ok_or_else(|| bad("regularity polynomial index"))
    }

    fn derivative(&self, axis: usize, budget: &mut Budget) -> Result<Self> {
        let mut degree = self.degree;
        let slot = degree
            .get_mut(axis)
            .ok_or_else(|| bad("regularity derivative axis"))?;
        let n = *slot;
        if n == 0 {
            return Self::new([0, 0], vec![at(0.0)]);
        }
        *slot -= 1;
        let [p, q] = degree;
        let mut values = filled((p + 1) * (q + 1), at(0.0))?;
        charge(budget, values.len())?;
        for (k, out) in values.iter_mut().enumerate() {
            let (u, v) = (k % (p + 1), k / (p + 1));
            let (next_u, next_v) = (u + usize::from(axis == 0), v + usize::from(axis == 1));
            *out = scale(self.at(next_u, next_v)?.sub_ulp(self.at(u, v)?), n as f64);
        }
        Self::new(degree, values)
    }

    fn subtract(&self, other: &Self, budget: &mut Budget) -> Result<Self> {
        if self.degree != other.degree {
            return Err(bad("incompatible regularity polynomial degrees"));
        }
        charge(budget, self.values.len())?;
        Self::new(
            self.degree,
            self.values
                .iter()
                .zip(&other.values)
                .map(|(&a, &b)| a.sub_ulp(b))
                .collect(),
        )
    }

    fn product(&self, other: &Self, budget: &mut Budget) -> Result<Self> {
        let [p, q] = self.degree;
        let [r, s] = other.degree;
        let degree = [p + r, q + s];
        if degree.iter().any(|&d| d > MAX_DEGREE) {
            return Err(too_large());
        }
        charge(
            budget,
            self.values
                .len()
                .checked_mul(other.values.len())
                .ok_or_else(too_large)?,
        )?;
        let weights_u = product_weights(p, r)?;
        let weights_v = product_weights(q, s)?;
        let mut values = filled((degree[0] + 1) * (degree[1] + 1), at(0.0))?;
        for (a, &x) in self.values.iter().enumerate() {
            let (i, j) = (a % (p + 1), a / (p + 1));
            for (b, &y) in other.values.iter().enumerate() {
                let (k, l) = (b % (r + 1), b / (r + 1));
                let wu = *weights_u
                    .get(i * (r + 1) + k)
                    .ok_or_else(|| bad("regularity product weight"))?;
                let wv = *weights_v
                    .get(j * (s + 1) + l)
                    .ok_or_else(|| bad("regularity product weight"))?;
                let out = values
                    .get_mut(i + k + (degree[0] + 1) * (j + l))
                    .ok_or_else(|| bad("regularity product index"))?;
                *out = out.add_ulp(x.mul_ulp(y).mul_ulp(wu).mul_ulp(wv));
            }
        }
        Self::new(degree, values)
    }

    /// The edge `axis = 0` (`high` false) or `axis = 1` of the other parameter, as a
    /// polynomial along the other one.
    fn boundary(&self, axis: usize, high: bool) -> Result<Self> {
        let n = *self
            .degree
            .get(axis)
            .ok_or_else(|| bad("regularity boundary axis"))?;
        let count = *self
            .degree
            .get(usize::from(axis == 0))
            .ok_or_else(|| bad("regularity boundary axis"))?;
        let end = if high { n } else { 0 };
        let mut values = filled(count + 1, at(0.0))?;
        for (k, out) in values.iter_mut().enumerate() {
            *out = if axis == 0 {
                self.at(end, k)?
            } else {
                self.at(k, end)?
            };
        }
        Self::new([count, 0], values)
    }

    /// De Casteljau's halving along `axis`.
    fn halve(&self, axis: usize, budget: &mut Budget) -> Result<[Self; 2]> {
        let [p, q] = self.degree;
        let (n, rows) = match axis {
            0 => (p, q + 1),
            1 => (q, p + 1),
            _ => return Err(bad("regularity subdivision axis")),
        };
        charge(budget, rows * (n + 1) * (n + 1))?;
        let mut left = filled(self.values.len(), at(0.0))?;
        let mut right = filled(self.values.len(), at(0.0))?;
        let row_error = || bad("regularity subdivision row");
        let index_error = || bad("regularity subdivision index");
        for row in 0..rows {
            let index = |k| {
                if axis == 0 {
                    k + (p + 1) * row
                } else {
                    row + (p + 1) * k
                }
            };
            let mut line = filled(n + 1, at(0.0))?;
            for (k, out) in line.iter_mut().enumerate() {
                *out = *self.values.get(index(k)).ok_or_else(index_error)?;
            }
            for level in 0..=n {
                *left.get_mut(index(level)).ok_or_else(index_error)? =
                    *line.first().ok_or_else(row_error)?;
                *right.get_mut(index(n - level)).ok_or_else(index_error)? =
                    *line.get(n - level).ok_or_else(row_error)?;
                for k in 0..n - level {
                    let a = *line.get(k).ok_or_else(row_error)?;
                    let b = *line.get(k + 1).ok_or_else(row_error)?;
                    *line.get_mut(k).ok_or_else(row_error)? = scale(a, 0.5).add_ulp(scale(b, 0.5));
                }
            }
        }
        Ok([
            Self::new(self.degree, left)?,
            Self::new(self.degree, right)?,
        ])
    }

    /// An enclosure of the value at the centre of the unit square.
    fn middle(&self, budget: &mut Budget) -> Result<Ivl> {
        let [half, _] = self.halve(0, budget)?;
        let edge = half.boundary(0, true)?;
        let [half, _] = edge.halve(0, budget)?;
        half.at(half.degree[0], 0)
    }
}

/// The binomial coefficients `C(n, 0) … C(n, n)` as intervals.
fn binomials(n: usize) -> Result<Vec<Ivl>> {
    let error = || bad("regularity binomial index");
    let mut row = filled(n + 1, at(0.0))?;
    *row.first_mut()
        .ok_or_else(|| bad("regularity binomial row"))? = at(1.0);
    for k in 1..=n {
        for i in (1..=k).rev() {
            let a = *row.get(i).ok_or_else(error)?;
            let b = *row.get(i - 1).ok_or_else(error)?;
            *row.get_mut(i).ok_or_else(error)? = a.add_ulp(b);
        }
    }
    Ok(row)
}

/// `C(p, i) C(q, j) / C(p + q, i + j)`, the weights of a Bernstein product, `j` fastest.
fn product_weights(p: usize, q: usize) -> Result<Vec<Ivl>> {
    let (a, b, c) = (binomials(p)?, binomials(q)?, binomials(p + q)?);
    let mut weights = filled((p + 1) * (q + 1), at(0.0))?;
    for (i, &a) in a.iter().enumerate() {
        for (j, &b) in b.iter().enumerate() {
            let denominator = *c
                .get(i + j)
                .ok_or_else(|| bad("regularity product denominator"))?;
            *weights
                .get_mut(i * (q + 1) + j)
                .ok_or_else(|| bad("regularity product coefficient"))? =
                a.mul_ulp(b).div_ulp(denominator);
        }
    }
    Ok(weights)
}

/// The three components of a vector polynomial.
type Normal = [Poly; 3];

fn cross(a: &Normal, b: &Normal, budget: &mut Budget) -> Result<Normal> {
    let [ax, ay, az] = a;
    let [bx, by, bz] = b;
    Ok([
        ay.product(bz, budget)?
            .subtract(&az.product(by, budget)?, budget)?,
        az.product(bx, budget)?
            .subtract(&ax.product(bz, budget)?, budget)?,
        ax.product(by, budget)?
            .subtract(&ay.product(bx, budget)?, budget)?,
    ])
}

fn scalar_times(w: &Poly, a: &Normal, budget: &mut Budget) -> Result<Normal> {
    let [x, y, z] = a;
    Ok([
        w.product(x, budget)?,
        w.product(y, budget)?,
        w.product(z, budget)?,
    ])
}

/// The homogeneous coordinates X, Y, Z, W of one tile as four polynomials.
type Position = [Poly; 4];

fn homogeneous(degree: [usize; 2], controls: &[Control]) -> Result<Position> {
    let component = |axis: usize| {
        Poly::new(
            degree,
            controls
                .iter()
                .map(|c| {
                    c.get(axis)
                        .copied()
                        .ok_or_else(|| bad("regularity homogeneous coordinate"))
                })
                .collect::<Result<_>>()?,
        )
    };
    Ok([component(0)?, component(1)?, component(2)?, component(3)?])
}

/// `W (X_u × X_v) − W_v (X_u × X) − W_u (X × X_v)`, the rational normal times `W³`.
fn reduced_normal(position: &Position, budget: &mut Budget) -> Result<Normal> {
    let [a, b, c, w] = position;
    let x = [a.clone(), b.clone(), c.clone()];
    let xu = [
        a.derivative(0, budget)?,
        b.derivative(0, budget)?,
        c.derivative(0, budget)?,
    ];
    let xv = [
        a.derivative(1, budget)?,
        b.derivative(1, budget)?,
        c.derivative(1, budget)?,
    ];
    let first = scalar_times(w, &cross(&xu, &xv, budget)?, budget)?;
    let second = scalar_times(&w.derivative(1, budget)?, &cross(&xu, &x, budget)?, budget)?;
    let third = scalar_times(&w.derivative(0, budget)?, &cross(&x, &xv, budget)?, budget)?;
    let [a, b, c] = first;
    let [d, e, f] = second;
    let [g, h, i] = third;
    Ok([
        a.subtract(&d, budget)?.subtract(&g, budget)?,
        b.subtract(&e, budget)?.subtract(&h, budget)?,
        c.subtract(&f, budget)?.subtract(&i, budget)?,
    ])
}

/// `a b − c d`, exactly.
fn exact_difference_of_products(
    a: &Expansion,
    b: &Expansion,
    c: &Expansion,
    d: &Expansion,
) -> Expansion {
    a.mul(b).sub(&c.mul(d))
}

/// The exact `(W a − W_a c) × (W b − W_b c)` of a corner `c` and its neighbours `u`, `v`
/// (homogeneous), or `None` for a coordinate that is not finite.
fn exact_corner_cross(c: [f64; 4], u: [f64; 4], v: [f64; 4]) -> Option<[Expansion; 3]> {
    if c.iter().chain(&u).chain(&v).any(|x| !x.is_finite()) {
        return None;
    }
    let tangent = |next: [f64; 4]| -> [Expansion; 3] {
        let [x, y, z, w] = c.map(Expansion::of);
        let [nx, ny, nz, nw] = next.map(Expansion::of);
        [
            exact_difference_of_products(&w, &nx, &nw, &x),
            exact_difference_of_products(&w, &ny, &nw, &y),
            exact_difference_of_products(&w, &nz, &nw, &z),
        ]
    };
    let [a, b, c] = tangent(u);
    let [d, e, f] = tangent(v);
    Some([
        exact_difference_of_products(&b, &f, &c, &e),
        exact_difference_of_products(&c, &d, &a, &f),
        exact_difference_of_products(&a, &e, &b, &d),
    ])
}

/// The order key of a double: increasing with its value, `-0` just below `+0`.
fn order_key(x: f64) -> i64 {
    // The sign bit's pattern reinterpreted, then the negative half reflected.
    let bits = x.to_bits().cast_signed();
    bits ^ ((bits >> 63).cast_unsigned() >> 1).cast_signed()
}

/// The double of an [`order_key`].
fn from_order_key(key: i64) -> f64 {
    let bits = key ^ ((key >> 63).cast_unsigned() >> 1).cast_signed();
    f64::from_bits(bits.cast_unsigned())
}

/// The tightest interval of doubles holding the exact value `e`: `[d, d]` where it is the
/// double `d`, else the two doubles about it; `None` beyond the finite doubles.
fn enclose(e: &Expansion) -> Option<Ivl> {
    if e.sign() == 0 {
        return Some(at(0.0));
    }
    // The sign of e − x.
    let above = |x: f64| e.sub(&Expansion::of(x)).sign();
    if above(-f64::MAX) < 0 || above(f64::MAX) > 0 {
        return None;
    }
    // The greatest double d with d <= e, by bisection of the order keys.
    let (mut lo, mut hi) = (
        i128::from(order_key(-f64::MAX)),
        i128::from(order_key(f64::MAX)),
    );
    while lo < hi {
        let mid = lo + (hi - lo + 1) / 2;
        let x = from_order_key(i64::try_from(mid).ok()?);
        if above(x) >= 0 {
            lo = mid;
        } else {
            hi = mid - 1;
        }
    }
    let d = from_order_key(i64::try_from(lo).ok()?);
    Some(if above(d) == 0 {
        at(d)
    } else {
        Ivl::new(d, d.next_up())
    })
}

/// Whether the exact corner normal is zero.
#[cfg(test)]
fn exact_corner_zero(c: [f64; 4], u: [f64; 4], v: [f64; 4]) -> bool {
    exact_corner_cross(c, u, v).is_some_and(|normal| normal.iter().all(|x| x.sign() == 0))
}

/// The exact reduced normal of a native corner tile, `p q ((W a − W_a c) × (W b − W_b c)) / W`
/// (sign flipped for `reverse`), as enclosures, and whether it is exactly zero.
fn corner_normal(
    c: [f64; 4],
    u: [f64; 4],
    v: [f64; 4],
    degree: [usize; 2],
    reverse: bool,
) -> Option<([Ivl; 3], bool)> {
    let cross = exact_corner_cross(c, u, v)?;
    let zero = cross.iter().all(|x| x.sign() == 0);
    let factor = degree[0] as f64 * degree[1] as f64 * if reverse { -1.0 } else { 1.0 };
    let [x, y, z] = cross
        .map(|component| enclose(&component).map(|bound| scale(bound.div_ulp(at(c[3])), factor)));
    let bounds = [x?, y?, z?];
    bounds
        .iter()
        .all(|bound| bound.is_finite())
        .then_some((bounds, zero))
}

/// Whether the Bernstein coefficients prove `poly` positive on the open square and its open
/// edges, a corner zero allowed only where `corners` says so and only when exactly zero.
fn positive(poly: &Poly, corners: [bool; 4]) -> Result<bool> {
    if poly.values.iter().any(|x| !x.is_finite() || x.lo < 0.0)
        || !poly.values.iter().any(|x| x.lo > 0.0)
    {
        return Ok(false);
    }
    let [p, q] = poly.degree;
    for ((u, v), allowed) in [(0, 0), (p, 0), (0, q), (p, q)].into_iter().zip(corners) {
        let value = poly.at(u, v)?;
        if !(value.lo > 0.0 || allowed && value.lo == 0.0 && value.hi == 0.0) {
            return Ok(false);
        }
    }
    for axis in 0..2 {
        for high in [false, true] {
            if !poly.boundary(axis, high)?.values.iter().any(|x| x.lo > 0.0) {
                return Ok(false);
            }
        }
    }
    Ok(true)
}

/// The direction in which the normal's coefficients vary most: `0` for `u`, `1` for `v`.
fn split_axis(normal: &Normal) -> usize {
    let mut variation = [0.0_f64; 2];
    for poly in normal {
        let p = poly.degree[0];
        for (k, value) in poly.values.iter().enumerate() {
            let (u, v) = (k % (p + 1), k / (p + 1));
            for (axis, change) in variation.iter_mut().enumerate() {
                let next = if axis == 0 {
                    poly.at(u + 1, v)
                } else {
                    poly.at(u, v + 1)
                };
                if let Ok(next) = next {
                    *change = change.max((centre(*value) - centre(next)).abs());
                }
            }
        }
    }
    usize::from(variation[1] > variation[0])
}

/// The unit direction at equal angles from three vectors, on the side all three face.
/// It is only a candidate: [`positive`] alone decides whether it separates a tile.
fn equal_angle_direction(vectors: [[f64; 3]; 3]) -> Option<[f64; 3]> {
    let unit = |v: [f64; 3]| Some(Vec3::from_array(v).length_and_unit()?.1.as_vec());
    let [a, b, c] = vectors;
    let (a, b, c) = (unit(a)?, unit(b)?, unit(c)?);
    // With M the matrix of rows a, b, c, the sum of the three cyclic cross
    // products is det(M) times the solution r of M r = (1, 1, 1).
    let sum = a.cross(b) + b.cross(c) + c.cross(a);
    let side = a.triple_product(b, c);
    let direction = if side > 0.0 {
        sum
    } else if side < 0.0 {
        -sum
    } else {
        return None;
    };
    Some(direction.length_and_unit()?.1.as_vec().to_array())
}

/// Whether the Bernstein hull of `direction · normal` keeps the tile's normal strictly inside
/// one open halfspace, except at permitted exactly zero corners.
fn separated_along(
    normal: &Normal,
    direction: [f64; 3],
    corners: [bool; 4],
    budget: &mut Budget,
) -> Result<bool> {
    let [x, y, z] = normal;
    let [dx, dy, dz] = direction;
    charge(budget, x.values.len())?;
    let values = x
        .values
        .iter()
        .zip(&y.values)
        .zip(&z.values)
        .map(|((&x, &y), &z)| scale(x, dx).add_ulp(scale(y, dy)).add_ulp(scale(z, dz)))
        .collect();
    positive(&Poly::new(x.degree, values)?, corners)
}

/// One part of a tile still to be proven. `zeros` marks its corners where an exactly zero
/// normal is allowed, `original` its corners that are original chart corners, and `position`
/// is kept only while it has such a corner. `halved` counts its halvings along U and V;
/// `depth` is what its depth limit is held to.
struct Piece {
    normal: Normal,
    zeros: [bool; 4],
    original: [bool; 4],
    position: Option<Position>,
    halved: [usize; 2],
    depth: usize,
}

/// The two halves' corner flags `[f00, f10, f01, f11]` of a halving along `axis`.
const fn halves(axis: usize, [f00, f10, f01, f11]: [bool; 4]) -> ([bool; 4], [bool; 4]) {
    if axis == 0 {
        ([f00, false, f01, false], [false, f10, false, f11])
    } else {
        ([f00, f10, false, false], [false, false, f01, f11])
    }
}

/// Whether a proof separates `normal` from zero: by its centre direction, by one coordinate
/// of either sign, or by a direction at equal angles from three corner coefficients. `None`
/// where the centre normal is zero or not finite, which no halving resolves.
fn separated(normal: &Normal, corners: [bool; 4], budget: &mut Budget) -> Result<Option<bool>> {
    let [x, y, z] = normal;
    let middle = [x.middle(budget)?, y.middle(budget)?, z.middle(budget)?];
    let reference = middle.map(centre);
    if reference.iter().any(|x| !x.is_finite()) || reference.iter().all(|&x| x == 0.0) {
        return Ok(None);
    }
    if separated_along(normal, reference, corners, budget)? {
        return Ok(Some(true));
    }
    // A tiny but nonzero corner normal can point away from the centre normal while an
    // entire coordinate component keeps a strict sign. Each bounded alternative proves the
    // same Bernstein halfspace claim.
    for component in normal {
        charge(budget, component.values.len())?;
        if positive(component, corners)? {
            return Ok(Some(true));
        }
        charge(budget, 2 * component.values.len())?;
        let opposite = Poly::new(
            component.degree,
            component
                .values
                .iter()
                .map(|&value| scale(value, -1.0))
                .collect(),
        )?;
        if positive(&opposite, corners)? {
            return Ok(Some(true));
        }
    }
    // Beside a corner whose exact normal is nonzero but microscopic, the normal turns from
    // that corner value to the interior direction within a distance no bounded subdivision
    // reaches, and it may oppose the centre normal in all three coordinates. The normal is
    // then n0 + u a + v b to first order, which stays in one halfspace whenever n0, a and b
    // are independent. The direction at equal angles from three of the four corner
    // coefficients approaches that halfspace's axis under subdivision. It is rounded, hence
    // only proposed here: the same outward Bernstein bounds as above accept or refuse it.
    let [p, q] = x.degree;
    let mut ends = [[0.0; 3]; 4];
    for (end, (u, v)) in ends.iter_mut().zip([(0, 0), (p, 0), (0, q), (p, q)]) {
        *end = [
            centre(x.at(u, v)?),
            centre(y.at(u, v)?),
            centre(z.at(u, v)?),
        ];
    }
    let [c00, c10, c01, c11] = ends;
    for triple in [
        [c00, c10, c01],
        [c10, c01, c11],
        [c00, c01, c11],
        [c00, c10, c11],
    ] {
        let Some(direction) = equal_angle_direction(triple) else {
            continue;
        };
        if separated_along(normal, direction, corners, budget)? {
            return Ok(Some(true));
        }
    }
    Ok(Some(false))
}

/// Whether the reduced normal of one tile is proven nonzero on it (an exactly zero value
/// allowed only at the `corners` flagged), halving where the bounds do not yet separate.
fn prove_normal(
    normal: Normal,
    corners: [bool; 4],
    original: [bool; 4],
    position: Option<Position>,
    budget: &mut Budget,
) -> Result<bool> {
    let mut stack = vec![Piece {
        normal,
        zeros: corners,
        original,
        position: position.filter(|_| original.contains(&true)),
        halved: [0, 0],
        depth: 0,
    }];
    while let Some(Piece {
        normal,
        zeros: corners,
        original,
        position,
        halved,
        depth,
    }) = stack.pop()
    {
        charge(budget, 1)?;
        match separated(&normal, corners, budget)? {
            Some(true) => continue,
            Some(false) => {}
            None => return Ok(false),
        }
        let limit = if position.is_some() {
            MAX_CORNER_DEPTH
        } else {
            MAX_DEPTH
        };
        if depth >= limit {
            return Ok(false);
        }
        let [halved_u, halved_v] = halved;
        // Past the ordinary depth a corner piece is halved evenly, so that it shrinks onto its
        // corner and not along one edge.
        let axis = if position.is_some() && depth >= MAX_DEPTH && halved_u != halved_v {
            usize::from(halved_v < halved_u)
        } else {
            split_axis(&normal)
        };
        let halved = if axis == 0 {
            [halved_u + 1, halved_v]
        } else {
            [halved_u, halved_v + 1]
        };
        let [a, b, c] = normal;
        let [a0, a1] = a.halve(axis, budget)?;
        let [b0, b1] = b.halve(axis, budget)?;
        let [c0, c1] = c.halve(axis, budget)?;
        let (left, right) = halves(axis, corners);
        let (left_original, right_original) = halves(axis, original);
        let (left_position, right_position) = match &position {
            Some([x, y, z, w]) => {
                let [x0, x1] = x.halve(axis, budget)?;
                let [y0, y1] = y.halve(axis, budget)?;
                let [z0, z1] = z.halve(axis, budget)?;
                let [w0, w1] = w.halve(axis, budget)?;
                (
                    left_original.contains(&true).then_some([x0, y0, z0, w0]),
                    right_original.contains(&true).then_some([x1, y1, z1, w1]),
                )
            }
            None => (None, None),
        };
        // A piece cut off a corner piece that was already past the ordinary depth keeps a
        // few halvings of its own.
        let next = |kept: &Option<Position>| {
            if position.is_some() && kept.is_none() {
                (depth + 1).min(MAX_DEPTH - BESIDE_CORNER_SPLITS)
            } else {
                depth + 1
            }
        };
        let (left_depth, right_depth) = (next(&left_position), next(&right_position));
        stack.push(Piece {
            normal: [a1, b1, c1],
            zeros: right,
            original: right_original,
            position: right_position,
            halved,
            depth: right_depth,
        });
        stack.push(Piece {
            normal: [a0, b0, c0],
            zeros: left,
            original: left_original,
            position: left_position,
            halved,
            depth: left_depth,
        });
    }
    Ok(true)
}

/// Whether the normals of two tiles meeting along `axis` point the same way along the seam.
fn prove_seam(a: &Normal, b: &Normal, axis: usize, budget: &mut Budget) -> Result<bool> {
    let [ax, ay, az] = a;
    let [bx, by, bz] = b;
    let [x, y, z] = [
        ax.boundary(axis, true)?
            .product(&bx.boundary(axis, false)?, budget)?,
        ay.boundary(axis, true)?
            .product(&by.boundary(axis, false)?, budget)?,
        az.boundary(axis, true)?
            .product(&bz.boundary(axis, false)?, budget)?,
    ];
    let values = x
        .values
        .iter()
        .zip(&y.values)
        .zip(&z.values)
        .map(|((&x, &y), &z)| x.add_ulp(y).add_ulp(z))
        .collect();
    let mut stack = vec![(Poly::new(x.degree, values)?, 0)];
    while let Some((poly, depth)) = stack.pop() {
        charge(budget, 1)?;
        if poly.values.iter().all(|x| x.is_finite() && x.lo > 0.0) {
            continue;
        }
        if depth >= MAX_DEPTH {
            return Ok(false);
        }
        let [a, b] = poly.halve(0, budget)?;
        stack.push((a, depth + 1));
        stack.push((b, depth + 1));
    }
    Ok(true)
}

/// Certify local regularity throughout a NURBS surface with positive weights, including
/// consistent directed normals across every native knot seam. At the four original chart
/// corners alone an exactly zero normal is allowed; edge interiors must be regular.
///
/// Positional tolerances never exempt an unresolved corner neighbourhood. The surface's
/// controls themselves must describe a regular open chart. Its knots must be clamped,
/// without discontinuities.
///
/// Returns `false` when the chart is singular or its signs remain unresolved within the
/// fixed work limit.
///
/// # Errors
///
/// [`FormsError::Invalid`] for knots or controls outside that contract,
/// [`FormsError::TooLarge`] past a size limit, [`FormsError::Exhausted`] when the work limit
/// runs out.
pub fn certify(surface: &NurbsSurface<3>) -> Result<bool> {
    let points = surface.points();
    let (nu, nv) = (points.nrows(), points.ncols());
    let mut controls = reserved(nu.checked_mul(nv).ok_or_else(too_large)?)?;
    for j in 0..nv {
        for i in 0..nu {
            let control = if let (Some(weighted), Some(weights)) =
                (surface.weighted_points(), surface.weights())
            {
                let [x, y, z] = *weighted.get(i, j).ok_or_else(|| bad("control index"))?;
                [
                    x,
                    y,
                    z,
                    *weights.get(i, j).ok_or_else(|| bad("control index"))?,
                ]
            } else {
                let [x, y, z] = *points.get(i, j).ok_or_else(|| bad("control index"))?;
                [x, y, z, 1.0]
            };
            controls.push(control);
        }
    }
    certify_net(
        [surface.degree(ParamAxis::U), surface.degree(ParamAxis::V)],
        [surface.knots(ParamAxis::U), surface.knots(ParamAxis::V)],
        [nu, nv],
        &controls,
    )
}

/// [`certify`] on the pin's form: `degree`, `knots` and `size` per direction, and homogeneous
/// `controls` varying fastest in U.
pub(crate) fn certify_net(
    degree: [usize; 2],
    knots: [&[f64]; 2],
    size: [usize; 2],
    controls: &[[f64; 4]],
) -> Result<bool> {
    if size[0].checked_mul(size[1]) != Some(controls.len()) {
        return Err(bad("invalid regularity tensor"));
    }
    if controls.len() > MAX_CONTROLS {
        return Err(too_large());
    }
    if controls
        .iter()
        .any(|&[x, y, z, w]| [x, y, z, w].iter().any(|x| !x.is_finite()) || w <= 0.0)
    {
        return Err(bad("invalid regularity tensor"));
    }
    let mut budget = Budget::new(MAX_WORK);
    let [ku, kv] = knots;
    let mut u = Axis::new(ku, size[0], &mut budget)?;
    let mut v = Axis::new(kv, size[1], &mut budget)?;
    if [u.degree(), v.degree()] != degree {
        return Err(bad("regularity tensor degree mismatch"));
    }
    let mut grid = Grid::new(size, controls.iter().map(|p| p.map(at)).collect())?;
    let du = u.domain()?;
    let dv = v.domain()?;
    let us = u.spans(&mut grid, 0, du, &mut budget)?;
    let vs = v.spans(&mut grid, 1, dv, &mut budget)?;
    let tile_count = us
        .len()
        .checked_mul(vs.len())
        .filter(|&n| n <= MAX_CONTROLS)
        .ok_or_else(too_large)?;
    let coefficients_per_tile = 27usize
        .checked_mul(degree[0])
        .and_then(|n| n.checked_mul(degree[1]))
        .ok_or_else(too_large)?;
    let retained = tile_count
        .checked_mul(coefficients_per_tile)
        .ok_or_else(too_large)?;
    if retained > MAX_RETAINED_NORMAL_COEFFICIENTS {
        return Err(too_large());
    }
    let mut normals: Vec<Normal> = reserved(tile_count)?;
    let exact_corner = |right: bool, top: bool| -> Result<Option<([Ivl; 3], bool)>> {
        let [nu, nv] = size;
        let (i, j) = (if right { nu - 1 } else { 0 }, if top { nv - 1 } else { 0 });
        let iu = if right { i - 1 } else { i + 1 };
        let jv = if top { j - 1 } else { j + 1 };
        let c = *controls
            .get(i + nu * j)
            .ok_or_else(|| bad("regularity corner index"))?;
        let a = *controls
            .get(iu + nu * j)
            .ok_or_else(|| bad("regularity corner tangent"))?;
        let b = *controls
            .get(i + nu * jv)
            .ok_or_else(|| bad("regularity corner tangent"))?;
        // Restriction inserts only the existing interior knots. On each original clamped end,
        // the corner and its immediately adjacent controls remain unchanged. For the native
        // unit Bézier tile the reduced normal is p q ((W a − W_a c) × (W b − W_b c)) / W;
        // inward end tangents need sign flips.
        Ok(corner_normal(c, a, b, degree, right != top))
    };
    let exact = [
        exact_corner(false, false)?,
        exact_corner(true, false)?,
        exact_corner(false, true)?,
        exact_corner(true, true)?,
    ];
    let zeros = exact.map(|corner| corner.is_some_and(|(_, zero)| zero));
    let (last_u, last_v) = (us.len() - 1, vs.len() - 1);
    for (j, v) in vs.iter().enumerate() {
        for (i, u) in us.iter().enumerate() {
            let mut tile = filled((degree[0] + 1) * (degree[1] + 1), [at(0.0); 4])?;
            grid.copy_span(
                [u.start, v.start],
                [degree[0] + 1, degree[1] + 1],
                &mut tile,
            )?;
            if tile.iter().any(|[_, _, _, w]| w.lo <= 0.0) {
                return Ok(false);
            }
            let position = homogeneous(degree, &tile)?;
            let mut normal = reduced_normal(&position, &mut budget)?;
            let original = [
                i == 0 && j == 0,
                i == last_u && j == 0,
                i == 0 && j == last_v,
                i == last_u && j == last_v,
            ];
            let allowed = [
                original[0] && zeros[0],
                original[1] && zeros[1],
                original[2] && zeros[2],
                original[3] && zeros[3],
            ];
            for (component, axis) in normal.iter_mut().zip(0..) {
                let [p, q] = component.degree;
                for (((u, v), original), exact) in [(0, 0), (p, 0), (0, q), (p, q)]
                    .into_iter()
                    .zip(original)
                    .zip(exact)
                {
                    if let Some((bounds, _)) = exact.filter(|_| original) {
                        let coefficient = component
                            .values
                            .get_mut(u + (p + 1) * v)
                            .ok_or_else(|| bad("regularity exact corner coefficient"))?;
                        let bound: Ivl = *bounds
                            .get(axis)
                            .ok_or_else(|| bad("regularity corner component"))?;
                        *coefficient = coefficient
                            .meet(bound)
                            .ok_or_else(|| bad("regularity exact corner bounds disagree"))?;
                    }
                }
            }
            if !prove_normal(
                normal.clone(),
                allowed,
                original,
                Some(position),
                &mut budget,
            )? {
                return Ok(false);
            }
            normals.push(normal);
        }
    }
    let tile = |i: usize, j: usize| {
        normals
            .get(i + us.len() * j)
            .ok_or_else(|| bad("regularity seam tile"))
    };
    for j in 0..vs.len() {
        for i in 0..us.len() {
            let a = tile(i, j)?;
            if i < last_u && !prove_seam(a, tile(i + 1, j)?, 0, &mut budget)? {
                return Ok(false);
            }
            if j < last_v && !prove_seam(a, tile(i, j + 1)?, 1, &mut budget)? {
                return Ok(false);
            }
        }
    }
    Ok(true)
}

#[cfg(test)]
mod tests;
