// Written for solidcorex. Apache-2.0.
//! Exact predicates: the orientation of three points in the plane, whether a fourth lies
//! inside the circle through three, and the orientation of four points in space, as signs
//! that are exact for every finite double input.
//!
//! Each predicate is Shewchuk's adaptive one ("Adaptive Precision Floating-Point Arithmetic
//! and Fast Robust Geometric Predicates", 1997, `orient2dadapt`, `incircleadapt` and
//! `orient3dadapt`):
//!
//! - **A.** The determinant in floats, its sign returned when it clears the static bound
//!   (`ccwerrboundA`, `iccerrboundA`, `o3derrboundA`). The bound assumes no product
//!   underflows. Skip this stage below [`FILTER_FLOOR`], scaled by the possible
//!   amplification of underflow in an intermediate product.
//! - **B.** The determinant of the rounded coordinate differences, exactly, in double
//!   expansions on the stack; its sign when it clears `ccwerrboundB` / `iccerrboundB` /
//!   `o3derrboundB`, or when every difference was exact.
//!   Before building expansions for `incircle`, exact differences also
//!   allow a compensated estimate with a second-order error bound.
//! - **C.** B plus the differences' first-order rounding errors, against `ccwerrboundC` /
//!   `iccerrboundC` / `o3derrboundC`.
//! - **D.** The determinant exactly, in the crate's own expansions, whose terms carry their
//!   own exponents, so no difference or product rounds, overflows or underflows.
//!
//! B and C hold only while no product in them underflows or overflows, so they run only
//! when every coordinate is zero or of magnitude within `[2^-200, 2^250]` (every
//! coordinate a model holds); otherwise D decides at once. Each stage returns only a sign
//! it has proved, so the result is the exact sign, a function of the input bits alone, the
//! same on every target.
//!
//! An input that is not finite is a caller's bug; the result is then unspecified (never a
//! panic).

use core::cmp::Ordering;

use crate::eft::{fast_two_sum, two_prod, two_sum};
use crate::expansion::Expansion as X;
use crate::vector2d::Point2;
use crate::vector3d::{Point3, Vec3};

/// Half the machine epsilon, `2^-53`.
const EPS: f64 = f64::EPSILON / 2.0;

/// Below this magnitude sum a product may have underflowed, so the static filter's bound
/// does not hold and the exact path decides.
pub const FILTER_FLOOR: f64 = 1e-250;

/// Minimum permanent for a filter that multiplies two products together
/// or a product by another difference. An underflow can lose at most a
/// least subnormal in a product. In either determinant, even 64 such errors
/// multiplied by twice this scale are below EPS^2 times the accepted
/// permanent (128 * 2^-1074 < 1e-250 * 2^-106). The extra 32 EPS^2 in
/// each bound leaves room for this in both the determinant and permanent.
/// Overflow of the scale sends the decision to the exact path.
fn product_floor(a: f64, b: f64, c: f64) -> f64 {
    FILTER_FLOOR * (1.0 + a + b + c)
}

/// The sign of the orientation of `a`, `b`, `c`: `Greater` when `c` lies left of the
/// directed line from `a` to `b` (the three counter-clockwise), `Less` when right, `Equal`
/// when the three are collinear. Exact.
#[must_use]
pub fn orient2d(a: Point2, b: Point2, c: Point2) -> Ordering {
    let l = (a.x - c.x) * (b.y - c.y);
    let r = (a.y - c.y) * (b.x - c.x);
    let det = l - r;
    let sum = l.abs() + r.abs();
    let bound = (3.0 + 16.0 * EPS) * EPS * sum;
    if sum >= FILTER_FLOOR && sum.is_finite() {
        if det > bound {
            return Ordering::Greater;
        }
        if -det > bound {
            return Ordering::Less;
        }
    }
    if in_range(&[a, b, c])
        && let Some(s) = orient2d_adapt(a, b, c, sum)
    {
        return s;
    }
    orient2d_exact(a, b, c)
}

/// Orientation of the directed edge `a b` against `q + (ε, ε²)` for
/// infinitesimal positive ε. Use the same perturbation on every edge of a
/// projected mesh to assign boundary hits consistently. For finite input
/// only a zero-length edge returns `Equal`.
#[must_use]
pub fn orient2d_perturbed(a: Point2, b: Point2, q: Point2) -> Ordering {
    // After the constant determinant, the coefficients are ay - by and
    // bx - ax. Comparing the operands directly avoids overflow.
    orient2d(a, b, q).then_with(|| {
        // Opposite signed zeros are the same coordinate.
        if a.y != b.y {
            a.y.total_cmp(&b.y)
        } else if a.x != b.x {
            b.x.total_cmp(&a.x)
        } else {
            Ordering::Equal
        }
    })
}

/// Stages B and C of [`orient2d`]; `None` when neither proves the sign.
fn orient2d_adapt(a: Point2, b: Point2, c: Point2, detsum: f64) -> Option<Ordering> {
    let (acx, bcx) = (a.x - c.x, b.x - c.x);
    let (acy, bcy) = (a.y - c.y, b.y - c.y);
    let (l1, l0) = two_prod(acx, bcy);
    let (r1, r0) = two_prod(acy, bcx);
    let bb = two_two_diff(l1, l0, r1, r0);
    let mut det = bb.estimate();
    let bound = CCW_B * detsum;
    if det >= bound || -det >= bound {
        return Some(sgn(det));
    }
    let tails = [
        diff_tail(a.x, c.x, acx),
        diff_tail(b.x, c.x, bcx),
        diff_tail(a.y, c.y, acy),
        diff_tail(b.y, c.y, bcy),
    ];
    if tails == [0.0; 4] {
        return Some(bb.sign());
    }
    let [acxt, bcxt, acyt, bcyt] = tails;
    let bound = CCW_C * detsum + RESULT * det.abs();
    det += (acx * bcyt + bcy * acxt) - (acy * bcxt + bcx * acyt);
    (det >= bound || -det >= bound).then(|| sgn(det))
}

/// [`orient2d`] by the exact path alone.
#[must_use]
pub fn orient2d_exact(a: Point2, b: Point2, c: Point2) -> Ordering {
    let (acx, acy) = (X::difference(a.x, c.x), X::difference(a.y, c.y));
    let (bcx, bcy) = (X::difference(b.x, c.x), X::difference(b.y, c.y));
    sign(&acx.mul(&bcy).sub(&acy.mul(&bcx)))
}

/// Whether `d` lies inside the circle through `a`, `b`, `c`, given counter-clockwise:
/// `Greater` inside, `Less` outside, `Equal` on it (or the three collinear). For `a`, `b`,
/// `c` clockwise the sign is reversed. Exact.
#[must_use]
pub fn incircle(a: Point2, b: Point2, c: Point2, d: Point2) -> Ordering {
    let (adx, ady) = (a.x - d.x, a.y - d.y);
    let (bdx, bdy) = (b.x - d.x, b.y - d.y);
    let (cdx, cdy) = (c.x - d.x, c.y - d.y);
    let (bdxcdy, cdxbdy) = (bdx * cdy, cdx * bdy);
    let (cdxady, adxcdy) = (cdx * ady, adx * cdy);
    let (adxbdy, bdxady) = (adx * bdy, bdx * ady);
    let alift = adx * adx + ady * ady;
    let blift = bdx * bdx + bdy * bdy;
    let clift = cdx * cdx + cdy * cdy;
    let det = alift * (bdxcdy - cdxbdy) + blift * (cdxady - adxcdy) + clift * (adxbdy - bdxady);
    let permanent = (bdxcdy.abs() + cdxbdy.abs()) * alift
        + (cdxady.abs() + adxcdy.abs()) * blift
        + (adxbdy.abs() + bdxady.abs()) * clift;
    // A cross product can underflow before multiplication by a lift.
    // The converse matters too: a square can underflow before multiplication
    // by a cross product. The sum of lifts bounds either multiplier (use
    // 2 |xy| <= x^2 + y^2). See `product_floor`.
    let floor = product_floor(alift, blift, clift);
    let bound = (10.0 + 128.0 * EPS) * EPS * permanent;
    if permanent >= floor && permanent.is_finite() {
        if det > bound {
            return Ordering::Greater;
        }
        if -det > bound {
            return Ordering::Less;
        }
    }
    // If both axes pair up exactly, the four rows are either the
    // corners of an axis-aligned rectangle or include a repeated point.
    // In both cases the determinant vanishes, in any vertex order.
    let paired = |w: f64, x: f64, y: f64, z: f64| {
        (w == x && y == z) || (w == y && x == z) || (w == z && x == y)
    };
    if paired(a.x, b.x, c.x, d.x) && paired(a.y, b.y, c.y, d.y) {
        return Ordering::Equal;
    }
    if in_range(&[a, b, c, d])
        && let Some(s) = incircle_adapt(a, b, c, d, permanent)
    {
        return s;
    }
    incircle_exact(a, b, c, d)
}

/// For exact differences within `in_range`, try a compensated determinant
/// before building expansions. Write u = EPS and P for the exact permanent.
/// All intermediate values are multiples of at least 2^-1008 and below
/// 2^1010 in magnitude. The computed permanent is within a factor two of
/// P (positive sums and products, at most six roundings on any path).
///
/// For each `pair`, let M be the sum of the two product magnitudes.
/// The exact transforms leave three errors of total magnitude <= 3uM.
/// Adding them costs < 8u²M, with |high| <= 2M and |low| <= 4uM.
/// With N the other pair's M, forming a row costs at most, in units of
/// u²MN, 24 for the two pair errors, 16 for omitting low times low,
/// and 80 for rounding the correction (terms totalling <= 20uMN,
/// through at most three operations, relative error < 4u per term).
///
/// The row highs are at most 5MN each. The two exact sums of highs
/// leave errors totalling <= 11uP. With the three row corrections
/// (<= 21uP together), summing the lows costs at most 128u²P. Before
/// the last addition rounds the total error is thus below 256u²P.
/// Even a factor two on that last rounding and on the permanent leaves
/// room in the test. The caller's floor keeps the threshold normal.
fn incircle_compensated(a: [f64; 2], b: [f64; 2], c: [f64; 2], permanent: f64) -> Option<Ordering> {
    let pair = |x, y, z, w| {
        let (p, pe) = two_prod(x, y);
        let (q, qe) = two_prod(z, w);
        let (s, se) = two_sum(p, q);
        (s, (pe + qe) + se)
    };
    let row = |[x, y]: [f64; 2], [u, v]: [f64; 2], [r, s]: [f64; 2]| {
        let (l, le) = pair(x, x, y, y);
        let (m, me) = pair(u, s, -v, r);
        let (h, e) = two_prod(l, m);
        (h, (le * m + l * me) + e)
    };
    let (x, xe) = row(a, b, c);
    let (y, ye) = row(b, c, a);
    let (z, ze) = row(c, a, b);
    let (xy, e) = two_sum(x, y);
    let (sum, f) = two_sum(xy, z);
    let det = sum + (((xe + ye) + ze) + (e + f));
    (det.abs() > (4096.0 * EPS * EPS) * permanent).then(|| sgn(det))
}

/// Stages B and C of [`incircle`]; `None` when neither proves the sign.
/// Keep the expansion buffers out of the first filter's stack frame.
#[inline(never)]
fn incircle_adapt(a: Point2, b: Point2, c: Point2, d: Point2, permanent: f64) -> Option<Ordering> {
    let (adx, ady) = (a.x - d.x, a.y - d.y);
    let (bdx, bdy) = (b.x - d.x, b.y - d.y);
    let (cdx, cdy) = (c.x - d.x, c.y - d.y);
    let tails = [
        diff_tail(a.x, d.x, adx),
        diff_tail(a.y, d.y, ady),
        diff_tail(b.x, d.x, bdx),
        diff_tail(b.y, d.y, bdy),
        diff_tail(c.x, d.x, cdx),
        diff_tail(c.y, d.y, cdy),
    ];
    // Where both axes have a zero difference, common on rectangular
    // grids, the expansion is cheap and an exact tie is frequent.
    if !([adx, bdx, cdx].contains(&0.0) && [ady, bdy, cdy].contains(&0.0))
        && tails == [0.0; 6]
        && permanent >= FILTER_FLOOR
        && let Some(sign) = incircle_compensated([adx, ady], [bdx, bdy], [cdx, cdy], permanent)
    {
        return Some(sign);
    }
    // `x * (p * q - r * s) * x + y * (...) * y` for one row, exactly.
    let row = |x: f64, y: f64, p: f64, q: f64, r: f64, s: f64| {
        let (l1, l0) = two_prod(p, q);
        let (r1, r0) = two_prod(r, s);
        let m = two_two_diff(l1, l0, r1, r0);
        let xx = m.scale::<8>(x).scale::<16>(x);
        let yy = m.scale::<8>(y).scale::<16>(y);
        xx.sum::<16, 32>(&yy)
    };
    let adet = row(adx, ady, bdx, cdy, cdx, bdy);
    let bdet = row(bdx, bdy, cdx, ady, adx, cdy);
    let cdet = row(cdx, cdy, adx, bdy, bdx, ady);
    let fin = adet.sum::<32, 64>(&bdet).sum::<32, 96>(&cdet);
    let mut det = fin.estimate();
    let bound = ICC_B * permanent;
    if det >= bound || -det >= bound {
        return Some(sgn(det));
    }
    if tails == [0.0; 6] {
        return Some(fin.sign());
    }
    let [adxt, adyt, bdxt, bdyt, cdxt, cdyt] = tails;
    let bound = ICC_C * permanent + RESULT * det.abs();
    det += ((adx * adx + ady * ady) * ((bdx * cdyt + cdy * bdxt) - (bdy * cdxt + cdx * bdyt))
        + 2.0 * (adx * adxt + ady * adyt) * (bdx * cdy - bdy * cdx))
        + ((bdx * bdx + bdy * bdy) * ((cdx * adyt + ady * cdxt) - (cdy * adxt + adx * cdyt))
            + 2.0 * (bdx * bdxt + bdy * bdyt) * (cdx * ady - cdy * adx))
        + ((cdx * cdx + cdy * cdy) * ((adx * bdyt + bdy * adxt) - (ady * bdxt + bdx * adyt))
            + 2.0 * (cdx * cdxt + cdy * cdyt) * (adx * bdy - ady * bdx));
    (det >= bound || -det >= bound).then(|| sgn(det))
}

/// [`incircle`] by the exact path alone.
#[must_use]
pub fn incircle_exact(a: Point2, b: Point2, c: Point2, d: Point2) -> Ordering {
    let diff = |p: Point2| (X::difference(p.x, d.x), X::difference(p.y, d.y));
    let ((adx, ady), (bdx, bdy), (cdx, cdy)) = (diff(a), diff(b), diff(c));
    let lift = |x: &X, y: &X| x.mul(x).add(&y.mul(y));
    let cross = |px: &X, py: &X, qx: &X, qy: &X| px.mul(qy).sub(&qx.mul(py));
    let det = lift(&adx, &ady)
        .mul(&cross(&bdx, &bdy, &cdx, &cdy))
        .add(&lift(&bdx, &bdy).mul(&cross(&cdx, &cdy, &adx, &ady)))
        .add(&lift(&cdx, &cdy).mul(&cross(&adx, &ady, &bdx, &bdy)));
    sign(&det)
}

/// The sign of the orientation of `a`, `b`, `c`, `d` in space: the sign of the determinant
/// whose rows are `a - d`, `b - d` and `c - d`, six times the signed volume of the
/// tetrahedron `d, a, b, c` (Shewchuk's convention). `Greater` when `d` lies below the plane
/// through `a`, `b`, `c`, "above" being the side from which the three appear
/// counter-clockwise; `Less` when above; `Equal` when the four are coplanar. Exact.
#[must_use]
pub fn orient3d(a: Point3, b: Point3, c: Point3, d: Point3) -> Ordering {
    let (adx, ady, adz) = (a.x - d.x, a.y - d.y, a.z - d.z);
    let (bdx, bdy, bdz) = (b.x - d.x, b.y - d.y, b.z - d.z);
    let (cdx, cdy, cdz) = (c.x - d.x, c.y - d.y, c.z - d.z);
    let (bdxcdy, cdxbdy) = (bdx * cdy, cdx * bdy);
    let (cdxady, adxcdy) = (cdx * ady, adx * cdy);
    let (adxbdy, bdxady) = (adx * bdy, bdx * ady);
    let det = adz * (bdxcdy - cdxbdy) + bdz * (cdxady - adxcdy) + cdz * (adxbdy - bdxady);
    let permanent = (bdxcdy.abs() + cdxbdy.abs()) * adz.abs()
        + (cdxady.abs() + adxcdy.abs()) * bdz.abs()
        + (adxbdy.abs() + bdxady.abs()) * cdz.abs();
    // Here a rounded xy product is multiplied by a z difference.
    let floor = product_floor(adz.abs(), bdz.abs(), cdz.abs());
    let bound = (7.0 + 88.0 * EPS) * EPS * permanent;
    if permanent >= floor && permanent.is_finite() {
        if det > bound {
            return Ordering::Greater;
        }
        if -det > bound {
            return Ordering::Less;
        }
    }
    if in_range3(&[a, b, c, d])
        && let Some(s) = orient3d_adapt(a, b, c, d, permanent)
    {
        return s;
    }
    orient3d_exact(a, b, c, d)
}

/// Stages B and C of [`orient3d`]; `None` when neither proves the sign.
fn orient3d_adapt(a: Point3, b: Point3, c: Point3, d: Point3, permanent: f64) -> Option<Ordering> {
    let (adx, ady, adz) = (a.x - d.x, a.y - d.y, a.z - d.z);
    let (bdx, bdy, bdz) = (b.x - d.x, b.y - d.y, b.z - d.z);
    let (cdx, cdy, cdz) = (c.x - d.x, c.y - d.y, c.z - d.z);
    // `z * (p * q - r * s)` for one row, exactly.
    let row = |z: f64, p: f64, q: f64, r: f64, s: f64| {
        let (l1, l0) = two_prod(p, q);
        let (r1, r0) = two_prod(r, s);
        two_two_diff(l1, l0, r1, r0).scale::<8>(z)
    };
    let adet = row(adz, bdx, cdy, cdx, bdy);
    let bdet = row(bdz, cdx, ady, adx, cdy);
    let cdet = row(cdz, adx, bdy, bdx, ady);
    let fin = adet.sum::<8, 16>(&bdet).sum::<8, 24>(&cdet);
    let mut det = fin.estimate();
    let bound = O3D_B * permanent;
    if det >= bound || -det >= bound {
        return Some(sgn(det));
    }
    let tails = [
        diff_tail(a.x, d.x, adx),
        diff_tail(a.y, d.y, ady),
        diff_tail(a.z, d.z, adz),
        diff_tail(b.x, d.x, bdx),
        diff_tail(b.y, d.y, bdy),
        diff_tail(b.z, d.z, bdz),
        diff_tail(c.x, d.x, cdx),
        diff_tail(c.y, d.y, cdy),
        diff_tail(c.z, d.z, cdz),
    ];
    if tails == [0.0; 9] {
        return Some(fin.sign());
    }
    let [adxt, adyt, adzt, bdxt, bdyt, bdzt, cdxt, cdyt, cdzt] = tails;
    let bound = O3D_C * permanent + RESULT * det.abs();
    det += (adz * ((bdx * cdyt + cdy * bdxt) - (bdy * cdxt + cdx * bdyt))
        + adzt * (bdx * cdy - bdy * cdx))
        + (bdz * ((cdx * adyt + ady * cdxt) - (cdy * adxt + adx * cdyt))
            + bdzt * (cdx * ady - cdy * adx))
        + (cdz * ((adx * bdyt + bdy * adxt) - (ady * bdxt + bdx * adyt))
            + cdzt * (adx * bdy - ady * bdx));
    (det >= bound || -det >= bound).then(|| sgn(det))
}

/// [`orient3d`] by the exact path alone.
#[must_use]
pub fn orient3d_exact(a: Point3, b: Point3, c: Point3, d: Point3) -> Ordering {
    let diff = |p: Point3| {
        (
            X::difference(p.x, d.x),
            X::difference(p.y, d.y),
            X::difference(p.z, d.z),
        )
    };
    let ((adx, ady, adz), (bdx, bdy, bdz), (cdx, cdy, cdz)) = (diff(a), diff(b), diff(c));
    let cross = |px: &X, py: &X, qx: &X, qy: &X| px.mul(qy).sub(&qx.mul(py));
    let det = adz
        .mul(&cross(&bdx, &bdy, &cdx, &cdy))
        .add(&bdz.mul(&cross(&cdx, &cdy, &adx, &ady)))
        .add(&cdz.mul(&cross(&adx, &ady, &bdx, &bdy)));
    sign(&det)
}

/// The sign of `(b - a) · v`: whether `b` lies ahead of `a` along `v` (`Greater`), behind it
/// (`Less`) or on the plane through `a` normal to `v` (`Equal`, also when `v` is zero).
/// Exact: a float filter first (its bound covers the rounding of the differences, the
/// products and the sum, and is skipped below [`FILTER_FLOOR`] or past overflow), then the
/// dot product in the crate's expansions.
#[must_use]
pub fn dot_sign(a: Point3, b: Point3, v: Vec3) -> Ordering {
    let (dx, dy, dz) = (b.x - a.x, b.y - a.y, b.z - a.z);
    let (px, py, pz) = (dx * v.x, dy * v.y, dz * v.z);
    let dot = px + py + pz;
    let permanent = px.abs() + py.abs() + pz.abs();
    let bound = (4.0 + 32.0 * EPS) * EPS * permanent;
    if permanent >= FILTER_FLOOR && permanent.is_finite() {
        if dot > bound {
            return Ordering::Greater;
        }
        if -dot > bound {
            return Ordering::Less;
        }
    }
    let term = |q: f64, p: f64, w: f64| X::difference(q, p).mul(&X::of(w));
    sign(
        &term(b.x, a.x, v.x)
            .add(&term(b.y, a.y, v.y))
            .add(&term(b.z, a.z, v.z)),
    )
}

/// Exact sign of `(a - origin) · (b - origin)` for finite points. A right
/// angle or a zero arm gives `Equal`, an acute angle gives `Greater`.
/// Forming a rounded direction before calling [`dot_sign`] can lose the
/// sign even when the dot product with that rounded vector is exact.
#[must_use]
pub fn angle_dot_sign(origin: Point3, a: Point3, b: Point3) -> Ordering {
    let (x, dx) = two_sum(b.x, -origin.x);
    let (y, dy) = two_sum(b.y, -origin.y);
    let (z, dz) = two_sum(b.z, -origin.z);
    if dx == 0. && dy == 0. && dz == 0. {
        return dot_sign(origin, a, Vec3::new(x, y, z));
    }
    let term = |o, p, q| X::difference(p, o).mul(&X::difference(q, o));
    sign(
        &term(origin.x, a.x, b.x)
            .add(&term(origin.y, a.y, b.y))
            .add(&term(origin.z, a.z, b.z)),
    )
}

/// Exact sign of `(numerator - weight * origin) · (b - origin)` for finite inputs.
/// For positive weight this is the sign of [`angle_dot_sign`] with first
/// endpoint `numerator / weight`, without rounding that quotient or the
/// translated numerator. A zero arm gives `Equal`.
#[must_use]
pub fn homogeneous_angle_dot_sign(
    origin: Point3,
    numerator: Point3,
    weight: f64,
    b: Point3,
) -> Ordering {
    if weight.to_bits() == 1_f64.to_bits() {
        return angle_dot_sign(origin, numerator, b);
    }
    let r = X::of(weight);
    let term = |o, h, q| X::of(h).sub(&r.mul(&X::of(o))).mul(&X::difference(q, o));
    sign(
        &term(origin.x, numerator.x, b.x)
            .add(&term(origin.y, numerator.y, b.y))
            .add(&term(origin.z, numerator.z, b.z)),
    )
}

/// Whether `(b - a) × v` is exactly zero: `b - a` parallel to `v` (or either zero). Exact:
/// a component whose float value clears its rounding bound proves `false` at once; the
/// rest are decided in the crate's expansions.
#[must_use]
pub fn cross_is_zero(a: Point3, b: Point3, v: Vec3) -> bool {
    let d = [b.x - a.x, b.y - a.y, b.z - a.z];
    let w = [v.x, v.y, v.z];
    let pairs = [(1_usize, 2_usize), (2, 0), (0, 1)];
    for &(i, j) in &pairs {
        let (Some(&di), Some(&dj), Some(&wi), Some(&wj)) = (d.get(i), d.get(j), w.get(i), w.get(j))
        else {
            continue;
        };
        let (p, q) = (di * wj, dj * wi);
        let permanent = p.abs() + q.abs();
        let bound = (3.0 + 24.0 * EPS) * EPS * permanent;
        if permanent >= FILTER_FLOOR && permanent.is_finite() && (p - q).abs() > bound {
            return false;
        }
    }
    let (ad, bd) = ([a.x, a.y, a.z], [b.x, b.y, b.z]);
    pairs.iter().all(|&(i, j)| {
        let at = |s: &[f64; 3], k: usize| s.get(k).copied().unwrap_or(0.0);
        let di = X::difference(at(&bd, i), at(&ad, i));
        let dj = X::difference(at(&bd, j), at(&ad, j));
        di.mul(&X::of(at(&w, j)))
            .sub(&dj.mul(&X::of(at(&w, i))))
            .sign()
            == 0
    })
}

fn sign(x: &X) -> Ordering {
    x.sign().cmp(&0)
}

/// The sign of a double, zero of either sign `Equal`.
fn sgn(v: f64) -> Ordering {
    if v > 0.0 {
        Ordering::Greater
    } else if v < 0.0 {
        Ordering::Less
    } else {
        Ordering::Equal
    }
}

const CCW_B: f64 = (2.0 + 12.0 * EPS) * EPS;
const CCW_C: f64 = (9.0 + 64.0 * EPS) * EPS * EPS;
const ICC_B: f64 = (4.0 + 48.0 * EPS) * EPS;
const ICC_C: f64 = (44.0 + 576.0 * EPS) * EPS * EPS;
const O3D_B: f64 = (3.0 + 28.0 * EPS) * EPS;
const O3D_C: f64 = (26.0 + 288.0 * EPS) * EPS * EPS;
const RESULT: f64 = (3.0 + 8.0 * EPS) * EPS;

/// Whether every coordinate is zero or within `[2^-200, 2^250]`: then each value stages B
/// and C form is a multiple of the least coordinate ulp to the fourth (at least `2^-1008`,
/// normal) and below `2^1010`, so no product or sum in them underflows or overflows.
fn in_range(points: &[Point2]) -> bool {
    points
        .iter()
        .all(|p| in_range_value(p.x) && in_range_value(p.y))
}

/// [`in_range`] for points in space: stage B and C of [`orient3d`] multiply three
/// differences, each value a multiple of the least ulp cubed and below `2^755`.
fn in_range3(points: &[Point3]) -> bool {
    points
        .iter()
        .all(|p| in_range_value(p.x) && in_range_value(p.y) && in_range_value(p.z))
}

/// Whether `v` is zero or of magnitude within `[2^-200, 2^250]`.
fn in_range_value(v: f64) -> bool {
    const LO: f64 = 6.223_015_277_861_142e-61; // 2^-200
    const HI: f64 = 1.809_251_394_333_065_6e75; // 2^250
    v == 0.0 || (LO..=HI).contains(&v.abs())
}

/// The rounding error of `x = fl(a - b)`.
fn diff_tail(a: f64, b: f64, x: f64) -> f64 {
    let bv = a - x;
    let av = x + bv;
    (a - av) + (bv - b)
}

/// `(a1 + a0) - (b1 + b0)` exactly, as four terms (Shewchuk's `Two_Two_Diff`).
fn two_two_diff(a1: f64, a0: f64, b1: f64, b0: f64) -> Dx<4> {
    let (i, x0) = two_sum(a0, -b0);
    let (j, z) = two_sum(a1, i);
    let (i, x1) = two_sum(z, -b1);
    let (x3, x2) = two_sum(j, i);
    Dx {
        t: [x0, x1, x2, x3],
        n: 4,
    }
}

/// A double expansion of at most `N` terms on the stack: nonoverlapping, in increasing
/// magnitude, zeros dropped (but for a lone zero), as Shewchuk's routines keep them.
#[derive(Clone, Copy)]
struct Dx<const N: usize> {
    t: [f64; N],
    n: usize,
}

impl<const N: usize> Dx<N> {
    fn terms(&self) -> &[f64] {
        &self.t[..self.n]
    }

    fn estimate(&self) -> f64 {
        self.terms().iter().sum()
    }

    /// The exact sign: the largest term's.
    fn sign(&self) -> Ordering {
        self.terms()
            .iter()
            .rev()
            .find(|&&v| v != 0.0)
            .map_or(Ordering::Equal, |&v| sgn(v))
    }

    fn new<const M: usize>() -> Dx<M> {
        Dx { t: [0.0; M], n: 0 }
    }

    /// Appends `v`; the callers' `M` bounds make room for every term.
    fn push(&mut self, v: f64) {
        if let Some(slot) = self.t.get_mut(self.n) {
            *slot = v;
            self.n += 1;
        }
    }

    /// Appends `v` unless it is zero.
    fn push_nonzero(&mut self, v: f64) {
        if v != 0.0 {
            self.push(v);
        }
    }

    /// `self * b` (`scale_expansion_zeroelim`); `M >= 2 N`.
    fn scale<const M: usize>(&self, b: f64) -> Dx<M> {
        let mut h = Self::new::<M>();
        let e = self.terms();
        let Some((&first, rest)) = e.split_first() else {
            return h;
        };
        let (mut q, hh) = two_prod(first, b);
        h.push_nonzero(hh);
        for &ei in rest {
            let (p1, p0) = two_prod(ei, b);
            let (sum, hh) = two_sum(q, p0);
            h.push_nonzero(hh);
            let (nq, hh) = fast_two_sum(p1, sum);
            h.push_nonzero(hh);
            q = nq;
        }
        if q != 0.0 || h.n == 0 {
            h.push(q);
        }
        h
    }

    /// `self + f` (`fast_expansion_sum_zeroelim`); `M >= N + K`.
    fn sum<const K: usize, const M: usize>(&self, f: &Dx<K>) -> Dx<M> {
        let mut h = Self::new::<M>();
        let (e, f) = (self.terms(), f.terms());
        let (mut ei, mut fi) = (0, 0);
        // The next term of smaller magnitude.
        let take = |ei: &mut usize, fi: &mut usize| -> f64 {
            match (e.get(*ei), f.get(*fi)) {
                (Some(&en), Some(&fn_)) if (fn_ > en) == (fn_ > -en) => {
                    *ei += 1;
                    en
                }
                (Some(&en), None) => {
                    *ei += 1;
                    en
                }
                (_, Some(&fn_)) => {
                    *fi += 1;
                    fn_
                }
                (None, None) => 0.0,
            }
        };
        if e.is_empty() && f.is_empty() {
            return h;
        }
        let mut q = take(&mut ei, &mut fi);
        let mut first = true;
        while ei < e.len() || fi < f.len() {
            let both = ei < e.len() && fi < f.len();
            let next = take(&mut ei, &mut fi);
            let (nq, hh) = if first && both {
                fast_two_sum(next, q)
            } else {
                two_sum(q, next)
            };
            first = false;
            h.push_nonzero(hh);
            q = nq;
        }
        if q != 0.0 || h.n == 0 {
            h.push(q);
        }
        h
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::float_cmp)]
    use super::*;
    use scx_base::hash::Rng;

    fn p(x: f64, y: f64) -> Point2 {
        Point2::new(x, y)
    }

    #[test]
    fn infinitesimal_orientation_breaks_only_ties() {
        let o = p(0., 0.);
        let x = p(1., 0.);
        let y = p(0., 1.);
        assert_eq!(orient2d_perturbed(o, x, o), Ordering::Greater);
        assert_eq!(orient2d_perturbed(o, y, y), Ordering::Less);
        assert_eq!(orient2d_perturbed(o, o, x), Ordering::Equal);
        assert_eq!(orient2d_perturbed(o, p(-0., -0.), x), Ordering::Equal);
        let q = p(0.5, 0.5);
        assert_eq!(orient2d_perturbed(x, y, q), Ordering::Less);
        assert_eq!(orient2d_perturbed(y, x, q), Ordering::Greater);
        assert_eq!(
            orient2d_perturbed(o, x, p(0., -f64::from_bits(1))),
            Ordering::Less
        );
    }

    #[test]
    fn orientation_signs() {
        let (a, b) = (p(0.0, 0.0), p(1.0, 0.0));
        assert_eq!(orient2d(a, b, p(0.5, 1.0)), Ordering::Greater);
        assert_eq!(orient2d(a, b, p(0.5, -1.0)), Ordering::Less);
        assert_eq!(orient2d(a, b, p(7.0, 0.0)), Ordering::Equal);
    }

    #[test]
    fn orientation_is_exact_on_the_classic_near_collinear_grid() {
        // Shewchuk's figure: points near (0.5, 0.5) on a grid of ulps, against the line
        // through (12, 12) and (24, 24). The float determinant gets many of these wrong.
        let (b, c) = (p(12.0, 12.0), p(24.0, 24.0));
        let ulp = 0.5_f64.next_up() - 0.5;
        for i in 0..64 {
            for j in 0..64 {
                let a = p(0.5 + f64::from(i) * ulp, 0.5 + f64::from(j) * ulp);
                // Exactly the sign of a.y - a.x: b and c lie on y = x, b before c.
                let truth = j.cmp(&i);
                assert_eq!(orient2d(a, b, c), truth, "{i} {j}");
                assert_eq!(orient2d_exact(a, b, c), truth);
            }
        }
    }

    #[test]
    fn orientation_holds_at_extreme_exponents() {
        let tiny = 5e-324;
        assert_eq!(
            orient2d(p(0.0, 0.0), p(tiny, 0.0), p(0.0, tiny)),
            Ordering::Greater
        );
        assert_eq!(
            orient2d(p(0.0, 0.0), p(tiny, tiny), p(2.0 * tiny, 2.0 * tiny)),
            Ordering::Equal
        );
        let big = 1e300;
        assert_eq!(
            orient2d(p(-big, -big), p(big, -big), p(0.0, big)),
            Ordering::Greater
        );
        assert_eq!(
            orient2d(p(-big, 0.0), p(big, 0.0), p(0.0, -tiny)),
            Ordering::Less
        );
    }

    #[test]
    fn grid_cells_and_near_misses_agree_with_the_exact_determinant() {
        for (lo, hi) in [
            (-0.0, 3.25),
            (1.0, 1.0_f64.next_up()),
            (-f64::MAX, f64::MAX),
            (0.0, f64::from_bits(1)),
        ] {
            let corners = [p(lo, -2.), p(hi, -2.), p(hi, 5.), p(lo, 5.)];
            for a in corners {
                for b in corners {
                    for c in corners {
                        for d in corners {
                            // Every permutation and repeated corners too.
                            assert_eq!(incircle(a, b, c, d), Ordering::Equal);
                            let moved = p(d.x, d.y.next_up());
                            assert_eq!(incircle(a, b, c, moved), incircle_exact(a, b, c, moved));
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn incircle_signs_and_cocircular_points() {
        let (a, b, c) = (p(1.0, 0.0), p(0.0, 1.0), p(-1.0, 0.0));
        assert_eq!(incircle(a, b, c, p(0.0, 0.0)), Ordering::Greater);
        assert_eq!(incircle(a, b, c, p(0.0, -1.0)), Ordering::Equal);
        assert_eq!(
            incircle(a, b, c, p(0.0, (-1.0_f64).next_down())),
            Ordering::Less
        );
        assert_eq!(incircle(c, b, a, p(0.0, 0.0)), Ordering::Less);
        // A unit square's corners, shifted far off: exactly cocircular.
        let o = 1e6 + 0.125;
        let sq = [p(o, o), p(o + 1.0, o), p(o + 1.0, o + 1.0), p(o, o + 1.0)];
        assert_eq!(incircle(sq[0], sq[1], sq[2], sq[3]), Ordering::Equal);
        let next = p(o, (o + 1.0).next_up());
        assert_eq!(incircle(sq[0], sq[1], sq[2], next), Ordering::Less);
        let prev = p(o, (o + 1.0).next_down());
        assert_eq!(incircle(sq[0], sq[1], sq[2], prev), Ordering::Greater);
    }

    /// Four points on one circle. All differences from d are exact
    /// even one ulp to either side. Each component is smaller than 9,
    /// so 3 * (2 * 9^2)^2 bounds the permanent.
    #[test]
    fn a_compensated_circle_defers_the_tie_and_separates_its_neighbours() {
        let (a, b, c) = (p(19.0, 20.0), p(12.0, 19.0), p(13.0, 12.0));
        for x in [20.0_f64.next_down(), 20.0, 20.0_f64.next_up()] {
            let d = p(x, 13.0);
            let delta = |q: Point2| [q.x - d.x, q.y - d.y];
            let got = incircle_compensated(delta(a), delta(b), delta(c), 80_000.0);
            let want = incircle_exact(a, b, c, d);
            assert_eq!(got, (want != Ordering::Equal).then_some(want));
            assert_eq!(incircle(a, b, c, d), want);
        }
    }

    #[test]
    fn the_filter_agrees_with_the_exact_path() {
        let mut rng = Rng::new(0x5eed_7e55);
        for k in 0..20_000 {
            // Some well spread, some on a lattice of near-degenerate points.
            let q = |rng: &mut Rng| {
                if k % 2 == 0 {
                    p(rng.next_signed_unit(), rng.next_signed_unit())
                } else {
                    let s = 1.0 / 1024.0;
                    p(
                        (rng.next_f64() * 8.0).floor() * s,
                        (rng.next_f64() * 8.0).floor() * s,
                    )
                }
            };
            let (a, b, c, d) = (q(&mut rng), q(&mut rng), q(&mut rng), q(&mut rng));
            assert_eq!(orient2d(a, b, c), orient2d_exact(a, b, c));
            assert_eq!(incircle(a, b, c, d), incircle_exact(a, b, c, d));
        }
    }

    #[test]
    fn the_adaptive_stages_agree_with_the_exact_path_near_degeneracy() {
        // Points rounded onto a circle and a line about the origin: the float determinants
        // are noise and the differences inexact, so stages B and C decide some.
        let mut rng = Rng::new(0xc1c1e);
        let (cx, cy, r) = (0.3, -0.7, 50.0);
        let on_circle = |t: f64| p(cx + r * crate::fmath::cos(t), cy + r * crate::fmath::sin(t));
        for _ in 0..20_000 {
            let mut t = || rng.next_f64() * core::f64::consts::TAU;
            let (a, b, c, d) = (
                on_circle(t()),
                on_circle(t()),
                on_circle(t()),
                on_circle(t()),
            );
            assert_eq!(incircle(a, b, c, d), incircle_exact(a, b, c, d));
            let (u, v) = (rng.next_signed_unit(), rng.next_signed_unit());
            let on_line = |s: f64| p(cx + s * 3.0, cy - s * 7.0);
            let (a, b, c) = (on_line(u), on_line(v), on_line(u * v));
            assert_eq!(orient2d(a, b, c), orient2d_exact(a, b, c));
            let tiny = p(a.x * 1e-70, a.y * 1e-70);
            assert_eq!(orient2d(tiny, b, c), orient2d_exact(tiny, b, c));
        }
    }

    #[test]
    fn the_predicates_are_invariant_under_cyclic_order_and_flip_sign_on_a_swap() {
        let mut rng = Rng::new(17);
        for _ in 0..2_000 {
            let s = 1.0 / 16.0;
            let mut q = || {
                p(
                    (rng.next_f64() * 4.0).floor() * s,
                    (rng.next_f64() * 4.0).floor() * s,
                )
            };
            let (a, b, c, d) = (q(), q(), q(), q());
            assert_eq!(orient2d(a, b, c), orient2d(b, c, a));
            assert_eq!(orient2d(a, b, c), orient2d(b, a, c).reverse());
            assert_eq!(incircle(a, b, c, d), incircle(b, c, a, d));
            assert_eq!(incircle(a, b, c, d), incircle(b, a, c, d).reverse());
        }
    }

    fn q3(x: f64, y: f64, z: f64) -> Point3 {
        Point3 { x, y, z }
    }

    /// Lattice points `k * 2^-30` with `|k| < 2^35`. A combination below of up to 17 of
    /// them stays below `2^40`, so the differences are below `2^41` and a determinant below
    /// `2^126` in units of `2^-90`: `i128` holds it exactly.
    fn lattice(rng: &mut Rng) -> [i64; 3] {
        let k = |rng: &mut Rng| (rng.next_u64() >> 28) as i64 - (1_i64 << 35);
        [k(rng), k(rng), k(rng)]
    }

    fn at(k: [i64; 3]) -> Point3 {
        let s = 1.0 / f64::from(1_u32 << 30);
        q3(k[0] as f64 * s, k[1] as f64 * s, k[2] as f64 * s)
    }

    /// The exact sign of the orientation determinant of lattice points, in `i128`.
    fn truth(a: [i64; 3], b: [i64; 3], c: [i64; 3], d: [i64; 3]) -> Ordering {
        let r = |p: [i64; 3]| [0, 1, 2].map(|i| i128::from(p[i]) - i128::from(d[i]));
        let ([ax, ay, az], [bx, by, bz], [cx, cy, cz]) = (r(a), r(b), r(c));
        let det = az * (bx * cy - cx * by) + bz * (cx * ay - ax * cy) + cz * (ax * by - bx * ay);
        det.cmp(&0)
    }

    #[test]
    fn orient3d_signs_follow_shewchuks_convention() {
        let (a, b, c) = (q3(0.0, 0.0, 0.0), q3(1.0, 0.0, 0.0), q3(0.0, 1.0, 0.0));
        assert_eq!(orient3d(a, b, c, q3(0.2, 0.2, -1.0)), Ordering::Greater);
        assert_eq!(orient3d(a, b, c, q3(0.2, 0.2, 1.0)), Ordering::Less);
        assert_eq!(orient3d(a, b, c, q3(5.0, -3.0, 0.0)), Ordering::Equal);
        assert_eq!(
            orient3d_exact(a, b, c, q3(0.2, 0.2, -1.0)),
            Ordering::Greater
        );
    }

    #[test]
    fn orient3d_matches_exact_integers_on_random_and_degenerate_lattices() {
        let mut rng = Rng::new(0x03d0_7e57);
        let mut seen = [0_usize; 3];
        for k in 0..20_000 {
            let (a, b, c) = (lattice(&mut rng), lattice(&mut rng), lattice(&mut rng));
            let d = if k % 2 == 0 {
                lattice(&mut rng)
            } else {
                // On the plane through a, b, c (an integer combination), and for half of
                // these nudged by at most one lattice step along each axis.
                let mut small = |n: u64| (rng.next_u64() % n) as i64;
                let (s, t) = (small(5) - 2, small(5) - 2);
                let nudge = if k % 4 == 1 {
                    [0; 3]
                } else {
                    [small(3) - 1, small(3) - 1, small(3) - 1]
                };
                let mut d = a;
                for (((v, bi), ci), ni) in d.iter_mut().zip(b).zip(c).zip(nudge) {
                    let ai = *v;
                    *v = ai + s * (bi - ai) + t * (ci - ai) + ni;
                }
                d
            };
            let want = truth(a, b, c, d);
            let (pa, pb, pc, pd) = (at(a), at(b), at(c), at(d));
            assert_eq!(orient3d(pa, pb, pc, pd), want, "{a:?} {b:?} {c:?} {d:?}");
            assert_eq!(orient3d_exact(pa, pb, pc, pd), want);
            if let Some(n) = seen.get_mut(usize::from((want as i8 + 1) as u8)) {
                *n += 1;
            }
        }
        assert!(seen.iter().all(|&n| n > 100), "{seen:?}");
    }

    #[test]
    fn orient3d_is_exact_near_coplanar_points_off_the_lattice() {
        // Points rounded onto the plane x + 2y - 3z = 1 far from the origin: the float
        // determinant is noise, the differences inexact, so stages B, C and D decide.
        let mut rng = Rng::new(0x9_1a4e);
        let on = |u: f64, v: f64| q3(1e3 + u, 1e3 + v, (1e3 + u + 2.0 * (1e3 + v) - 1.0) / 3.0);
        for _ in 0..20_000 {
            let mut t = || rng.next_signed_unit() * 10.0;
            let (a, b, c, d) = (on(t(), t()), on(t(), t()), on(t(), t()), on(t(), t()));
            assert_eq!(orient3d(a, b, c, d), orient3d_exact(a, b, c, d));
            let up = q3(d.x, d.y, d.z.next_up());
            assert_eq!(orient3d(a, b, c, up), orient3d_exact(a, b, c, up));
            let tiny = q3(a.x * 1e-70, a.y * 1e-70, a.z * 1e-70);
            assert_eq!(orient3d(tiny, b, c, d), orient3d_exact(tiny, b, c, d));
        }
    }

    #[test]
    fn orient3d_holds_at_extreme_exponents_and_under_permutation() {
        let tiny = 5e-324;
        let o = q3(0.0, 0.0, 0.0);
        let (x, y, z) = (q3(tiny, 0.0, 0.0), q3(0.0, tiny, 0.0), q3(0.0, 0.0, tiny));
        assert_eq!(orient3d(x, y, o, z), Ordering::Less);
        assert_eq!(orient3d(x, y, o, q3(tiny, tiny, 0.0)), Ordering::Equal);
        let big = 1e300;
        let (bx, by, bz) = (q3(big, 0.0, 0.0), q3(0.0, big, 0.0), q3(0.0, 0.0, -big));
        assert_eq!(orient3d(bx, by, o, bz), Ordering::Greater);
        let mut rng = Rng::new(31);
        for _ in 0..2_000 {
            let mut q = || {
                let mut g = || (rng.next_f64() * 4.0).floor() / 16.0;
                q3(g(), g(), g())
            };
            let (a, b, c, d) = (q(), q(), q(), q());
            let s = orient3d(a, b, c, d);
            assert_eq!(s, orient3d(b, c, a, d));
            assert_eq!(s, orient3d(b, a, c, d).reverse());
            assert_eq!(s, orient3d(a, b, d, c).reverse());
        }
    }

    /// The pin's `orientation_filters_match_expansions` and
    /// `orientation_extremes_fall_back_and_duplicates_are_zero` (`mesh_reduce/collision.rs`),
    /// ported to `orient3d` (whose sign is the pin's `orient3`'s reversed: its rows are
    /// `a - d, b - d, c - d`, the pin's `b - a, c - a, d - a`).
    #[test]
    fn orient3d_ports_the_pins_orient3_tests() {
        let mut state = 0x1234_5678_9abc_def0_u64;
        let mut next = || {
            state = state
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            f64::from((state >> 32) as i32) / 1.0e8
        };
        for _ in 0..1000 {
            let a = q3(next(), next(), next());
            let b = q3(next(), next(), next());
            let c = q3(next(), next(), next());
            let d = q3(next(), next(), next());
            assert_eq!(orient3d(a, b, c, d), orient3d_exact(a, b, c, d));
        }
        let (a, b) = (q3(0.0, 0.0, 0.0), q3(1.0, 1.0, 0.0));
        let c = q3(2.0, 2.0 + f64::EPSILON * 2.0, 0.0);
        let d = q3(1.0, 1.0, f64::EPSILON);
        assert_eq!(orient3d(a, b, c, d), orient3d_exact(a, b, c, d));
        assert_ne!(orient3d(a, b, c, d), Ordering::Equal);
        let e = q3(3.0, 3.0, 0.0);
        assert_eq!(orient3d(a, b, c, e), orient3d_exact(a, b, c, e));
        assert_eq!(orient3d(a, b, c, e), Ordering::Equal);
        for scale in [1.0e-200, 1.0e200] {
            let b = q3(scale, 0.0, 0.0);
            let c = q3(0.0, scale, 0.0);
            let d = q3(0.0, 0.0, scale);
            assert_eq!(orient3d(a, b, c, d), orient3d_exact(a, b, c, d));
            // The pin's orient3 is +1 here; reversed, as above.
            assert_eq!(orient3d(a, b, c, d), Ordering::Less);
            assert_eq!(orient3d(a, b, c, b), Ordering::Equal);
        }
    }

    /// The exact `(b - a) · v` and `(b - a) × v` of lattice points, in `i128` (units of
    /// `2^-60`).
    fn dot_cross_truth(a: [i64; 3], b: [i64; 3], v: [i64; 3]) -> (Ordering, bool) {
        let d = [0, 1, 2].map(|i| i128::from(b[i]) - i128::from(a[i]));
        let w = v.map(i128::from);
        let dot = d[0] * w[0] + d[1] * w[1] + d[2] * w[2];
        let cross = [
            d[1] * w[2] - d[2] * w[1],
            d[2] * w[0] - d[0] * w[2],
            d[0] * w[1] - d[1] * w[0],
        ];
        (dot.cmp(&0), cross == [0; 3])
    }

    #[test]
    fn homogeneous_angles_match_integer_products() {
        let mut rng = Rng::new(0x51a9e);
        for _ in 0..10_000 {
            let (o, h, b) = (lattice(&mut rng), lattice(&mut rng), lattice(&mut rng));
            let r = lattice(&mut rng)[0];
            // Each term is below 2^107 in units of 2^-60.
            let dot = (0..3)
                .map(|i| {
                    (i128::from(h[i]) - i128::from(r) * i128::from(o[i])) * i128::from(b[i] - o[i])
                })
                .sum::<i128>();
            assert_eq!(
                homogeneous_angle_dot_sign(at(o), at(h), r as f64, at(b)),
                dot.cmp(&0)
            );
        }
    }

    #[test]
    fn homogeneous_angles_keep_product_residuals_and_extreme_exponents() {
        let x = |a| q3(a, 0., 0.);
        // Both 1/10 and 10 * 0.1 round to an apparent tie.
        let check = |b| homogeneous_angle_dot_sign(x(0.1), x(1.), 10., x(b));
        assert_eq!(check(0.), Ordering::Greater);
        assert_eq!(check(0.1), Ordering::Equal);
        assert_eq!(check(1.), Ordering::Less);
        let tiny = f64::from_bits(1);
        assert_eq!(
            homogeneous_angle_dot_sign(x(tiny), x(0.), tiny, x(0.)),
            Ordering::Greater
        );
        let m = f64::MAX;
        // The first two products overflow in binary64 and cancel exactly.
        let o = q3(m / 2., m / 2., 0.);
        let b = q3(m, 0., tiny);
        for z in [-tiny, 0., tiny] {
            assert_eq!(homogeneous_angle_dot_sign(o, q3(0., 0., z), m, b), sgn(z));
        }
    }

    #[test]
    fn both_arms_of_an_angle_keep_their_subtraction_residuals() {
        let mut rng = Rng::new(0xa461e);
        for _ in 0..10_000 {
            let (o, a, b) = (lattice(&mut rng), lattice(&mut rng), lattice(&mut rng));
            let v = [0, 1, 2].map(|i| b[i] - o[i]);
            assert_eq!(
                angle_dot_sign(at(o), at(a), at(b)),
                dot_cross_truth(o, a, v).0
            );
        }
        let (o, a) = (q3(1., 0., 0.), q3(2., 1., 0.));
        let tiny = f64::from_bits(1);
        for t in [-tiny, 0., tiny] {
            let b = q3(t, 1., 0.);
            assert_eq!(dot_sign(o, a, b - o), Ordering::Equal);
            assert_eq!(angle_dot_sign(o, a, b), sgn(t));
            assert_eq!(angle_dot_sign(o, b, a), sgn(t));
        }
        let far = q3(-f64::MAX, 0., 0.);
        assert_eq!(angle_dot_sign(o, o, far), Ordering::Equal);
        assert_eq!(
            angle_dot_sign(far, o, q3(f64::MAX, 0., 0.)),
            Ordering::Greater
        );
    }

    #[test]
    fn dot_sign_and_cross_is_zero_are_exact_on_lattices_and_near_degeneracy() {
        let mut rng = Rng::new(0xd07);
        for round in 0..20_000 {
            let (a, mut b, v) = (lattice(&mut rng), lattice(&mut rng), lattice(&mut rng));
            if round % 3 == 1 {
                // b - a square to v, then nudged by one lattice unit.
                let (vx, vy) = (v[0] >> 20, v[1] >> 20);
                b = [a[0] + vy, a[1] - vx, a[2] + (rng.next_u64() % 3) as i64 - 1];
                let vv = [vx, vy, (rng.next_u64() % 3) as i64 - 1];
                let (want, par) = dot_cross_truth(a, b, vv);
                let vec = Vec3::new(vv[0] as f64, vv[1] as f64, vv[2] as f64);
                assert_eq!(dot_sign(at(a), at(b), vec), want);
                assert_eq!(cross_is_zero(at(a), at(b), vec), par);
                continue;
            }
            if round % 3 == 2 {
                // b - a parallel to v, then perhaps nudged.
                let k = (rng.next_u64() % 7) as i64 - 3;
                let small = v.map(|x| x >> 12);
                let nudge = (rng.next_u64() % 2) as i64;
                b = [
                    a[0] + k * small[0] + nudge,
                    a[1] + k * small[1],
                    a[2] + k * small[2],
                ];
                let vec = Vec3::new(small[0] as f64, small[1] as f64, small[2] as f64);
                let (want, par) = dot_cross_truth(a, b, small);
                assert_eq!(dot_sign(at(a), at(b), vec), want);
                assert_eq!(
                    cross_is_zero(at(a), at(b), vec),
                    par,
                    "{a:?} {b:?} {small:?}"
                );
                continue;
            }
            let vec = Vec3::new(v[0] as f64, v[1] as f64, v[2] as f64);
            let (want, par) = dot_cross_truth(a, b, v);
            assert_eq!(dot_sign(at(a), at(b), vec), want);
            assert_eq!(cross_is_zero(at(a), at(b), vec), par);
        }
        // Extreme exponents, where the float filter is skipped.
        let tiny = q3(1e-300, -2e-300, 3e-300);
        let o = q3(0.0, 0.0, 0.0);
        assert_eq!(
            dot_sign(o, tiny, Vec3::new(1e-300, 1e-300, 1e-300)),
            Ordering::Greater
        );
        assert_eq!(
            dot_sign(o, tiny, Vec3::new(2e-300, 1e-300, 0.0)),
            Ordering::Equal
        );
        let fine = q3(1e-300, -2e-300, 4e-300);
        assert!(cross_is_zero(o, fine, Vec3::new(-1e300, 2e300, -4e300)));
        let off = f64::from_bits((-4e300_f64).to_bits() + 1);
        assert!(!cross_is_zero(o, fine, Vec3::new(-1e300, 2e300, off)));
        assert!(cross_is_zero(o, o, Vec3::new(1.0, 2.0, 3.0)));
        assert!(cross_is_zero(o, tiny, Vec3::new(0.0, 0.0, 0.0)));
        assert_eq!(dot_sign(o, o, Vec3::new(1.0, 2.0, 3.0)), Ordering::Equal);
    }

    #[test]
    fn a_tiny_product_can_decide_the_sign_after_scaling() {
        let pow = |e| crate::fmath::powi(2.0, e);
        let s = pow(-600);
        // s*s rounds to zero. The first term is 2^-400, larger than
        // the negative third term -2^-600. The second is positive.
        let (a, b, c, d) = (p(0.0, pow(400)), p(s, 0.0), p(pow(-200), s), p(0.0, 0.0));
        assert_eq!(incircle_exact(a, b, c, d), Ordering::Greater);
        assert_eq!(incircle(a, b, c, d), Ordering::Greater);
        assert_eq!(incircle(a, c, b, d), Ordering::Less);

        // The determinant is 2^700 * s*s - s = 2^-500 - 2^-600.
        let a = q3(0.0, 1.0, pow(700));
        let b = q3(s, 0.0, 0.0);
        let c = q3(0.0, s, 1.0);
        let d = q3(0.0, 0.0, 0.0);
        assert_eq!(orient3d_exact(a, b, c, d), Ordering::Greater);
        assert_eq!(orient3d(a, b, c, d), Ordering::Greater);
        assert_eq!(orient3d(a, c, b, d), Ordering::Less);
    }
}
