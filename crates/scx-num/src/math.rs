// Moved from solidcore `solidcore/crates/solidcore/src/math.rs` at commit
// 03e16c9ee766de5b9b1ced845e5149d62ff493b8.
// Upstream record (verbatim from that file): Upstream: `source/SMLib/inc/SmVector3d.h`,
// `SmVector2d.h`, `SmCoreTypes.h`, `SmMath.h`, `SmTransform.h` / `src/SmTransform.cpp`, and
// `smgu_4x4Mult` in `src/SmGeomUtility.cpp`.
// Changes: `Transform::of_placement` stays in solidcore (it needs `Axis2Placement`); `det3`
// public (eval and blend use it); `EFF_ZERO_PARAM` defined from `consts::EPS_PARAM`;
// `gamma` from `crate::certified`; paths; adds the test `det3_is_the_integer_determinant`.
// No `UNDEF_DOUBLE` (`SM_UNDEF_DOUBLE`, `docs/01-architecture.md` §10.1): an unset value is
// an `Option`.
// Then the transcendental functions became `fmath`'s (correctly rounded, the same bits on every
// platform) in place of the C library's, so results may differ from the pin's in the last bit.
// `Transform::is_regular` reads its scale's exponent from the bits, not `log2(..).floor()`;
// for an entry `f64::MAX` it now answers `No` where the pin, whose `powi(2, -1024)` is 0, says
// `Undecided`.
// Then `max3`, `min3`, `max4` and `min4` removed: `smos_3Max(a, b, c)` is
// `max2(max2(a, b), c)` to the bit, NaN included, and `smos_4Max` was already nested `max2`.
// Then `Transform` (upstream's row-vector 4×4 with a public `m`) became `Affine`, column-vector,
// with no projective column: `concat` became `Mul` (`outer * inner`), `transform_point` and
// friends `apply*`, `inverse` answers `Option`, `is_rigid` lost its projective tolerance, and
// `transform_points` went (its one caller mapped points one by one). A composition's linear part
// no longer takes NaN from a translation not finite (`0 * inf` in `smgu_4x4Mult`).
// Then `max2` and `min2` (`smos_Max`, `smos_Min`: `a > b ? a : b`) removed for `f64::max` and
// `f64::min`. Those drop a NaN operand and answer the other, where `max2` answered its second
// operand: `max2(NaN, 1)` was 1 but `max2(1, NaN)` NaN, so a fold's answer hung on its order.
// Then `Affine::transformed_box` takes an `Extent3d` and answers `Option<Extent3d>` (`None` for
// a NaN map) where it took and answered corner pairs and passed an inverted pair back.
//! Small `f64` linear-algebra types: [`Vec3`]/[`Point3`], [`Vec2`]/[`Point2`],
//! [`Affine`], and the numeric constants of `SmMath.h`.
//!
//! Upstream: `source/SMLib/inc/SmVector3d.h`, `SmVector2d.h`, `SmCoreTypes.h`,
//! `SmMath.h`, `SmTransform.h` / `src/SmTransform.cpp`, and `smgu_4x4Mult` in
//! `src/SmGeomUtility.cpp`.
//!
//! | Rust                         | Upstream                                       |
//! |------------------------------|------------------------------------------------|
//! | [`Vec3`] / [`Point3`]        | `SmVector3d` / `SmPoint3d` (re-exported from [`crate::vector3d`]) |
//! | [`Vec2`] / [`Point2`]        | `SmVector2d` / `SmPoint2d` (re-exported from [`crate::vector2d`]) |
//! | [`Affine`]                   | `SmTransform` (`m_adT[4][4]`, affine only)     |
//! | `outer * inner` ([`Affine`]'s `Mul`) | `SmTransform::ConcatTransform` / `smgu_4x4Mult` |
//! | [`Affine::apply`]            | `SmTransform::TransformPoint`                  |
//! | [`Affine::apply_vec`]        | `SmTransform::TransformVector`                 |
//! | [`Affine::rotation`], [`Affine::uniform_scaling`], [`Affine::reflection`] | (not upstream) |
//! | [`EFF_ZERO`] etc.            | `SM_EFF_ZERO` etc.                             |
//! | [`Clamp`](crate::domain::Clamp) | `SM_INFINITE_PARAMETER`, `SM_INFINITE_PARAMETER_SQRT`, `SM_BOUNDED_INFINITE_PARAM` (as bounds; no end marker, so no `SM_IS_INFINITE`) |
//! | `f64::max`, `f64::min`       | `smos_Max`, `smos_Min`, `smos_3Max` etc. (a NaN operand is dropped) |
//! | [`rad_to_deg`]               | `SM_RAD2DEG`                                   |
//!
//! ## Why not `glam`/`nalgebra`
//!
//! The correctness gate compares against the C++ to `1e-9` relative, and the port keeps
//! upstream operation order. Third-party vector crates may reassociate sums, use SIMD
//! lanes or fused multiply-add, and do not match upstream degenerate-case behaviour
//! (e.g. `Unitize` of a zero vector). These hand-written types spell every expression
//! in upstream order, so results are bit-identical to the C++ (built with
//! `-ffp-contract=off`).

use core::ops::{Add, Div, Mul, Sub};

use crate::extent1d::Extent1d;
use crate::extent3d::Extent3d;
pub use crate::vector2d::{Point2, Vec2};
pub use crate::vector3d::{Point3, UnitVec3, Vec3};
use crate::wide::Wide;

/// `SM_PI` (the upstream literal rounds to exactly this `f64`).
pub const PI: f64 = core::f64::consts::PI;
/// `SM_HALFPI`.
pub const HALF_PI: f64 = core::f64::consts::FRAC_PI_2;
/// `SM_3HALFPI`.
pub const THREE_HALF_PI: f64 = 4.7123889803846897576939650749192543262957530990626;
/// `SM_2PI`.
pub const TWO_PI: f64 = core::f64::consts::TAU;
/// `SM_SQRT3`.
pub const SQRT3: f64 = 1.7320508075688772935274463415058723669428052538104;
/// `SM_EFF_ZERO`: numeric zero tolerance.
pub const EFF_ZERO: f64 = 1.0e-12;
/// `SM_EFF_ZERO_SQ`: `EFF_ZERO` squared.
pub const EFF_ZERO_SQ: f64 = 1.0e-24;
/// `SM_EFF_ZERO_SQRT`: square root of `EFF_ZERO`.
pub const EFF_ZERO_SQRT: f64 = 1.0e-6;
/// `SM_EFF_ZERO_PARAM`: numeric zero tolerance for knot/parameter values.
pub const EFF_ZERO_PARAM: f64 = crate::consts::EPS_PARAM;
/// `SM_EFF_ZERO_DEG`: numeric zero tolerance for angles in degrees.
pub const EFF_ZERO_DEG: f64 = 1.0e-4;
/// `SM_EFF_ZERO_RAD`: numeric zero tolerance for angles in radians.
pub const EFF_ZERO_RAD: f64 = EFF_ZERO_DEG * PI / 180.0;
/// `SM_BIG_DOUBLE`: a value larger than any coordinate (used for "inside out" extents).
pub const BIG_DOUBLE: f64 = 1.0e20;
/// `SM_RAD2DEG(a)` = `a * (180.0 / SM_PI)`: radians to degrees.
#[must_use]
pub fn rad_to_deg(a: f64) -> f64 {
    a * (180.0 / PI)
}

/// The determinant of the 3×3 matrix of the first three entries of `m`'s rows, expanded
/// along the first row.
#[must_use]
pub fn det3(m: &[[f64; 4]; 3]) -> f64 {
    m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
        - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
        + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])
}

/// An affine 3D map in the column-vector convention: `p' = A p + t`, the linear part `A`
/// (whose columns are the images of the X, Y and Z axes) and the translation `t` (the image
/// of the origin). `a * b` applies `b` first.
///
/// It holds no projective part: [`TryFrom<[[f64; 4]; 4]>`](#impl-TryFrom%3C%5B%5Bf64;+4%5D;+4%5D%3E-for-Affine)
/// reads upstream's row-vector `SmTransform::m_adT` and refuses a fourth column other than
/// `(0, 0, 0, 1)`. Every map sums its terms in upstream's order (`TransformPoint`,
/// `TransformVector`, `smgu_4x4Mult`), so its results are upstream's to the bit.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Affine {
    /// The images of the X, Y and Z axes: the linear part's columns.
    axes: [Vec3; 3],
    /// The translation.
    shift: Vec3,
}

impl Default for Affine {
    fn default() -> Self {
        Self::IDENTITY
    }
}

/// The operation name of the refusals of the maps built from their numbers.
const OP_MAPS: &str = "math::Affine";

/// A power of two that brings `vectors` where their squares, and sums of those, neither overflow
/// nor lose the largest to underflow: 1 for all whose largest entry is within 2^-400 and 2^500, so
/// ordinary vectors keep their bits. To multiply by it is exact for every entry that counts beside
/// the largest. The entries must be finite: this is not checked, and the square of an infinite one
/// stays infinite.
#[must_use]
pub fn square_range(vectors: &[Vec3]) -> f64 {
    const HIGH: f64 = f64::from_bits((1023 + 500) << 52);
    const LOW: f64 = f64::from_bits((1023 - 400) << 52);
    let largest = vectors
        .iter()
        .flat_map(|v| [v.x, v.y, v.z])
        .fold(0.0, |m: f64, c| m.max(c.abs()));
    if largest > HIGH {
        f64::from_bits((1023 - 600) << 52)
    } else if largest < LOW {
        f64::from_bits((1023 + 600) << 52)
    } else {
        1.0
    }
}

/// Whether `vectors` are pairwise square and of one length to 16 roundings, as every edit takes a
/// similarity from the images of its axes: `|p.p - q.q|` and `|p.q|` at most that part of
/// `p.p + q.q`. That is three times the most a computed rotation and uniform scale showed (5.2 over
/// 200,000 random ones), so a turned circle stays a circle; to take such a map as a similarity costs
/// at most twice the misfit, relative to the size. At any size ([`square_range`]): past 1e154 the squares are infinite, and under
/// 1e-162 zero, and either would compare equal. The entries must be finite: this is not checked,
/// and `(inf, 0, 0)` and `(1, 1, 1)` pass.
#[must_use]
pub fn square_and_even(vectors: &[Vec3]) -> bool {
    let close = 16.0 * f64::EPSILON;
    let by = square_range(vectors);
    vectors.iter().enumerate().all(|(i, p)| {
        let p = *p * by;
        vectors.iter().skip(i + 1).all(|q| {
            let q = *q * by;
            let (pp, qq, pq) = (p.dot(p), q.dot(q), p.dot(q));
            (pp - qq).abs() <= close * (pp + qq) && pq.abs() <= close * (pp + qq)
        })
    })
}

/// How far the mean length of a turn's columns may be from one by its entries' rounding: over
/// 200,000 turns of [`Affine::rotation`] it is at most two roundings, of two composed three, of
/// four composed four.
const TURN_ROUNDINGS: f64 = 4.0 * f64::EPSILON;

impl Affine {
    // ---- Constructors ----

    /// The identity map.
    pub const IDENTITY: Self = Self {
        axes: [Vec3::X, Vec3::Y, Vec3::Z],
        shift: Vec3::ZERO,
    };

    /// A pure translation by `d`.
    #[must_use]
    pub const fn translation(d: Vec3) -> Self {
        Self {
            axes: Self::IDENTITY.axes,
            shift: d,
        }
    }

    /// The map that takes the X, Y and Z axes to `x`, `y` and `z` and the origin to `origin`
    /// (`SetToXAxis`/`SetToYAxis`/`SetToZAxis`/`SetToDisp`).
    #[must_use]
    pub const fn from_axes(x: Vec3, y: Vec3, z: Vec3, origin: Point3) -> Self {
        Self {
            axes: [x, y, z],
            shift: Vec3::new(origin.x, origin.y, origin.z),
        }
    }

    /// The linear map with columns `x`, `y` and `z` about the point `fixed`, which it keeps:
    /// `p' = A (p - fixed) + fixed`, its translation `fixed - A fixed`. A `fixed` whose image
    /// overflows is taken at an eighth and the translation scaled back (exact, a power of
    /// two), so a point far out on the map's own axis keeps a translation.
    fn about(fixed: Point3, x: Vec3, y: Vec3, z: Vec3) -> Self {
        let shift = |f: Vec3| f - (x * f.x + y * f.y + z * f.z);
        let near = shift(fixed.to_vec());
        let t = if near.is_finite() {
            near
        } else {
            shift(fixed.to_vec() * 0.125) * 8.0
        };
        Self::from_axes(x, y, z, t.to_point())
    }

    /// Not upstream: the turn by `angle` radians, right-handed about `axis`, about the line
    /// through `point` along `axis` (any length, made unit here): Rodrigues' rotation formula,
    /// `R = c I + s [k]x + (1 - c) k kᵀ` with `k` the unit axis, `c` and `s` the cosine and
    /// sine of the angle.
    ///
    /// # Errors
    ///
    /// `InvalidInput` for a point, axis or angle not finite, an axis whose squared
    /// length is below [`EFF_ZERO_SQ`], or a translation too large to represent.
    pub fn rotation(point: Point3, axis: Vec3, angle: f64) -> crate::error::Result<Self> {
        use crate::error::{Invalid, NumError};
        if !(point.is_finite() && axis.is_finite() && angle.is_finite()) {
            return Err(NumError::invalid_input(OP_MAPS, Invalid::NotFinite));
        }
        let k = axis
            .normalized()
            .ok_or(NumError::invalid_input(OP_MAPS, Invalid::ZeroLength))?;
        let (s, c) = crate::fmath::sin_cos(angle);
        let v = 1.0 - c;
        let (x, y, z) = (k.x, k.y, k.z);
        Self::about(
            point,
            Vec3::new(c + x * x * v, x * y * v + z * s, x * z * v - y * s),
            Vec3::new(x * y * v - z * s, c + y * y * v, y * z * v + x * s),
            Vec3::new(x * z * v + y * s, y * z * v - x * s, c + z * z * v),
        )
        .represented()
    }

    /// Not upstream: the scale by `factor` in every direction about `centre`, which it keeps.
    /// A negative factor turns the scale through the centre as well.
    ///
    /// # Errors
    ///
    /// `InvalidInput` for a centre or factor not finite, or a factor of zero (a map with
    /// no inverse).
    pub fn uniform_scaling(centre: Point3, factor: f64) -> crate::error::Result<Self> {
        use crate::error::{Invalid, NumError};
        if !(centre.is_finite() && factor.is_finite()) || factor == 0.0 {
            return Err(NumError::invalid_input(OP_MAPS, Invalid::ScaleFactor));
        }
        Ok(Self::about(
            centre,
            Vec3::new(factor, 0.0, 0.0),
            Vec3::new(0.0, factor, 0.0),
            Vec3::new(0.0, 0.0, factor),
        ))
    }

    /// Not upstream: the mirror in the plane through `origin` square to `normal` (any length,
    /// made unit here): `p' = p - 2 ((p - origin)·n) n`, its linear part `I - 2 n nᵀ` and its
    /// translation `2 (origin·n) n`. For a normal along an axis every entry is exact, so the
    /// mirror twice is the identity exactly.
    ///
    /// # Errors
    ///
    /// `InvalidInput` for an origin or normal not finite, a normal whose squared length
    /// is below [`EFF_ZERO_SQ`], or a translation too large to represent.
    pub fn reflection(origin: Point3, normal: Vec3) -> crate::error::Result<Self> {
        use crate::error::{Invalid, NumError};
        if !(origin.is_finite() && normal.is_finite()) {
            return Err(NumError::invalid_input(OP_MAPS, Invalid::NotFinite));
        }
        let n = normal
            .normalized()
            .ok_or(NumError::invalid_input(OP_MAPS, Invalid::ZeroLength))?
            .as_vec();
        let column = |e: Vec3, ni: f64| e - n * (2.0 * ni);
        Self::from_axes(
            column(Vec3::X, n.x),
            column(Vec3::Y, n.y),
            column(Vec3::Z, n.z),
            (n * far_dot(origin.to_vec(), n) * 2.0).to_point(),
        )
        .represented()
    }

    /// Not upstream: the rigid map from world coordinates into the frame of the plane through
    /// `origin` with x axis along `x` and y axis on `y`'s side in the plane of the two (each
    /// any length): the unit axes `x̂`, `n = unit(x̂ × y)` and `ŷ = n × x̂` become X, Z and Y,
    /// and `origin` the origin. A point's Z after the map is its level above the plane along
    /// its normal. The linear part's rows are `x̂`, `ŷ` and `n`, its translation
    /// `-(origin·x̂, origin·ŷ, origin·n)`. The rows are square within a few roundings however
    /// near `y` is to `x`'s line.
    ///
    /// # Errors
    ///
    /// `InvalidInput` for an origin or axis not finite, an `x` or `y` of no direction
    /// ([`Vec3::normalized`]), an `x̂ × ŷ` whose squared length is below [`EFF_ZERO_SQ`]
    /// (axes along one line), or a translation too large to represent.
    pub fn into_plane_frame(origin: Point3, x: Vec3, y: Vec3) -> crate::error::Result<Self> {
        use crate::error::{Invalid, NumError};
        if !(origin.is_finite() && x.is_finite() && y.is_finite()) {
            return Err(NumError::invalid_input(OP_MAPS, Invalid::NotFinite));
        }
        let none = NumError::invalid_input(OP_MAPS, Invalid::DependentAxes);
        let x = x.normalized().ok_or_else(|| none.clone())?;
        let y = y.normalized().ok_or_else(|| none.clone())?;
        let n = x.cross(*y).normalized().ok_or_else(|| none.clone())?;
        let (x, y, n) = if n.is_square_to(x) {
            (*x, n.cross(*x), *n)
        } else {
            let y = n.cross(*x).normalized().ok_or(none)?;
            (*x, *y, x.cross(*y))
        };
        Self::from_axes(
            Vec3::new(x.x, y.x, n.x),
            Vec3::new(x.y, y.y, n.y),
            Vec3::new(x.z, y.z, n.z),
            (-Vec3::new(
                far_dot(origin.to_vec(), x),
                far_dot(origin.to_vec(), y),
                far_dot(origin.to_vec(), n),
            ))
            .to_point(),
        )
        .represented()
    }

    /// `Ok(self)` when every entry is finite; otherwise the refusal of a map whose entries
    /// overflow (finite inputs far enough out that the translation is too large to represent).
    fn represented(self) -> crate::error::Result<Self> {
        if self.is_finite() {
            Ok(self)
        } else {
            Err(crate::error::NumError::invalid_input(
                OP_MAPS,
                crate::error::Invalid::Unrepresentable,
            ))
        }
    }

    // ---- Queries ----

    /// Image of the X axis (`GetToXAxis`).
    #[must_use]
    pub const fn x_axis(&self) -> Vec3 {
        self.axes[0]
    }

    /// Image of the Y axis (`GetToYAxis`).
    #[must_use]
    pub const fn y_axis(&self) -> Vec3 {
        self.axes[1]
    }

    /// Image of the Z axis (`GetToZAxis`).
    #[must_use]
    pub const fn z_axis(&self) -> Vec3 {
        self.axes[2]
    }

    /// The translation, the image of the origin (`GetToDisp` / `GetToOrigin`).
    #[must_use]
    pub const fn translation_part(&self) -> Vec3 {
        self.shift
    }

    /// Whether every entry is finite.
    #[must_use]
    pub fn is_finite(&self) -> bool {
        self.axes.iter().all(|a| a.is_finite()) && self.shift.is_finite()
    }

    /// The lengths of the images of the axes (the linear part's columns), each within
    /// `gamma_4` of exact, relatively. A length below [`f64::MIN_POSITIVE`] is also rounded to
    /// a subnormal number, and a length past [`f64::MAX`] is infinite. An image with an entry
    /// not finite has a length not finite.
    #[must_use]
    pub fn axis_lengths(&self) -> [f64; 3] {
        let squares = self.axes.map(|a| a.x * a.x + a.y * a.y + a.z * a.z);
        // no short circuit: the three tests cost less together
        let [x, y, z] = squares.map(crate::dense::squares_hold);
        if x & y & z {
            return squares.map(f64::sqrt);
        }
        self.axes.map(|a| {
            // by a power of two, so that no square that counts leaves the range
            let scale = crate::dense::unit_scale(a.x.abs().max(a.y.abs()).max(a.z.abs()));
            let a = a * scale;
            (a.x * a.x + a.y * a.y + a.z * a.z).sqrt() / scale
        })
    }

    /// Not upstream: whether the map is regular, proved: every entry finite and its linear
    /// part's conditioning, the ratio of its smallest scale to its largest (singular values
    /// `s_min / s_max`), above `ratio`. `ratio` of 0 asks only for a non-zero determinant; a
    /// uniform scale of any size has conditioning 1, a map that flattens one direction against
    /// the others (a scale of `(1e-300, 1, 1)`) conditioning that small. `Undecided` when the
    /// rounding leaves it open.
    ///
    /// The conditioning is bounded below without a solve. With `r_i` the images of the axes,
    /// `F = sum |r_i|^2` and `C = sum_{i<j} |r_i|^2 |r_j|^2`: `s_max <= |A|_F = sqrt F`, and
    /// `s_max s_mid` is the largest singular value of the cofactor matrix, whose columns are
    /// the cross products `r_i x r_j` with `|r_i x r_j| <= |r_i| |r_j|`, so
    /// `s_max s_mid <= sqrt C`. Then `s_min = |det| / (s_max s_mid) >= |det| / sqrt C`, and
    /// `s_min / s_max >= |det| / sqrt(F C)`: the map is proved regular when `|det|` is
    /// proved above `ratio sqrt(F C)`. (The bound is within a factor 3 of the conditioning
    /// for a rigid motion; a stretch `(2, 3, 4)`, of conditioning 0.5, proves 0.28.)
    ///
    /// Rounding: the linear part is first scaled by one power of two, so its largest entry
    /// is in `[1, 2)` (exact, the ratio unchanged; a subnormal largest entry in two exact
    /// steps). The determinant's six products round within `gamma_5` of the sum of their
    /// sizes; `F` and `C` are sums of non-negative terms within `gamma_9` each, the root
    /// and the product with `ratio` two more roundings (`gamma_15` in all). Entries far
    /// below the largest underflow:
    /// - a scaled entry below `1e-100` (judged from the source entry, so an entry flushed
    ///   to 0 by the scaling, in an axis image spanning more than `2^1074`, is counted too)
    ///   moves each product of the determinant by a few subnormal units at most, which an
    ///   absolute term of 256 of them covers (the cofactors are at most 8, an entry moves by
    ///   half a unit);
    /// - a 2x2 minor that cancels to a subnormal, times an entry of at least `1e-100`, rounds
    ///   by at most half a subnormal unit, far inside `gamma_5 size` (that term of `size` is at
    ///   least `1e-300`);
    /// - `size` is itself computed: the exact one is within `(1 - u)^-5` of it, and the bound's
    ///   own sum rounds, which `gamma_5 size (1 + gamma_8)` covers;
    /// - squares below the smallest normal double move `F` and `C` by under `1e-320`
    ///   absolutely, so `sqrt(F C)` by under `1e-159` (`F` is at most 12), which the
    ///   absolute term `ratio * 1e-150` covers.
    ///
    /// SolidCraft's station-map check, `maps_ok`.
    #[must_use]
    pub fn is_regular(&self, ratio: f64) -> crate::certified::Verdict {
        use crate::certified::{Bounded, Verdict, gamma};
        if !self.is_finite() || ratio.is_nan() || ratio < 0.0 || ratio.is_infinite() {
            return Verdict::No;
        }
        let src = self.axes.map(Vec3::to_array);
        let big = src.iter().flatten().fold(0.0_f64, |b, v| b.max(v.abs()));
        if big == 0.0 {
            return Verdict::No;
        }
        // One power of two for the whole linear part (exact; two steps for a subnormal
        // largest entry, whose inverse power alone would overflow).
        let pre = if big < f64::MIN_POSITIVE {
            crate::fmath::powi(2.0, 600)
        } else {
            1.0
        };
        // The exponent read from the bits, not `log2(..).floor()`: the largest double's
        // `log2` is 1024 - 1.6e-16, which rounds correctly to 1024, one too many.
        #[allow(clippy::cast_possible_truncation, clippy::cast_possible_wrap)] // 11 bits
        let e = ((big * pre).to_bits() >> 52) as i32 - 1023;
        let scale = crate::fmath::powi(2.0, -e);
        let mut m = [[0.0_f64; 3]; 3];
        let mut tiny_entry = false;
        for (row, src) in m.iter_mut().zip(&src) {
            for (r, &v) in row.iter_mut().zip(src) {
                *r = (v * pre) * scale;
                // from the source entry: one the scaling flushes to 0 counts too
                tiny_entry |= v != 0.0 && (v * pre).abs() < 1e-100 / scale;
            }
        }
        let det = m[0][0] * (m[1][1] * m[2][2] - m[2][1] * m[1][2])
            - m[1][0] * (m[0][1] * m[2][2] - m[2][1] * m[0][2])
            + m[2][0] * (m[0][1] * m[1][2] - m[1][1] * m[0][2]);
        let size = m[0][0].abs() * ((m[1][1] * m[2][2]).abs() + (m[2][1] * m[1][2]).abs())
            + m[1][0].abs() * ((m[0][1] * m[2][2]).abs() + (m[2][1] * m[0][2]).abs())
            + m[2][0].abs() * ((m[0][1] * m[1][2]).abs() + (m[1][1] * m[0][2]).abs());
        let q = |c: &[f64; 3]| c[0] * c[0] + c[1] * c[1] + c[2] * c[2];
        let (q0, q1, q2) = (q(&m[0]), q(&m[1]), q(&m[2]));
        let f = q0 + q1 + q2;
        let c = q0 * q1 + q0 * q2 + q1 * q2;
        let floor = ratio * (f * c).sqrt();
        let value = det.abs() - floor;
        let tiny = if tiny_entry {
            256.0 * f64::from_bits(1)
        } else {
            0.0
        };
        let lower = Bounded {
            value,
            bound: gamma(5) * size * (1.0 + gamma(8))
                + gamma(15) * floor
                + ratio * 1e-150
                + gamma(1) * value.abs()
                + tiny,
        }
        .above(0.0);
        if lower == Verdict::Yes {
            return Verdict::Yes;
        }
        // Proved not regular: every product of the determinant exactly 0 (no entry
        // underflowed), or the conditioning's upper bound `|r_min| / |r_max|` (each axis
        // image is the image of a unit vector, between `s_min` and `s_max` long) at most
        // `ratio`, the squares' rounding and underflow counted against it.
        let (q_min, q_max) = (q0.min(q1).min(q2), q0.max(q1).max(q2));
        let flat = size == 0.0 && !tiny_entry;
        let thin =
            ratio * ratio * q_max * (1.0 - gamma(8)) - 1e-320 > q_min * (1.0 + gamma(4)) + 1e-320;
        if flat || thin {
            Verdict::No
        } else {
            Verdict::Undecided
        }
    }

    /// Not upstream: whether this finite map is a rotation or reflection and a translation:
    /// the images of the axes unit and square to each other within `axis_tol`, which must be
    /// finite and positive.
    #[must_use]
    pub fn is_rigid(&self, axis_tol: f64) -> bool {
        let [a, b, c] = self.axes;
        axis_tol.is_finite()
            && axis_tol > 0.0
            && self.is_finite()
            && self
                .axes
                .iter()
                .all(|v| (v.length() - 1.0).abs() < axis_tol)
            && a.dot(b).abs() < axis_tol
            && b.dot(c).abs() < axis_tol
            && c.dot(a).abs() < axis_tol
    }

    /// Not upstream: whether the map keeps every size, as a turn or a mirror whose entries were
    /// rounded does (row PF7245). The one decision for all that moves by a map: the curves, the
    /// surfaces and the body's records read it here, from the map alone, so all of them scale or
    /// none does.
    ///
    /// The axes' images are square and of one length to 16 roundings, as every edit takes a
    /// similarity, and their mean length is within [`TURN_ROUNDINGS`] of one. A map along the
    /// axes (one entry in each image) has nothing rounded in it: its scale is as written, and only
    /// one of exactly 1 keeps sizes. A scale that small composed with a turn cannot be told from
    /// the turn's rounding and is taken as that.
    #[must_use]
    pub fn keeps_sizes(&self) -> bool {
        let entries = |v: &Vec3| [v.x, v.y, v.z];
        let along = |v: &Vec3| entries(v).iter().filter(|&&x| x != 0.0).count() == 1;
        if !square_and_even(&self.axes) {
            return false;
        }
        if self.axes.iter().all(along) {
            let one = |x: f64| x == 0.0 || x.abs() == 1.0;
            return self.axes.iter().flat_map(entries).all(one);
        }
        let mean = self.axes.iter().map(|v| v.length()).sum::<f64>() / 3.0;
        (mean - 1.0).abs() <= TURN_ROUNDINGS
    }

    /// Not upstream: the orientation-preserving 2D map induced on an orthonormal plane frame.
    /// Translation normal to the plane is discarded, as for an orthogonal projection.
    /// Returns none for an identity within `identity_tol`, a changed normal, or a 2D
    /// determinant differing from one by at least `tol`. The caller establishes rigidity.
    #[must_use]
    pub fn plane_motion(
        &self,
        origin: Point3,
        x: Vec3,
        y: Vec3,
        tol: f64,
        identity_tol: f64,
    ) -> Option<([[f64; 2]; 2], Vec2)> {
        let near_identity = || {
            let id = Self::IDENTITY;
            self.axes
                .into_iter()
                .chain([self.shift])
                .zip(id.axes.into_iter().chain([id.shift]))
                .all(|(a, b)| {
                    let d = a - b;
                    d.x.abs() < identity_tol && d.y.abs() < identity_tol && d.z.abs() < identity_tol
                })
        };
        if !(tol.is_finite()
            && tol > 0.0
            && identity_tol.is_finite()
            && identity_tol > 0.0
            && origin.is_finite()
            && x.is_finite()
            && y.is_finite()
            && self.is_finite())
            || near_identity()
        {
            return None;
        }
        let n = x.cross(y);
        if (self.apply_vec(n) - n).length() > tol {
            return None;
        }
        let (rx, ry) = (self.apply_vec(x), self.apply_vec(y));
        let shift = self.apply(origin) - origin;
        let a = [[rx.dot(x), ry.dot(x)], [rx.dot(y), ry.dot(y)]];
        let det = a[0][0] * a[1][1] - a[0][1] * a[1][0];
        let b = Vec2::new(shift.dot(x), shift.dot(y));
        ((det - 1.0).abs() < tol && b.x.is_finite() && b.y.is_finite()).then_some((a, b))
    }

    // ---- Maps ----

    /// Maps a point (`SmTransform::TransformPoint`): `t + p.x X' + p.y Y' + p.z Z'`, summed
    /// in that order.
    #[must_use]
    pub fn apply(&self, p: Point3) -> Point3 {
        let ([tx, ty, tz], td) = (self.axes, self.shift);
        Point3::new(
            td.x + p.x * tx.x + p.y * ty.x + p.z * tz.x,
            td.y + p.x * tx.y + p.y * ty.y + p.z * tz.y,
            td.z + p.x * tx.z + p.y * ty.z + p.z * tz.z,
        )
    }

    /// Maps a vector, ignoring translation (`SmTransform::TransformVector`).
    #[must_use]
    pub fn apply_vec(&self, v: Vec3) -> Vec3 {
        let [tx, ty, tz] = self.axes;
        Vec3::new(
            v.x * tx.x + v.y * ty.x + v.z * tz.x,
            v.x * tx.y + v.y * ty.y + v.z * tz.y,
            v.x * tx.z + v.y * ty.z + v.z * tz.z,
        )
    }

    /// Not upstream: maps a point on a line and its direction. Translation affects only the
    /// point.
    #[must_use]
    pub fn apply_line(&self, point: Point3, direction: Vec3) -> (Point3, Vec3) {
        (self.apply(point), self.apply_vec(direction))
    }

    /// Not upstream: maps an undirected axis and orients its unit direction here.
    ///
    /// # Errors
    /// Refuses a non-finite point or a direction with length at most 1e-9.
    pub fn apply_axis(
        &self,
        point: Point3,
        direction: Vec3,
    ) -> crate::error::Result<(Point3, Vec3)> {
        let (point, direction) = self.apply_line(point, direction);
        let length = direction.length();
        if !point.is_finite() || !length.is_finite() || length <= 1e-9 {
            return Err(crate::error::NumError::InvalidInput {
                operation: OP_MAPS,
                reason: crate::error::Invalid::NoFiniteAxis,
            });
        }
        Ok((point, (direction / length).canonical_axis_direction()))
    }

    /// Not upstream: the axis-aligned box around the eight corners of `b` mapped by
    /// [`Self::apply`]: it holds the exact image of every point of the box, and for a map that
    /// turns it is larger than the image itself. `None` when the image of every corner is NaN
    /// on some axis (a map with a NaN entry).
    ///
    /// Rounding: each mapped coordinate `t + x a + y b + z c` is four terms summed in order,
    /// within `gamma_4` of the sum of their sizes; the sizes' sum is itself rounded, so each
    /// side moves out by `gamma_5` of it, plus the smallest normal number for products that
    /// underflow, and then by one more double for the subtraction or addition.
    #[must_use]
    pub fn transformed_box(&self, b: Extent3d) -> Option<Extent3d> {
        use crate::certified::gamma;
        let (lo, hi) = (b.min(), b.max());
        let ([tx, ty, tz], td) = (self.axes, self.shift);
        let g = gamma(5);
        // The lower side takes only the corners' lower bounds and the upper side only their
        // upper ones. That is the hull of both, bit for bit: `e` is positive or NaN, so `down`
        // is below `up` unless one is NaN, and `down` is NaN with `up` not only when `p` and
        // `e` are both `+inf` (`up` is then `+inf`, which no minimum takes), as `up` is NaN
        // with `down` not only at `-inf`.
        let mut min = Point3::new(f64::INFINITY, f64::INFINITY, f64::INFINITY);
        let mut max = Point3::new(f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY);
        for i in 0..8 {
            let corner = Point3::new(
                if i & 1 == 0 { lo.x } else { hi.x },
                if i & 2 == 0 { lo.y } else { hi.y },
                if i & 4 == 0 { lo.z } else { hi.z },
            );
            let p = self.apply(corner);
            let size = |t: f64, a: f64, b: f64, c: f64| {
                g * (t.abs() + (corner.x * a).abs() + (corner.y * b).abs() + (corner.z * c).abs())
                    + f64::MIN_POSITIVE
            };
            let e = Vec3::new(
                size(td.x, tx.x, ty.x, tz.x),
                size(td.y, tx.y, ty.y, tz.y),
                size(td.z, tx.z, ty.z, tz.z),
            );
            let (down, up) = ((p - e).map(step_down), (p + e).map(step_up));
            min = Point3::new(min.x.min(down.x), min.y.min(down.y), min.z.min(down.z));
            max = Point3::new(max.x.max(up.x), max.y.max(up.y), max.z.max(up.z));
        }
        Some(Extent3d::from_intervals(
            Extent1d::new(min.x, max.x)?,
            Extent1d::new(min.y, max.y)?,
            Extent1d::new(min.z, max.z)?,
        ))
    }

    /// [`Self::transformed_box`] for a measurement that needs a finite answer (the pin's
    /// checked `solidcore_ops::affine::transformed_box`): the box around `b`'s eight corners
    /// moved by this map.
    ///
    /// # Errors
    /// `InvalidInput` (`NotFinite`) for a map with a number not finite, or an image that is
    /// not finite: a map that carries the box past the largest double (an entry of
    /// `f64::MAX` scaling a box that is not flat, or a translation within the box's rounding
    /// of it) has no box to measure.
    pub fn finite_box(&self, b: Extent3d) -> crate::error::Result<Extent3d> {
        let not_finite =
            || crate::error::NumError::invalid_input(OP_MAPS, crate::error::Invalid::NotFinite);
        // An `Extent3d` holds only finite numbers, so `b` is finite and an image end that is
        // not finite makes `transformed_box` `None`.
        if !self.is_finite() {
            return Err(not_finite());
        }
        self.transformed_box(b).ok_or_else(not_finite)
    }

    /// Both maps moved by the translation that takes `a`'s translation to the origin, and an
    /// upper bound on how far the rounding of `b`'s moved translation put it from the exact
    /// difference of the two translations (cad-geom `affine::recenter_pair`, pin #33107). A
    /// pair measured far from the origin is measured here, near it, where its coordinates
    /// keep their small gaps; a caller widens what it measures by the bound.
    ///
    /// Each moved map is `local * map` with `local` the translation by `0 - a`'s translation
    /// (the pin's `translation_between` and `then`), so `a`'s moved translation is exactly 0
    /// and `b`'s is each coordinate's one rounded subtraction. A coordinate's error is 0 when
    /// the subtraction is exact (equal coordinates, or one of them 0), else the larger
    /// distance from the rounded value to the ends of the one-ulp-outward enclosure of the
    /// exact difference, rounded up; the bound is the length of the three, bounded above.
    ///
    /// # Errors
    /// `InvalidInput` (`NotFinite`) for a map with a number not finite, a moved map that is
    /// not finite, or a bound that is not finite.
    pub fn recentred_pair(a: &Self, b: &Self) -> crate::error::Result<([Self; 2], f64)> {
        use crate::interval::{Ivl, norm3_upper, round_up};
        let not_finite =
            || crate::error::NumError::invalid_input(OP_MAPS, crate::error::Invalid::NotFinite);
        if !a.is_finite() || !b.is_finite() {
            return Err(not_finite());
        }
        let local = Self::translation(Vec3::ZERO - a.shift);
        let (a_local, b_local) = (local * *a, local * *b);
        if !a_local.is_finite() || !b_local.is_finite() {
            return Err(not_finite());
        }
        let coordinate_error = |first: f64, second: f64, rounded: f64| {
            if first == second || first == 0.0 || second == 0.0 {
                return 0.0;
            }
            let exact = Ivl::from(second).sub_ulp(Ivl::from(first));
            round_up((rounded - exact.lo).max(exact.hi - rounded))
        };
        let (from, to, moved) = (a.shift, b.shift, b_local.shift);
        let error = norm3_upper([
            coordinate_error(from.x, to.x, moved.x),
            coordinate_error(from.y, to.y, moved.y),
            coordinate_error(from.z, to.z, moved.z),
        ]);
        if !error.is_finite() {
            return Err(not_finite());
        }
        Ok(([a_local, b_local], error))
    }

    /// The map that undoes this one, when [`Self::is_regular`] proves it regular at ratio 0:
    /// `p = A⁻¹ (p' - t)`. With `a`, `b`, `c` the images of the axes (the columns of `A`),
    /// `A⁻¹`'s rows are `b × c`, `c × a` and `a × b` over `a · (b × c)`, its translation
    /// `-A⁻¹ t`. A mirror in a plane through the origin square to an axis is its own inverse
    /// exactly. `None` for an entry not finite, for a determinant [`Self::is_regular`] does not
    /// prove apart from 0 (nor where two axes are some 1e160 times shorter than the third), where
    /// an entry of the inverse, or a product or a sum on the way to its translation, is past the
    /// range of a double, and where the axes are so near one plane that the determinant rounds
    /// to 0 here. This is asked of the entries as computed, each with its roundings: `Some`
    /// where all of them are finite. So one whose exact value is within those roundings of the
    /// range's end can fall on either side of it.
    ///
    /// The products of three entries leave that range long before the inverse does (at a
    /// uniform scale of 1e-103 or 1e103). So a map with an entry, other than 0, outside
    /// `[2^-128, 2^128]` is inverted in numbers whose exponent has no limit (`Wide`). The
    /// switch changes no bit: inside it every number on the way is 0 or a normal double. Outside
    /// it an inverse keeps the bits of plain doubles too where the exact result of each operation
    /// on the way is 0 or in the range of the normal doubles.
    #[must_use]
    pub fn inverse(&self) -> Option<Self> {
        if !self.is_regular(0.0).is_yes() {
            return None;
        }
        let linear = if is_plain(&self.axes) {
            // perf: most maps are here. A cofactor other than 0 is between 2^-361 and 2^257,
            // the determinant 2^-594 and 2^387 unless it
            // rounds to 0, an entry of the inverse 2^-748 and 2^851.
            let [a, b, c] = self.axes;
            let (rows, s) = rows_of_inverse(a, b, c, 1.0);
            rows.map(|v| v * s)
        } else {
            self.inverse_wide()
        };
        let [p, q, r] = linear;
        let linear = Self::from_axes(
            Vec3::new(p.x, q.x, r.x),
            Vec3::new(p.y, q.y, r.y),
            Vec3::new(p.z, q.z, r.z),
            Point3::ORIGIN,
        );
        let inverse = Self {
            shift: -linear.apply_vec(self.shift),
            ..linear
        };
        // every entry is a factor in the shift, so one not finite shows there
        inverse.shift.is_finite().then_some(inverse)
    }

    /// The rows of the linear part of [`Self::inverse`] for a regular map of any size.
    #[cold]
    #[inline(never)]
    fn inverse_wide(&self) -> [Vec3; 3] {
        let wide = |v: Vec3| Vec3::from_array(v.to_array().map(|x| Wide::new(x, 0)));
        let [a, b, c] = self.axes.map(wide);
        let (rows, s) = rows_of_inverse(a, b, c, Wide::new(1.0, 0));
        rows.map(|v| Vec3::from_array(v.to_array().map(|x| x.double_of_product(s))))
    }

    /// Not upstream: how far the linear part of this map (no translation) takes the point
    /// `pivot` from where it was, as the move it adds to the map's turn about `pivot`:
    /// `pivot - apply_vec(pivot)`. A turn about the origin followed by this move is the
    /// same turn about `pivot`.
    #[must_use]
    pub fn pivot_displacement(&self, pivot: Vec3) -> Vec3 {
        pivot - self.apply_vec(pivot)
    }

    /// Not upstream: carry a plane's axes by a rigid motion, preserving its UV scales and
    /// orthogonality. Source axes square to the same dot-product rounding as the plane
    /// constructor are reconstructed as an orthogonal pair after the move. Genuinely skew
    /// axes keep their parametrisation and are mapped directly. Call this only for a rigid
    /// motion.
    ///
    /// This prevents the rounding of successive rotations from accumulating into a skew
    /// plane. It does not widen the plane constructor's rounding bound.
    ///
    /// # Errors
    /// Non-finite coordinates, axes of no length, or a degenerate mapped pair.
    pub fn rigid_plane_axes(&self, u: Vec3, v: Vec3) -> crate::error::Result<[Vec3; 2]> {
        use crate::certified::gamma;
        use crate::error::{Invalid, NumError};
        let (a, b) = (u.length(), v.length());
        if !(u.is_finite()
            && v.is_finite()
            && a > 0.0
            && b > 0.0
            && (a * b).is_finite()
            && self.is_finite())
        {
            return Err(NumError::invalid_input(OP_MAPS, Invalid::PlaneAxesOrMotion));
        }
        let (mu, mv) = (self.apply_vec(u), self.apply_vec(v));
        if !(mu.is_finite() && mv.is_finite()) {
            return Err(NumError::invalid_input(OP_MAPS, Invalid::Overflows));
        }
        if u.dot(v).abs() > gamma(3) * a * b {
            return Ok([mu, mv]);
        }
        mv.normalized()
            .ok_or(NumError::invalid_input(OP_MAPS, Invalid::ZeroLength))?;
        let [x, y, _] = mu.make_unit_ortho_vectors(Some(mv))?;
        Ok([x * a, y * b])
    }

    /// Not upstream: carry a plane given by three points through a rigid motion, returning
    /// its origin and axes. Keeping axes instead of reconstructing endpoints avoids
    /// cancellation when the plane's parametrisation is read back.
    ///
    /// # Errors
    /// Those of [`Self::rigid_plane_axes`], or a non-finite origin.
    pub fn rigid_plane_through(
        &self,
        origin: Point3,
        u: Point3,
        v: Point3,
    ) -> crate::error::Result<(Point3, [Vec3; 2])> {
        let axes = self.rigid_plane_axes(u - origin, v - origin)?;
        let origin = self.apply(origin);
        if !origin.is_finite() {
            return Err(crate::error::NumError::invalid_input(
                OP_MAPS,
                crate::error::Invalid::NotFinite,
            ));
        }
        Ok((origin, axes))
    }
}

/// `outer * inner`: `inner` first, then `outer` (`inner.ConcatTransform(outer)`,
/// `smgu_4x4Mult(inner, outer)`), with upstream's sums: each image of an axis is
/// `outer.apply_vec` of `inner`'s, the translation `outer.apply_vec(inner's) + outer's`.
/// Upstream's product also adds `0 * outer`'s translation into each entry of the linear part,
/// which makes it NaN for a translation not finite; the linear part of a composition does not
/// depend on a translation, and here it does not.
impl Mul for Affine {
    type Output = Self;
    #[allow(clippy::suspicious_arithmetic_impl)] // the translation adds: an affine product
    fn mul(self, inner: Self) -> Self {
        Self {
            axes: inner.axes.map(|a| self.apply_vec(a)),
            shift: self.apply_vec(inner.shift) + self.shift,
        }
    }
}

/// Reads upstream's row-vector 4×4 matrix (`SmTransform::m_adT`, `out = [p.x p.y p.z 1] m`):
/// rows 0 to 2 the images of the axes, row 3 the translation. Exact.
impl TryFrom<[[f64; 4]; 4]> for Affine {
    type Error = crate::error::NumError;

    /// # Errors
    /// `InvalidInput` for a fourth column other than `(0, 0, 0, 1)` (NaN included): a
    /// projective map, which an `Affine` cannot hold.
    fn try_from(m: [[f64; 4]; 4]) -> Result<Self, Self::Error> {
        let [x, y, z, t] = m;
        if !(x[3] == 0.0 && y[3] == 0.0 && z[3] == 0.0 && t[3] == 1.0) {
            return Err(crate::error::NumError::invalid_input(
                OP_MAPS,
                crate::error::Invalid::Projective,
            ));
        }
        let v = |r: [f64; 4]| Vec3::new(r[0], r[1], r[2]);
        Ok(Self::from_axes(v(x), v(y), v(z), v(t).to_point()))
    }
}

/// Writes upstream's row-vector 4×4 matrix: the inverse of the [`TryFrom`] above. Exact.
impl From<Affine> for [[f64; 4]; 4] {
    fn from(a: Affine) -> Self {
        let r = |v: Vec3, w: f64| [v.x, v.y, v.z, w];
        let [x, y, z] = a.axes;
        [r(x, 0.0), r(y, 0.0), r(z, 0.0), r(a.shift, 1.0)]
    }
}

/// Not upstream: the unit, orthogonal frame axes nearest to `x` and `y`: `x` normalized, and
/// `y` made perpendicular to it and normalized (the kernel picks a perpendicular when `y` is
/// parallel to `x` or has no length). Restores a frame carried through a rigid motion to
/// exactly unit and orthogonal axes.
///
/// # Errors
/// Non-finite coordinates or an `x` of no length.
pub fn orthonormal_frame(x: Vec3, y: Vec3) -> crate::error::Result<[Vec3; 2]> {
    if !y.is_finite() {
        return Err(crate::error::NumError::invalid_input(
            "math::orthonormal_frame",
            crate::error::Invalid::NotFinite,
        ));
    }
    let [x, y, _] = x.make_unit_ortho_vectors(Some(y))?;
    Ok([x.as_vec(), y.as_vec()])
}

/// Not upstream: plane axes `x` and `y` with each coordinate smaller than `noise` dropped,
/// each made unit again. A flat face's plane read back from a body comes tilted by rounding
/// (about 2e-15); a cut by that plane meets the face only nearly, where the same plane with
/// the rounding dropped meets it exactly. Axes with nothing to drop come back unit and
/// otherwise unchanged. `None` when a coordinate or `noise` is not finite, `noise` is
/// negative, an axis has no length once cleaned, or the cleaned axes are parallel: the
/// caller then keeps the axes it has.
#[must_use]
pub fn axis_squared_frame(x: Vec3, y: Vec3, noise: f64) -> Option<[Vec3; 2]> {
    if !(x.is_finite() && y.is_finite() && noise.is_finite() && noise >= 0.0) {
        return None;
    }
    let clean = |v: Vec3| {
        let c = |a: f64| if a.abs() < noise { 0.0 } else { a };
        Vec3::new(c(v.x), c(v.y), c(v.z))
            .normalized()
            .map(UnitVec3::as_vec)
    };
    let (x, y) = (clean(x)?, clean(y)?);
    x.cross(y).normalized()?;
    Some([x, y])
}

/// Not upstream: the corners of a parallelogram on a plane, such as a reference image pinned to
/// points of a sketch. Its bottom edge runs from `bl` to `br`; its top-left corner is
/// `top_left` when the shape may stretch, and otherwise lies `aspect` (height over
/// width) times the bottom edge's length from `bl`, square to the edge and on its left looking
/// down `normal` (a unit normal of the plane). Returns bottom-left, bottom-right, top-right and
/// top-left; `None` when the corners give no area: an edge not finite or shorter than a
/// nanometre, or the two edges within a microradian of one line.
#[must_use]
pub fn rect_of_aspect(
    bl: Point3,
    br: Point3,
    top_left: Option<Point3>,
    normal: Vec3,
    aspect: f64,
) -> Option<[Point3; 4]> {
    let along = br - bl;
    let up = match top_left {
        Some(tl) => tl - bl,
        None => normal.cross(along) * aspect,
    };
    let (width, height) = (along.length(), up.length());
    let ok = width > 1e-9
        && height > 1e-9
        && width.is_finite()
        && height.is_finite()
        && along.cross(up).length() > 1e-6 * width * height;
    if !ok {
        return None;
    }
    Some([bl, br, br + up, bl + up])
}

/// Not upstream: how a rectangle `aspect` (height over width) times as high as wide fits a frame
/// pinned at `bl`, `br` and `tl`: its width (the bottom edge's length), and whether `tl` lies off
/// the rectangle's own top-left corner, square to the bottom edge on the frame's plane, by more
/// than a millionth of (1 + its larger side): the frame stretches it. `None` when the frame gives
/// no area, as [`rect_of_aspect`] refuses it.
#[must_use]
pub fn fit_aspect(bl: Point3, br: Point3, tl: Point3, aspect: f64) -> Option<(f64, bool)> {
    let (along, up) = (br - bl, tl - bl);
    let normal = along.cross(up).normalized()?.as_vec();
    rect_of_aspect(bl, br, Some(tl), normal, aspect)?;
    let width = along.length();
    let height = width * aspect;
    let own = bl + normal.cross(along) * aspect;
    let stretched = (tl - own).length() > 1e-6 * (1.0 + width.max(height));
    Some((width, stretched))
}

/// Not upstream: a quad offset from its own plane on both sides, such as a decal drawn just off
/// the face it lies on so the face never hides it. `corners` are bottom-left, bottom-right,
/// top-right and top-left; the normal is the unit cross product of the bottom edge with the left
/// one. Returns that normal, the corners moved `lift` along it and the corners moved `lift`
/// against it; `None` for a coordinate or lift not finite, an edge too long to represent or of
/// no direction, or edges along one line (their units' cross product of no length).
#[must_use]
pub fn offset_quad(corners: [Point3; 4], lift: f64) -> Option<(Vec3, [Point3; 4], [Point3; 4])> {
    if !(corners.iter().all(|p| p.is_finite()) && lift.is_finite()) {
        return None;
    }
    let [bl, br, _, tl] = corners;
    let (u, v) = (br - bl, tl - bl);
    // Crossing the units: edges too long to cross as given still have a normal.
    let normal = u
        .normalized()?
        .cross(*v.normalized()?)
        .normalized()?
        .as_vec();
    let off = normal * lift;
    Some((normal, corners.map(|p| p + off), corners.map(|p| p - off)))
}

/// Not upstream: the point `s` along the edge `u` and `t` along the edge `v` of the
/// parallelogram with a corner at `corner`, `corner + s u + t v`, as a picture's texture
/// coordinates place a point on the quad it is drawn on.
#[must_use]
pub fn parallelogram_point(corner: Point3, u: Vec3, v: Vec3, s: f64, t: f64) -> Point3 {
    corner + u * s + v * t
}

/// Not upstream: the opposite corner of an axis-aligned rectangle, from its anchor and cursor
/// (the pin's, #22070). Width and height are full side lengths, including when the anchor is
/// the centre (`centered`). A square uses the larger cursor extent, or the single supplied
/// size; two supplied sizes take priority over `square`. A cursor coordinate equal to the
/// anchor's chooses the positive direction. A rectangle that is not a square may have a
/// collapsed extent while the cursor is still being placed. `None` for a number not finite, a
/// size not positive, overflow or a collapsed square.
#[must_use]
pub fn rectangle_corner(
    anchor: Point2,
    cursor: Point2,
    centered: bool,
    square: bool,
    width: Option<f64>,
    height: Option<f64>,
) -> Option<Point2> {
    let (ax, ay, hx, hy) = (anchor.x, anchor.y, cursor.x, cursor.y);
    if ![ax, ay, hx, hy].iter().all(|v| v.is_finite())
        || !width
            .into_iter()
            .chain(height)
            .all(|v| v.is_finite() && v > 0.0)
    {
        return None;
    }
    let (dx, dy) = (hx - ax, hy - ay);
    if !(dx.is_finite() && dy.is_finite()) {
        return None;
    }
    let scale = if centered { 0.5 } else { 1.0 };
    let (mut x, mut y) = (
        width.map_or_else(|| dx.abs(), |w| w * scale),
        height.map_or_else(|| dy.abs(), |h| h * scale),
    );
    if square && !(width.is_some() && height.is_some()) {
        let side = width.or(height).map_or_else(|| x.max(y), |s| s * scale);
        (x, y) = (side, side);
    }
    let (cx, cy) = (
        ax + if dx < 0.0 { -x } else { x },
        ay + if dy < 0.0 { -y } else { y },
    );
    (cx.is_finite() && cy.is_finite() && (!square || (cx != ax && cy != ay)))
        .then_some(Point2::new(cx, cy))
}

/// A three-point rectangle's base `b - a`, cursor offset `h - a`, the base's unit left
/// normal, its length, the exact sign of the edge and cursor's cross product (which side of
/// the edge's line the cursor is on, 0 on it) and the cursor's signed height along that normal.
struct RectangleFrame {
    edge: Vec2,
    normal: Vec2,
    length: f64,
    side: i32,
    height: f64,
}

/// The part of its two products that a height must keep to be read from them: their rounding,
/// a few units of `2^-53`, is then at most some `2^-30` of the height.
const HEIGHT_KEPT: f64 = 1.0 / (1u64 << 20) as f64;

fn rectangle_frame(a: Point2, b: Point2, h: Point2) -> Option<RectangleFrame> {
    use crate::expansion::Expansion;
    if ![a, b, h].iter().all(|p| p.x.is_finite() && p.y.is_finite()) {
        return None;
    }
    let (edge, cursor) = (b - a, h - a);
    let length = crate::fmath::hypot(edge.x, edge.y);
    if !(length.is_finite() && length > 0.0 && cursor.x.is_finite() && cursor.y.is_finite()) {
        return None;
    }
    let normal = Vec2::new(-edge.y / length, edge.x / length);
    let (along_x, along_y) = (normal.x * cursor.x, normal.y * cursor.y);
    let dot = along_x + along_y;
    // Beside the line the two products cancel and leave their rounding, and one below the normal
    // range is lost with what it would cancel. Elsewhere a few units of rounding change neither
    // the height nor its sign.
    let whole = |x: f64, of: [f64; 2]| x.abs() >= f64::MIN_POSITIVE || of.contains(&0.0);
    let kept = whole(normal.x, [edge.y, cursor.x])
        && whole(normal.y, [edge.x, cursor.y])
        && whole(along_x, [normal.x, cursor.x])
        && whole(along_y, [normal.y, cursor.y])
        && dot.abs() > HEIGHT_KEPT * (along_x.abs() + along_y.abs());
    let (side, height) = if kept {
        (if dot < 0.0 { -1 } else { 1 }, dot)
    } else {
        // Of the points as given: their differences are rounded in `edge` and `cursor`. The
        // exact product over the length has no such loss, and it is 0 on the line.
        let across = Expansion::difference(b.x, a.x)
            .mul(&Expansion::difference(h.y, a.y))
            .sub(&Expansion::difference(b.y, a.y).mul(&Expansion::difference(h.x, a.x)));
        (across.sign(), across.quotient(&Expansion::of(length)))
    };
    height.is_finite().then_some(RectangleFrame {
        edge,
        normal,
        length,
        side,
        height,
    })
}

/// Not upstream: a three-point rectangle's base length and the cursor's signed height square
/// to it (the pin's, #22070). A cursor on the base has zero height. Callers compare these
/// lengths with their own minimum sizes. `None` for a zero base, a number not finite or
/// overflowing arithmetic.
#[must_use]
pub fn rectangle_three_point_dimensions(a: Point2, b: Point2, h: Point2) -> Option<(f64, f64)> {
    rectangle_frame(a, b, h).map(|frame| (frame.length, frame.height))
}

/// Not upstream: the rectangle on the edge from `a` to `b`, with the cursor `h` choosing its
/// height square to the edge (the pin's, #22070). A square keeps the edge and uses its quarter
/// turn as the other side; otherwise the height is the cursor's projection onto the edge's
/// unit normal. The cursor chooses the side of the edge; a cursor on the edge chooses its
/// left for a square. Which side is decided by the exact sign of the edge and cursor's cross
/// product ([`Expansion`](crate::expansion::Expansion)), of the points as given: neither their
/// differences nor the edge's length round before it, so they cannot flip the square at a
/// collinear cursor, and products need not fit in a double. The same sign tells
/// whether a cursor is on the edge's line, where only a square has a height. Returns the
/// corners `[a, b, far_from_b, far_from_a]`; `None` for geometry not finite, overflowing or
/// collapsed. No unit-dependent tolerance is imposed here.
#[must_use]
pub fn rectangle_three_point(a: Point2, b: Point2, h: Point2, square: bool) -> Option<[Point2; 4]> {
    let RectangleFrame {
        edge,
        normal,
        side,
        height,
        ..
    } = rectangle_frame(a, b, h)?;
    // For a square the unnormalised quarter turn is exact when the base coordinates are.
    let off = if square {
        let sign = if side < 0 { -1.0 } else { 1.0 };
        Vec2::new(-edge.y * sign, edge.x * sign)
    } else {
        if height == 0.0 {
            return None;
        }
        Vec2::new(normal.x * height, normal.y * height)
    };
    let (far_b, far_a) = (b + off, a + off);
    let corners = [a, b, far_b, far_a];
    (corners.iter().all(|p| p.x.is_finite() && p.y.is_finite())
        && far_b != b
        && far_a != a
        && far_b != far_a)
        .then_some(corners)
}

/// Whether every entry is 0 or of a size in `[2^-128, 2^128]`.
#[inline]
fn is_plain(axes: &[Vec3; 3]) -> bool {
    const LOW: f64 = f64::from_bits((1023 - 128) << 52);
    const HIGH: f64 = f64::from_bits((1023 + 128) << 52);
    let (mut least, mut most) = (1.0_f64, 1.0_f64);
    for x in axes.iter().flat_map(|v| v.to_array()) {
        let size = x.abs();
        most = if size > most { size } else { most };
        let size = if size == 0.0 { 1.0 } else { size };
        least = if size < least { size } else { least };
    }
    least >= LOW && most <= HIGH
}

/// The rows `b × c`, `c × a` and `a × b` of the inverse of the matrix with the columns `a`,
/// `b`, `c`, and what each is to be multiplied by: the reciprocal of `a · (b × c)`.
#[inline]
fn rows_of_inverse<T>(a: Vec3<T>, b: Vec3<T>, c: Vec3<T>, one: T) -> ([Vec3<T>; 3], T)
where
    T: Copy + Add<Output = T> + Sub<Output = T> + Mul<Output = T> + Div<Output = T>,
{
    let (bc, ca, ab) = (b.cross(c), c.cross(a), a.cross(b));
    ([bc, ca, ab], one / a.dot(bc))
}

/// Why [`box_extent_along`], [`axis_along_own_axes`] and [`plane_offset_square_to`] refuse.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum AxisRefusal {
    /// A number of the map, of its inverse, of the axis or of the box is not finite.
    NotFinite,
    /// The axis has no direction (it is zero, or too short to unitize).
    ZeroAxis,
    /// The map flattens space, so it has no inverse.
    FlatMap,
}

/// `axis` (a direction in the outer frame) as the placed body's own frame sees it, unit: the
/// linear part of the inverse of `placement` applied to it, unitized.
fn own_direction(placement: &Affine, axis: Vec3) -> Result<Vec3, AxisRefusal> {
    if !placement.is_finite() || !axis.is_finite() {
        return Err(AxisRefusal::NotFinite);
    }
    let linear = Affine {
        shift: Vec3::ZERO,
        ..*placement
    };
    let inverse = linear.inverse().ok_or_else(|| {
        if linear.is_regular(0.0).is_yes() {
            AxisRefusal::NotFinite
        } else {
            AxisRefusal::FlatMap
        }
    })?;
    // The unit axis: a long one would overflow through the map, and only its direction counts.
    let axis = axis.normalized().ok_or(AxisRefusal::ZeroAxis)?;
    let own = inverse.apply_vec(*axis);
    if !own.is_finite() {
        return Err(AxisRefusal::NotFinite);
    }
    own.normalized()
        .map(UnitVec3::as_vec)
        .ok_or(AxisRefusal::ZeroAxis)
}

/// Not upstream: how far a body's box `min`..`max` (in the body's own frame), placed in the outer
/// frame by `placement`, reaches along the outer direction `axis` (any length): with `d` the unit
/// direction that `axis` is in the body's own frame, `Σ |dᵢ| |maxᵢ - minᵢ|`, the width of the
/// box's [`crate::extent3d::Extent3d::span_along`] `d` (summed as widths, so a box far from the
/// origin does not overflow on its ends). Tight when `axis` runs along one of the body's own
/// axes ([`axis_along_own_axes`]).
///
/// This is a length in the body's own frame. It is the reach in the outer frame only for a
/// `placement` that keeps lengths: a unit cube placed by a scale of 2 gives 1.
///
/// # Errors
/// [`AxisRefusal`]: a number not finite (also the box's, or an extent not finite), a zero
/// `axis`, or a `placement` that flattens space.
pub fn box_extent_along(
    min: Point3,
    max: Point3,
    placement: &Affine,
    axis: Vec3,
) -> Result<f64, AxisRefusal> {
    let own = own_direction(placement, axis)?;
    if !min.is_finite() || !max.is_finite() {
        return Err(AxisRefusal::NotFinite);
    }
    let size = max - min;
    let extent = (size.x * own.x).abs() + (size.y * own.y).abs() + (size.z * own.z).abs();
    if extent.is_finite() {
        Ok(extent)
    } else {
        Err(AxisRefusal::NotFinite)
    }
}

/// Not upstream: whether the outer direction `axis` runs along one of the own axes of a body
/// placed by `placement` (so a box of the body is tight along it): the unit direction `axis` is
/// in the body's own frame has a component of at least `1 - 1e-9` in size.
///
/// # Errors
/// [`AxisRefusal`] for a number not finite, a zero `axis`, or a `placement` that flattens space.
pub fn axis_along_own_axes(placement: &Affine, axis: Vec3) -> Result<bool, AxisRefusal> {
    let own = own_direction(placement, axis)?;
    Ok([own.x, own.y, own.z].iter().any(|c| c.abs() >= 1.0 - 1e-9))
}

/// Not upstream: where a flat face, a plane through `origin` with normal `normal` in a body's own
/// frame, cuts the outer direction `axis` once the body is placed by `placement`, if it is square
/// to it: `Some` of the offset of the placed `origin` along the unit `axis` from the outer
/// origin when the placed normal is parallel to `axis` (the unit vectors' cross product no
/// longer than `1e-9`), `None` when it is not, or when `origin` or `normal` is not finite or
/// `normal` or the placed unit normal has no direction.
///
/// `placement` moves `normal` as a vector, so the answer is right only for a `placement` that
/// keeps angles. The offset is not finite where it is too large for a double.
///
/// # Errors
/// [`AxisRefusal`] for a `placement` or `axis` with a number not finite, or a zero `axis`.
pub fn plane_offset_square_to(
    placement: &Affine,
    origin: Point3,
    normal: Vec3,
    axis: Vec3,
) -> Result<Option<f64>, AxisRefusal> {
    if !placement.is_finite() || !axis.is_finite() {
        return Err(AxisRefusal::NotFinite);
    }
    let axis = axis.normalized().ok_or(AxisRefusal::ZeroAxis)?.as_vec();
    if !origin.is_finite() || !normal.is_finite() {
        return Ok(None);
    }
    let Some(placed) = normal
        .normalized()
        .and_then(|n| placement.apply_vec(*n).normalized())
    else {
        return Ok(None);
    };
    if placed.cross(axis).length() > 1e-9 {
        return Ok(None);
    }
    Ok(Some(
        placement.apply(origin).distance_along(Point3::ORIGIN, axis),
    ))
}

/// The operation name of the refusals of [`centroid_and_mean_radius`].
const OP_CENTROID: &str = "math::centroid_and_mean_radius";

/// A point set's arithmetic centroid and mean Euclidean distance from that centroid.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PointSetSummary {
    /// The arithmetic mean of the input points.
    pub centroid: Point2,
    /// The arithmetic mean of each point's distance from `centroid`.
    pub mean_distance: f64,
}

/// Not upstream: the arithmetic centroid and mean radial distance of a non-empty point set.
///
/// # Errors
/// [`crate::error::NumError::InvalidInput`] for an empty set, a non-finite point, or a
/// non-finite intermediate or result.
pub fn centroid_and_mean_radius(points: &[Point2]) -> crate::error::Result<PointSetSummary> {
    use crate::error::{Invalid, NumError};
    if points.is_empty() {
        return Err(NumError::invalid_input(OP_CENTROID, Invalid::Empty));
    }
    if points.iter().any(|p| !p.x.is_finite() || !p.y.is_finite()) {
        return Err(NumError::invalid_input(OP_CENTROID, Invalid::NotFinite));
    }

    let (mut x, mut y) = (0.0, 0.0);
    for point in points {
        x += point.x;
        y += point.y;
        if !x.is_finite() || !y.is_finite() {
            return Err(NumError::invalid_input(OP_CENTROID, Invalid::Overflows));
        }
    }
    let count = points.len() as f64;
    let centroid = Point2::new(x / count, y / count);
    if !centroid.x.is_finite() || !centroid.y.is_finite() {
        return Err(NumError::invalid_input(OP_CENTROID, Invalid::Overflows));
    }

    let mut total_distance = 0.0;
    for point in points {
        let distance = point.distance(centroid);
        if !distance.is_finite() {
            return Err(NumError::invalid_input(OP_CENTROID, Invalid::Overflows));
        }
        total_distance += distance;
        if !total_distance.is_finite() {
            return Err(NumError::invalid_input(OP_CENTROID, Invalid::Overflows));
        }
    }
    let mean_distance = total_distance / count;
    if !mean_distance.is_finite() {
        return Err(NumError::invalid_input(OP_CENTROID, Invalid::Overflows));
    }
    Ok(PointSetSummary {
        centroid,
        mean_distance,
    })
}

/// `p · u` for a unit `u`, taken at an eighth of `p` and scaled back (exact, a power of two)
/// when a partial sum overflows: the dot of a point far out is finite while its terms' sum
/// passes `f64::MAX` on the way.
fn far_dot(p: Vec3, u: Vec3) -> f64 {
    let d = p.dot(u);
    if d.is_finite() {
        d
    } else {
        (p * 0.125).dot(u) * 8.0
    }
}

// ---- Not upstream: the 2D arithmetic of a sketch's arc snaps -------------------------------
//
// Plain `[f64; 2]` points and directions, for the applications' arc tools: the circle through
// three points, the arc a typed radius or sweep gives, the tangent arc, the perpendicular
// bisector. Each is written in the order the application wrote it, so a move changes no result.

/// `a - b`.
fn sub_2d([ax, ay]: [f64; 2], [bx, by]: [f64; 2]) -> [f64; 2] {
    [ax - bx, ay - by]
}

/// The length.
fn length_2d([x, y]: [f64; 2]) -> f64 {
    crate::fmath::hypot(x, y)
}

/// `v` turned a quarter turn counter-clockwise.
fn left_2d([x, y]: [f64; 2]) -> [f64; 2] {
    [-y, x]
}

/// Not upstream: why a 2-D arc helper has no answer. Each cause is decided exactly from the
/// input doubles (equal doubles, the exact sign of a determinant), never against a length or
/// area floor: a valid arc, however ill-conditioned, is returned with a certified bound on
/// its rounding error instead.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum ArcRefusal {
    /// An input is infinite or NaN.
    NotFinite,
    /// Two points that must differ are the same point (equal doubles).
    Coincident,
    /// The three points are on one line: `orient2d` of them is zero, exactly.
    Collinear,
    /// The direction runs along the chord, exactly: no circle through both points touches it.
    ChordAlongTangent,
    /// The direction is the zero vector.
    NoDirection,
    /// The sweep is not in `(0, 2 pi)`.
    SweepNotProper,
    /// The radius is under half the chord (or negative): no arc of it joins the ends.
    RadiusTooSmall,
    /// Neither a radius nor a sweep was given.
    NoSize,
    /// The result is beyond the doubles' range.
    Unrepresentable,
}

impl ArcRefusal {
    /// What the caller does next: [`ErrorKind::Refused`](crate::error::ErrorKind::Refused).
    #[must_use]
    pub const fn kind(&self) -> crate::error::ErrorKind {
        crate::error::ErrorKind::Refused
    }

    /// The cause's stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::NotFinite => "arc_not_finite",
            Self::Coincident => "arc_coincident",
            Self::Collinear => "arc_collinear",
            Self::ChordAlongTangent => "arc_chord_along_tangent",
            Self::NoDirection => "arc_no_direction",
            Self::SweepNotProper => "arc_sweep_not_proper",
            Self::RadiusTooSmall => "arc_radius_too_small",
            Self::NoSize => "arc_no_size",
            Self::Unrepresentable => "arc_unrepresentable",
        }
    }
}

impl core::fmt::Display for ArcRefusal {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        f.write_str(match self {
            Self::NotFinite => "an arc input is not finite",
            Self::Coincident => "two points of the arc coincide",
            Self::Collinear => "the three points are on one line",
            Self::ChordAlongTangent => "the direction runs along the chord",
            Self::NoDirection => "the direction is the zero vector",
            Self::SweepNotProper => "the sweep is not in (0, 2 pi)",
            Self::RadiusTooSmall => "the radius is under half the chord",
            Self::NoSize => "neither a radius nor a sweep was given",
            Self::Unrepresentable => "the arc is beyond the doubles' range",
        })
    }
}

impl std::error::Error for ArcRefusal {}

/// Not upstream: a point a 2-D arc helper constructs, and a certified upper bound on the
/// distance of each coordinate from the true point's (the exact construction from the input
/// doubles): a float filter's running bound (at most `2^-42` of each coordinate), or, where
/// the helper took its exact path, `2^-52` of the coordinate and the subnormals' step.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ArcPoint2 {
    /// The point.
    pub point: [f64; 2],
    /// The bound on each coordinate's error.
    pub bound: f64,
}

/// Not upstream: a circle a 2-D arc helper constructs, with certified upper bounds on the
/// errors of its centre's coordinates and of its radius against the true circle's.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ArcCircle2 {
    /// The centre.
    pub centre: [f64; 2],
    /// The radius.
    pub radius: f64,
    /// The bound on each centre coordinate's error.
    pub centre_bound: f64,
    /// The bound on the radius's error.
    pub radius_bound: f64,
}

/// Not upstream: the circle through three points and the sweep of the arc through them,
/// with a certified upper bound on the sweep's error.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ThreePointArc2 {
    /// The circle.
    pub circle: ArcCircle2,
    /// The sweep (radians, in `(0, 2 pi)`) of the arc from the first point to the second
    /// that passes through the third.
    pub sweep: f64,
    /// The bound on the sweep's error.
    pub sweep_bound: f64,
}

/// The relative error bound of a value rounded once from a double-double within a relative
/// `2^-90` or so of the exact value: half an ulp (`2^-53`) and that, taken as `2^-52`.
const ROUNDED_ONCE: f64 = f64::EPSILON;

/// The bound on a three-point sweep's error: `2 atan2(y, x)` with `y` and `x` each within a
/// relative `2^-53 + 2^-99` of the exact values (each moves the angle by at most that,
/// `|x dy - y dx| / (x^2 + y^2) <= max relative error`), `atan2` correctly rounded (half an ulp
/// of at most `pi`, `2^-52`), doubled: under `2 (2^-53 + 2^-52 + 2^-98)`, so `2^-50`.
const SWEEP_BOUND: f64 = 4.0 * f64::EPSILON;

/// The tolerance of [`is_square_to_radius_2d`]: the sine of the largest angle between the
/// direction and the tangent that still counts as square (the pin's `1e-6`; dimensionless).
pub const SQUARE_TOL: f64 = 1e-6;

/// [`ROUNDED_ONCE`] of `|v|`, plus the subnormals' absolute step (twice, for the product's
/// own rounding there).
fn rounded_once_bound(v: f64) -> f64 {
    ROUNDED_ONCE * v.abs() + 2.0 * f64::from_bits(1)
}

/// `Err(NotFinite)` unless every coordinate is finite.
fn arc_finite(points: &[[f64; 2]]) -> Result<(), ArcRefusal> {
    if points.iter().flatten().all(|v| v.is_finite()) {
        Ok(())
    } else {
        Err(ArcRefusal::NotFinite)
    }
}

/// `p - q`, exactly.
fn exact_sub_2d(p: [f64; 2], q: [f64; 2]) -> [crate::expansion::Expansion; 2] {
    use crate::expansion::Expansion as X;
    [X::difference(p[0], q[0]), X::difference(p[1], q[1])]
}

/// `|v|^2`, exactly.
fn exact_len2(v: &[crate::expansion::Expansion; 2]) -> crate::expansion::Expansion {
    let [x, y] = v;
    x.mul(x).add(&y.mul(y))
}

/// `num / den` rounded once, `Err(Unrepresentable)` beyond the doubles.
fn round_ratio(
    num: &crate::expansion::Expansion,
    den: crate::expansion::Approx,
) -> Result<f64, ArcRefusal> {
    let v = num.approx().div(den).round();
    if v.is_finite() {
        Ok(v)
    } else {
        Err(ArcRefusal::Unrepresentable)
    }
}

/// The unit roundoff, `2^-53`.
const FE_U: f64 = 0.5 * f64::EPSILON;

/// What each [`Fe`] step multiplies its bound by: it covers the rounding of the bound's own
/// arithmetic (at most six steps on positive terms, each within `2^-53` relative, so under
/// `3 EPSILON`), with room.
const FE_GROW: f64 = 1.0 + 8.0 * f64::EPSILON;

/// What each [`Fe`] step adds to its bound: sixteen of the smallest subnormal, more than the
/// absolute error of a step whose value or bound terms underflow (half that step each).
const FE_SLOP: f64 = f64::from_bits(16);

/// The largest relative error a filter returns: a filtered coordinate (or radius, or sweep)
/// whose certified bound is over `2^-42` of its value goes to the exact path instead.
const FILTER_REL: f64 = 1.0 / 4_398_046_511_104.0;

/// The absolute bound a filtered value may always have, `2^-1000` (under the difftest's
/// `1e-300`): a coordinate that is zero, or nearly, has no relative room for [`FILTER_REL`].
const FILTER_ABS: f64 = 9.332_636_185_032_189e-302;

/// A filter's value: a double `v` and a certified upper bound `e` on its distance from the
/// true value (the exact expression of the input doubles), carried through each step by
/// the standard running error analysis (each rounding within `2^-53` of its result, plus
/// [`FE_SLOP`] for underflow, the bound's own arithmetic covered by [`FE_GROW`]). A step that
/// overflows makes `v` or `e` infinite or NaN, and [`Fe::fits`] and [`Fe::sign`] then
/// decide nothing, so the caller takes the exact path.
#[derive(Clone, Copy)]
struct Fe {
    v: f64,
    e: f64,
}

impl Fe {
    /// An input double, exact.
    #[inline]
    const fn of(v: f64) -> Self {
        Self { v, e: 0.0 }
    }

    /// `v` with the bound `e` (which includes `v`'s own rounding), grown for its arithmetic.
    #[inline]
    fn grown(v: f64, e: f64) -> Self {
        Self {
            v,
            e: e * FE_GROW + FE_SLOP,
        }
    }

    #[inline]
    fn add(self, o: Self) -> Self {
        let v = self.v + o.v;
        Self::grown(v, self.e + o.e + FE_U * v.abs())
    }

    #[inline]
    fn sub(self, o: Self) -> Self {
        let v = self.v - o.v;
        Self::grown(v, self.e + o.e + FE_U * v.abs())
    }

    /// `|a b - a' b'| <= |a| e' + |b| e + e e'` for `|a - a'| <= e`, `|b - b'| <= e'`.
    #[inline]
    fn mul(self, o: Self) -> Self {
        let v = self.v * o.v;
        Self::grown(
            v,
            self.v.abs() * o.e + o.v.abs() * self.e + self.e * o.e + FE_U * v.abs(),
        )
    }

    /// `|a / b - a' / b'| <= (e + |a / b| e') / (|b| - e')` for `|b| > e'`; no bound (so no
    /// decision) otherwise.
    #[inline]
    fn div(self, o: Self) -> Self {
        let v = self.v / o.v;
        let low = (o.v.abs() - o.e) * (1.0 - 4.0 * f64::EPSILON);
        let e = if low > 0.0 {
            (self.e + v.abs() * (1.0 + 2.0 * f64::EPSILON) * o.e) / low + FE_U * v.abs()
        } else {
            f64::INFINITY
        };
        Self::grown(v, e)
    }

    /// For a true value at least zero: `|sqrt(x) - sqrt(x')| <= |x - x'| / sqrt(x)`; no bound
    /// unless `x > 0`.
    #[inline]
    fn sqrt(self) -> Self {
        let v = self.v.sqrt();
        let e = if self.v > 0.0 {
            self.e / v + FE_U * v
        } else {
            f64::INFINITY
        };
        Self::grown(v, e)
    }

    #[inline]
    const fn neg(self) -> Self {
        Self {
            v: -self.v,
            e: self.e,
        }
    }

    #[inline]
    const fn abs(self) -> Self {
        Self {
            v: self.v.abs(),
            e: self.e,
        }
    }

    /// Times a positive power of two: exact but for underflow (and overflow, which the
    /// `|v|` term makes an infinite bound, as every other step's does).
    #[inline]
    fn scale(self, p: f64) -> Self {
        let v = self.v * p;
        Self {
            v,
            e: self.e * p + FE_U * v.abs() + FE_SLOP,
        }
    }

    /// Whether the value is finite and within [`FILTER_REL`] of the true one (or within
    /// [`FILTER_ABS`]).
    #[inline]
    fn fits(self) -> bool {
        self.v.is_finite() && self.e <= (FILTER_REL * self.v.abs()).max(FILTER_ABS)
    }

    /// The true value's sign when the bound decides it (never for a true zero).
    #[inline]
    fn sign(self) -> Option<core::cmp::Ordering> {
        if self.v > self.e {
            Some(core::cmp::Ordering::Greater)
        } else if -self.v > self.e {
            Some(core::cmp::Ordering::Less)
        } else {
            None
        }
    }
}

/// `p - q` of input doubles.
#[inline]
fn fe_sub_2d(p: [f64; 2], q: [f64; 2]) -> [Fe; 2] {
    [
        Fe::of(p[0]).sub(Fe::of(q[0])),
        Fe::of(p[1]).sub(Fe::of(q[1])),
    ]
}

/// `p + q` of input doubles.
#[inline]
fn fe_add_2d(p: [f64; 2], q: [f64; 2]) -> [Fe; 2] {
    [
        Fe::of(p[0]).add(Fe::of(q[0])),
        Fe::of(p[1]).add(Fe::of(q[1])),
    ]
}

/// `|v|^2`.
#[inline]
fn fe_len2([x, y]: [Fe; 2]) -> Fe {
    x.mul(x).add(y.mul(y))
}

/// The filtered point when both coordinates fit, its bound the larger of theirs.
#[inline]
fn fitted_point([x, y]: [Fe; 2]) -> Option<ArcPoint2> {
    (x.fits() && y.fits()).then_some(ArcPoint2 {
        point: [x.v, y.v],
        bound: x.e.max(y.e),
    })
}

/// The largest input coordinate the [`Dw`] tier takes, `2^200`: its values are of degree at
/// most four in the inputs, so nothing it computes overflows.
const DW_MAX: f64 = 1.606_938_044_258_990_3e60;

/// The second filter tier, for a result the [`Fe`] filter decided but could not bound to
/// [`FILTER_REL`] (in practice a coordinate near zero against far larger inputs, where
/// `t + n / d` cancels): a double-word value `hi + lo` (normalised by `two_sum`) with a
/// certified bound `e` on its distance from the true value, carried as in [`Fe`] with the
/// rounding of each step at most `8 u^2 (|a| + |b|)` for a sum and `16 u^2 |a| |b|` for a
/// product (`u = 2^-53`; twice what the steps below can lose, derived at each), plus
/// [`FE_SLOP`] for underflow. The quotient of a construction is taken once at the end, in
/// [`Fe`], from the double-word numerator and denominator, so the cancellation happens here
/// and the division costs a few `u` of the result.
#[derive(Clone, Copy)]
struct Dw {
    hi: f64,
    lo: f64,
    e: f64,
}

/// `u^2`, `2^-106`.
const DW_U2: f64 = FE_U * FE_U;

impl Dw {
    /// `a - b` of input doubles, exact (`two_sum` does not overflow below [`DW_MAX`]).
    #[inline]
    fn diff(a: f64, b: f64) -> Self {
        let (hi, lo) = crate::eft::two_sum(a, -b);
        Self { hi, lo, e: 0.0 }
    }

    /// `a + b` of input doubles, exact.
    #[inline]
    fn sum(a: f64, b: f64) -> Self {
        let (hi, lo) = crate::eft::two_sum(a, b);
        Self { hi, lo, e: 0.0 }
    }

    /// An input double, exact.
    #[inline]
    const fn of(v: f64) -> Self {
        Self {
            hi: v,
            lo: 0.0,
            e: 0.0,
        }
    }

    /// `s + t` renormalised (exact) with the bound `e`, grown for its arithmetic.
    #[inline]
    fn grown(s: f64, t: f64, e: f64) -> Self {
        let (hi, lo) = crate::eft::two_sum(s, t);
        Self {
            hi,
            lo,
            e: e * FE_GROW + FE_SLOP,
        }
    }

    /// `(s, r) = two_sum(ah, bh)` is exact; `t = fl(fl(r + al) + bl)` rounds twice, with
    /// `|r| <= u |s|`, `|al| <= u |ah|`, `|bl| <= u |bh|` (normalised), so it loses at most
    /// `u |r + al| + u |t| <= 2.1 u^2 (|s| + |ah| + |bh|) <= 4.2 u^2 (|ah| + |bh|)`.
    #[inline]
    fn add(self, o: Self) -> Self {
        let (s, r) = crate::eft::two_sum(self.hi, o.hi);
        let t = (r + self.lo) + o.lo;
        Self::grown(
            s,
            t,
            self.e + o.e + 8.0 * DW_U2 * (self.hi.abs() + o.hi.abs()),
        )
    }

    #[inline]
    const fn neg(self) -> Self {
        Self {
            hi: -self.hi,
            lo: -self.lo,
            e: self.e,
        }
    }

    #[inline]
    fn sub(self, o: Self) -> Self {
        self.add(o.neg())
    }

    /// `(p, r) = two_prod(ah, bh)` is exact; `t = fl(r + fl(fl(ah bl) + fl(al bh)))` drops
    /// `al bl` (at most `u^2 |ah bh|`) and rounds four times, losing at most
    /// `(1 + 1 + 2 + 3) u^2 |ah bh|` (to first order), so `8 u^2 |ah bh|` in all. The true
    /// factors differ from `hi + lo` by `e`, giving the [`Fe::mul`] terms with
    /// `|hi + lo| <= |hi| (1 + u)`.
    #[inline]
    fn mul(self, o: Self) -> Self {
        let (p, r) = crate::eft::two_prod(self.hi, o.hi);
        let t = r + (self.hi * o.lo + self.lo * o.hi);
        let (a, b) = (
            self.hi.abs() * (1.0 + f64::EPSILON),
            o.hi.abs() * (1.0 + f64::EPSILON),
        );
        Self::grown(
            p,
            t,
            a * o.e + b * self.e + self.e * o.e + 16.0 * DW_U2 * self.hi.abs() * o.hi.abs(),
        )
    }

    /// The double nearest `hi + lo` (which is `hi`, normalised) as an [`Fe`]: its distance
    /// from the true value is at most `e + |lo|`.
    #[inline]
    fn to_fe(self) -> Fe {
        Fe::grown(self.hi, self.e + self.lo.abs())
    }
}

/// Whether every coordinate is at most [`DW_MAX`] in magnitude (so finite).
#[inline]
fn dw_takes(points: &[[f64; 2]]) -> bool {
    points.iter().flatten().all(|x| x.abs() <= DW_MAX)
}

/// The centre `(t d + n) / d` of three points in [`Dw`] (`a = s - t`, `b = e - t`,
/// `d = 2 a x b`, `n = (b_y |a|^2 - a_y |b|^2, a_x |b|^2 - b_x |a|^2)`), when it fits.
fn dw_circle_centre(s: [f64; 2], e: [f64; 2], t: [f64; 2]) -> Option<ArcPoint2> {
    if !dw_takes(&[s, e, t]) {
        return None;
    }
    let a = [Dw::diff(s[0], t[0]), Dw::diff(s[1], t[1])];
    let b = [Dw::diff(e[0], t[0]), Dw::diff(e[1], t[1])];
    let d = a[0].mul(b[1]).sub(a[1].mul(b[0])).mul(Dw::of(2.0));
    let a2 = a[0].mul(a[0]).add(a[1].mul(a[1]));
    let b2 = b[0].mul(b[0]).add(b[1].mul(b[1]));
    let n = [
        b[1].mul(a2).sub(a[1].mul(b2)),
        a[0].mul(b2).sub(b[0].mul(a2)),
    ];
    let fd = d.to_fe();
    let coord = |ti: f64, ni: Dw| Dw::of(ti).mul(d).add(ni).to_fe().div(fd);
    fitted_point([coord(t[0], n[0]), coord(t[1], n[1])])
}

/// [`bisector_centre_2d`]'s point `(m L + turned along) / (2 L)` in [`Dw`] (`c = end -
/// start`, `L = |c|^2`, `m = start + end`, `turned = (-c_y, c_x)`, `along = turned . (2 p -
/// m)`), when it fits.
fn dw_bisector(start: [f64; 2], end: [f64; 2], p: [f64; 2]) -> Option<ArcPoint2> {
    if !dw_takes(&[start, end, p]) {
        return None;
    }
    let c = [Dw::diff(end[0], start[0]), Dw::diff(end[1], start[1])];
    let turned = [c[1].neg(), c[0]];
    let m = [Dw::sum(start[0], end[0]), Dw::sum(start[1], end[1])];
    let two = Dw::of(2.0);
    let q = [
        Dw::of(p[0]).mul(two).sub(m[0]),
        Dw::of(p[1]).mul(two).sub(m[1]),
    ];
    let along = turned[0].mul(q[0]).add(turned[1].mul(q[1]));
    let l = c[0].mul(c[0]).add(c[1].mul(c[1]));
    let den = l.mul(two).to_fe();
    let coord = |mi: Dw, ti: Dw| mi.mul(l).add(ti.mul(along)).to_fe().div(den);
    fitted_point([coord(m[0], turned[0]), coord(m[1], turned[1])])
}

/// Not upstream: `v` made unit, `None` only for the zero vector or one not finite. Scaled by
/// its larger component first, so neither the length nor the quotients overflow or underflow;
/// each component within a couple of ulps.
#[must_use]
pub fn unit_2d(v: [f64; 2]) -> Option<[f64; 2]> {
    let [x, y] = v;
    if !(x.is_finite() && y.is_finite()) || (x == 0.0 && y == 0.0) {
        return None;
    }
    let s = x.abs().max(y.abs());
    let w = [x / s, y / s];
    let length = length_2d(w);
    Some([w[0] / length, w[1] / length])
}

/// Not upstream: the unit direction from `from` to `to`. `Coincident` exactly when they are
/// the same point: the difference of two distinct finite doubles is never zero, so every
/// other pair has a direction, however close.
///
/// # Errors
///
/// [`ArcRefusal::NotFinite`], [`ArcRefusal::Coincident`].
pub fn unit_between_2d(from: [f64; 2], to: [f64; 2]) -> Result<[f64; 2], ArcRefusal> {
    arc_finite(&[from, to])?;
    if from == to {
        return Err(ArcRefusal::Coincident);
    }
    let mut d = sub_2d(to, from);
    if !d.iter().all(|v| v.is_finite()) {
        // Halving is exact at the sizes whose difference overflows.
        d = sub_2d(to.map(|v| v * 0.5), from.map(|v| v * 0.5));
    }
    unit_2d(d).ok_or(ArcRefusal::Coincident)
}

/// Not upstream: the unit direction from `from` to `to` turned a quarter turn
/// counter-clockwise ([`unit_between_2d`]).
///
/// # Errors
///
/// As [`unit_between_2d`].
pub fn left_normal_between_2d(from: [f64; 2], to: [f64; 2]) -> Result<[f64; 2], ArcRefusal> {
    unit_between_2d(from, to).map(left_2d)
}

/// Not upstream: the middle of the shorter piece the circle about `c` of radius `|r|` is cut
/// into by a crossing `x` and its mirror image across the line from `c` towards `toward`: the
/// piece that faces `toward` when the crossings lie within a right angle of it (two pieces as
/// long included), else the one facing away. Where two circles cross, the piece of one inside
/// the other faces the other's centre (the pin's `math::shorter_piece_middle_2d`, #27724, for
/// a sketch fillet on two crossing circles).
///
/// The side is the exact sign of `(x - c) . (toward - c)`, so a crossing a hair either side of
/// the right angle picks its own piece; the pin reads that sign through the rounded unit
/// direction. The point is `c + |r| u` (or `c - |r| u`) in plain `f64`, for `u` =
/// [`unit_between_2d`]`(c, toward)`, as the pin's `along_2d` writes it.
///
/// # Errors
///
/// [`ArcRefusal::NotFinite`]; [`ArcRefusal::Coincident`] for `toward == c`;
/// [`ArcRefusal::Unrepresentable`] when the point is beyond the doubles.
pub fn shorter_piece_middle_2d(
    c: [f64; 2],
    r: f64,
    toward: [f64; 2],
    x: [f64; 2],
) -> Result<[f64; 2], ArcRefusal> {
    if !r.is_finite() {
        return Err(ArcRefusal::NotFinite);
    }
    arc_finite(&[c, toward, x])?;
    let u = unit_between_2d(c, toward)?;
    let [xx, xy] = exact_sub_2d(x, c);
    let [tx, ty] = exact_sub_2d(toward, c);
    let k = if xx.mul(&tx).add(&xy.mul(&ty)).sign() >= 0 {
        r.abs()
    } else {
        -r.abs()
    };
    let p = [c[0] + k * u[0], c[1] + k * u[1]];
    if p.iter().all(|v| v.is_finite()) {
        Ok(p)
    } else {
        Err(ArcRefusal::Unrepresentable)
    }
}

/// Not upstream: the circle through `from` and `other` that touches the direction `dir` at
/// `from` (any length: only its direction counts).
///
/// For `w = from - other` and `n = dir` turned a quarter turn counter-clockwise, the centre
/// is `from - n |w|^2 / (2 n . w)` and the radius `|n| |w|^2 / (2 |n . w|)` (`n . w` zero
/// exactly is the only refusal on the chord, so a direction a hair off the chord gives its
/// huge, valid circle). Computed in plain `f64` with a running bound on the error (a float
/// filter) and returned with that bound when `n . w`'s sign is decided and each bound is
/// within `2^-42` of its value; otherwise exactly in expansions, each result rounded once.
///
/// # Errors
///
/// [`ArcRefusal::NotFinite`]; [`ArcRefusal::NoDirection`] for a zero `dir`;
/// [`ArcRefusal::Coincident`] for `from == other`; [`ArcRefusal::ChordAlongTangent`] when
/// `dir` runs along the chord exactly; [`ArcRefusal::Unrepresentable`].
pub fn tangent_arc_centre_2d(
    from: [f64; 2],
    other: [f64; 2],
    dir: [f64; 2],
) -> Result<ArcCircle2, ArcRefusal> {
    arc_finite(&[from, other, dir])?;
    if dir == [0.0, 0.0] {
        return Err(ArcRefusal::NoDirection);
    }
    if from == other {
        return Err(ArcRefusal::Coincident);
    }
    tangent_arc_filtered(from, other, dir).map_or_else(|| tangent_arc_exact(from, other, dir), Ok)
}

/// [`tangent_arc_centre_2d`] in [`Fe`]: the centre as `from - n (|w|^2 / 2k)`, the radius
/// `|n| |w|^2 / |2k|`; `None` unless `k`'s sign is decided and every result fits.
fn tangent_arc_filtered(from: [f64; 2], other: [f64; 2], dir: [f64; 2]) -> Option<ArcCircle2> {
    let w = fe_sub_2d(from, other);
    let n = [Fe::of(-dir[1]), Fe::of(dir[0])];
    let k = n[0].mul(w[0]).add(n[1].mul(w[1]));
    k.sign()?;
    let ratio = fe_len2(w).div(k.scale(2.0));
    let centre = [
        Fe::of(from[0]).sub(n[0].mul(ratio)),
        Fe::of(from[1]).sub(n[1].mul(ratio)),
    ];
    let radius = fe_len2(n).sqrt().mul(ratio.abs());
    let [x, y] = centre;
    (x.fits() && y.fits() && radius.fits()).then_some(ArcCircle2 {
        centre: [x.v, y.v],
        radius: radius.v,
        centre_bound: x.e.max(y.e),
        radius_bound: radius.e,
    })
}

/// [`tangent_arc_centre_2d`] past its checks, exactly in expansions, each result rounded once.
fn tangent_arc_exact(
    from: [f64; 2],
    other: [f64; 2],
    dir: [f64; 2],
) -> Result<ArcCircle2, ArcRefusal> {
    use crate::expansion::Expansion as X;
    let w = exact_sub_2d(from, other);
    let n = [X::of(-dir[1]), X::of(dir[0])];
    let k = n[0].mul(&w[0]).add(&n[1].mul(&w[1]));
    if k.sign() == 0 {
        return Err(ArcRefusal::ChordAlongTangent);
    }
    let w2 = exact_len2(&w);
    let k2 = k.pow2(1);
    let k2a = k2.approx();
    let mut centre = [0.0; 2];
    for ((c, &f), ni) in centre.iter_mut().zip(&from).zip(&n) {
        *c = round_ratio(&X::of(f).mul(&k2).sub(&ni.mul(&w2)), k2a)?;
    }
    let w2a = w2.approx();
    let radius = exact_len2(&n)
        .approx()
        .mul(w2a)
        .mul(w2a)
        .div(k2a.mul(k2a))
        .sqrt()
        .round();
    if !radius.is_finite() {
        return Err(ArcRefusal::Unrepresentable);
    }
    Ok(ArcCircle2 {
        centre,
        radius,
        centre_bound: rounded_once_bound(centre[0]).max(rounded_once_bound(centre[1])),
        radius_bound: rounded_once_bound(radius),
    })
}

/// Not upstream: the point of the perpendicular bisector of the chord `start`-`end` nearest
/// `p` (the centre of the arc through both ends that has it): for `c = end - start` and
/// `m = start + end`, `(m |c|^2 + c' (c' . (2 p - m))) / (2 |c|^2)` with `c'` the chord turned
/// a quarter turn: by a float filter with its certified bound when that is within `2^-42` of
/// each coordinate, otherwise exactly in expansions and rounded once.
///
/// # Errors
///
/// [`ArcRefusal::NotFinite`], [`ArcRefusal::Coincident`] (`start == end`),
/// [`ArcRefusal::Unrepresentable`].
pub fn bisector_centre_2d(
    start: [f64; 2],
    end: [f64; 2],
    p: [f64; 2],
) -> Result<ArcPoint2, ArcRefusal> {
    arc_finite(&[start, end, p])?;
    if start == end {
        return Err(ArcRefusal::Coincident);
    }
    bisector_filtered(start, end, p).map_or_else(|| bisector_exact(start, end, p), Ok)
}

/// [`bisector_centre_2d`] in [`Fe`], as `m / 2 + c' (c' . q) / (2 |c|^2)`; `None` unless
/// both coordinates fit.
fn bisector_filtered(start: [f64; 2], end: [f64; 2], p: [f64; 2]) -> Option<ArcPoint2> {
    let c = fe_sub_2d(end, start);
    let turned = [c[1].neg(), c[0]];
    let m = fe_add_2d(start, end);
    let q = [
        Fe::of(p[0]).scale(2.0).sub(m[0]),
        Fe::of(p[1]).scale(2.0).sub(m[1]),
    ];
    let along = turned[0].mul(q[0]).add(turned[1].mul(q[1]));
    let t = along.div(fe_len2(c).scale(2.0));
    fitted_point([
        m[0].scale(0.5).add(turned[0].mul(t)),
        m[1].scale(0.5).add(turned[1].mul(t)),
    ])
    .or_else(|| dw_bisector(start, end, p))
}

/// [`bisector_centre_2d`] past its checks, exactly in expansions, rounded once.
fn bisector_exact(start: [f64; 2], end: [f64; 2], p: [f64; 2]) -> Result<ArcPoint2, ArcRefusal> {
    use crate::expansion::Expansion as X;
    let [cx, cy] = exact_sub_2d(end, start);
    let turned = [cy.neg(), cx.clone()];
    let m = [
        X::of(start[0]).add(&X::of(end[0])),
        X::of(start[1]).add(&X::of(end[1])),
    ];
    let q = [
        X::of(p[0]).pow2(1).sub(&m[0]),
        X::of(p[1]).pow2(1).sub(&m[1]),
    ];
    let along = turned[0].mul(&q[0]).add(&turned[1].mul(&q[1]));
    let c2 = exact_len2(&[cx, cy]);
    let den = c2.pow2(1).approx();
    let mut point = [0.0; 2];
    for ((v, mi), ti) in point.iter_mut().zip(&m).zip(&turned) {
        *v = round_ratio(&mi.mul(&c2).add(&ti.mul(&along)), den)?;
    }
    Ok(ArcPoint2 {
        point,
        bound: rounded_once_bound(point[0]).max(rounded_once_bound(point[1])),
    })
}

/// Not upstream: whether the direction `dir` at `p` is square to the radius from `centre`:
/// the sine of the angle between `dir` and the tangent at most [`SQUARE_TOL`], decided exactly
/// (`(dir . w)^2 <= SQUARE_TOL^2 |dir|^2 |w|^2` for `w = p - centre`: by a float filter when
/// its error bound is under the difference, otherwise in expansions). `dir` may have any
/// length.
///
/// # Errors
///
/// [`ArcRefusal::NotFinite`], [`ArcRefusal::NoDirection`] (`dir` zero),
/// [`ArcRefusal::Coincident`] (`p == centre`: no radius).
pub fn is_square_to_radius_2d(
    centre: [f64; 2],
    p: [f64; 2],
    dir: [f64; 2],
) -> Result<bool, ArcRefusal> {
    arc_finite(&[centre, p, dir])?;
    if dir == [0.0, 0.0] {
        return Err(ArcRefusal::NoDirection);
    }
    if p == centre {
        return Err(ArcRefusal::Coincident);
    }
    Ok(square_filtered(centre, p, dir).unwrap_or_else(|| square_exact(centre, p, dir)))
}

/// [`is_square_to_radius_2d`]'s difference in [`Fe`], `None` unless its sign is decided.
fn square_filtered(centre: [f64; 2], p: [f64; 2], dir: [f64; 2]) -> Option<bool> {
    let w = fe_sub_2d(p, centre);
    let d = [Fe::of(dir[0]), Fe::of(dir[1])];
    let dw = d[0].mul(w[0]).add(d[1].mul(w[1]));
    let tol = Fe::of(SQUARE_TOL);
    let room = tol.mul(tol).mul(fe_len2(d)).mul(fe_len2(w));
    room.sub(dw.mul(dw))
        .sign()
        .map(|order| order == core::cmp::Ordering::Greater)
}

/// [`is_square_to_radius_2d`]'s difference's sign in expansions.
fn square_exact(centre: [f64; 2], p: [f64; 2], dir: [f64; 2]) -> bool {
    use crate::expansion::Expansion as X;
    let w = exact_sub_2d(p, centre);
    let d = [X::of(dir[0]), X::of(dir[1])];
    let dw = d[0].mul(&w[0]).add(&d[1].mul(&w[1]));
    let tol = X::of(SQUARE_TOL);
    let room = tol.mul(&tol).mul(&exact_len2(&d)).mul(&exact_len2(&w));
    room.sub(&dw.mul(&dw)).sign() >= 0
}

/// The exact parts of the circle through `s`, `e` and `t`: `a = s - t`, `b = e - t`,
/// `cross = a x b`, `d = 2 cross`, `|a|^2`, `|b|^2`, and the centre's offset from `t` times
/// `d`, `n = (|a|^2 b - |b|^2 a)^perp`.
struct CircleParts {
    a: [crate::expansion::Expansion; 2],
    b: [crate::expansion::Expansion; 2],
    cross: crate::expansion::Expansion,
    d: crate::expansion::Expansion,
    a2: crate::expansion::Expansion,
    b2: crate::expansion::Expansion,
    n: [crate::expansion::Expansion; 2],
}

/// `Err` unless `s`, `e` and `t` are finite and distinct.
fn circle_checks(s: [f64; 2], e: [f64; 2], t: [f64; 2]) -> Result<(), ArcRefusal> {
    arc_finite(&[s, e, t])?;
    if s == e || s == t || e == t {
        return Err(ArcRefusal::Coincident);
    }
    Ok(())
}

/// [`CircleParts`] of three distinct points not on one line (`orient2d`, exactly).
fn circle_parts(s: [f64; 2], e: [f64; 2], t: [f64; 2]) -> Result<CircleParts, ArcRefusal> {
    let pt = |[x, y]: [f64; 2]| Point2::new(x, y);
    if crate::predicates::orient2d(pt(s), pt(e), pt(t)) == core::cmp::Ordering::Equal {
        return Err(ArcRefusal::Collinear);
    }
    let a = exact_sub_2d(s, t);
    let b = exact_sub_2d(e, t);
    let cross = a[0].mul(&b[1]).sub(&a[1].mul(&b[0]));
    let d = cross.pow2(1);
    let (a2, b2) = (exact_len2(&a), exact_len2(&b));
    let n = [
        b[1].mul(&a2).sub(&a[1].mul(&b2)),
        a[0].mul(&b2).sub(&b[0].mul(&a2)),
    ];
    Ok(CircleParts {
        a,
        b,
        cross,
        d,
        a2,
        b2,
        n,
    })
}

/// The centre `(t d + n) / d` of [`CircleParts`], each coordinate rounded once.
fn circle_centre(parts: &CircleParts, t: [f64; 2]) -> Result<[f64; 2], ArcRefusal> {
    use crate::expansion::Expansion as X;
    let da = parts.d.approx();
    let mut centre = [0.0; 2];
    for ((c, &ti), ni) in centre.iter_mut().zip(&t).zip(&parts.n) {
        *c = round_ratio(&X::of(ti).mul(&parts.d).add(ni), da)?;
    }
    Ok(centre)
}

/// [`CircleParts`] in [`Fe`], and the centre `t + n / d`, which fits.
struct FeCircle {
    a: [Fe; 2],
    b: [Fe; 2],
    cross: Fe,
    d: Fe,
    a2: Fe,
    b2: Fe,
    centre: ArcPoint2,
}

/// [`FeCircle`] of three distinct points, `None` unless `a x b`'s sign is decided (so the
/// points are not on one line, without `orient2d`) and the centre fits.
fn circle_filtered(s: [f64; 2], e: [f64; 2], t: [f64; 2]) -> Option<FeCircle> {
    let a = fe_sub_2d(s, t);
    let b = fe_sub_2d(e, t);
    let cross = a[0].mul(b[1]).sub(a[1].mul(b[0]));
    cross.sign()?;
    let d = cross.scale(2.0);
    let (a2, b2) = (fe_len2(a), fe_len2(b));
    let n = [
        b[1].mul(a2).sub(a[1].mul(b2)),
        a[0].mul(b2).sub(b[0].mul(a2)),
    ];
    let centre = fitted_point([Fe::of(t[0]).add(n[0].div(d)), Fe::of(t[1]).add(n[1].div(d))])
        .or_else(|| dw_circle_centre(s, e, t))?;
    Some(FeCircle {
        a,
        b,
        cross,
        d,
        a2,
        b2,
        centre,
    })
}

/// Not upstream: the centre of the circle through `a`, `b` and `c`, as
/// [`three_point_circle_2d`] has it.
///
/// # Errors
///
/// [`ArcRefusal::NotFinite`], [`ArcRefusal::Coincident`] (two of the points equal),
/// [`ArcRefusal::Collinear`] (`orient2d` zero, exactly), [`ArcRefusal::Unrepresentable`].
pub fn circumcentre_2d(a: [f64; 2], b: [f64; 2], c: [f64; 2]) -> Result<ArcPoint2, ArcRefusal> {
    circle_checks(a, b, c)?;
    if let Some(filtered) = circle_filtered(a, b, c) {
        return Ok(filtered.centre);
    }
    let point = circle_centre(&circle_parts(a, b, c)?, c)?;
    Ok(ArcPoint2 {
        point,
        bound: rounded_once_bound(point[0]).max(rounded_once_bound(point[1])),
    })
}

/// Not upstream: why [`lines_on_circle_2d`] finds no circle the lines are chords of.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum LinesOnCircleRefusal {
    /// Fewer than three lines.
    TooFewLines,
    /// The tolerance is negative or not finite.
    BadTolerance,
    /// An end is infinite or NaN.
    NotFinite,
    /// No circle passes through the three spread ends it is fitted to (two coincide, the
    /// three are on one line, or the circle is beyond the doubles' range).
    NoCircle(ArcRefusal),
    /// An end lies further from the circle than the tolerance allows.
    OffCircle,
    /// A line is longer than the radius (a sixth of the circle): corners on one circle, no arc.
    LineLongerThanRadius,
}

impl LinesOnCircleRefusal {
    /// What the caller does next: [`ErrorKind::Refused`](crate::error::ErrorKind::Refused).
    #[must_use]
    pub const fn kind(&self) -> crate::error::ErrorKind {
        crate::error::ErrorKind::Refused
    }

    /// The cause's stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::TooFewLines => "lines_on_circle_too_few_lines",
            Self::BadTolerance => "lines_on_circle_bad_tolerance",
            Self::NotFinite => "lines_on_circle_not_finite",
            Self::NoCircle(_) => "lines_on_circle_no_circle",
            Self::OffCircle => "lines_on_circle_off_circle",
            Self::LineLongerThanRadius => "lines_on_circle_line_longer_than_radius",
        }
    }
}

impl core::fmt::Display for LinesOnCircleRefusal {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::TooFewLines => f.write_str("fewer than three lines"),
            Self::BadTolerance => f.write_str("the tolerance is negative or not finite"),
            Self::NotFinite => f.write_str("an end of a line is not finite"),
            Self::NoCircle(cause) => write!(f, "no circle through the spread ends: {cause}"),
            Self::OffCircle => f.write_str("an end lies off the circle"),
            Self::LineLongerThanRadius => f.write_str("a line is longer than the radius"),
        }
    }
}

impl std::error::Error for LinesOnCircleRefusal {}

/// Not upstream (the pin's `math::lines_on_circle_2d`, called by SolidCraft through
/// `sketch_arc::lines_on_circle`): the circle the short lines `lines` (each its two ends) are
/// chords of, as a curve drawn as its chords is. The circle goes through three ends spread
/// over the lines: the first end `a`, the end `b` furthest from it, and the end furthest from
/// both, taken through [`three_point_circle_2d`] (exact where the points are ill-conditioned,
/// with its certified bounds). Every end must lie within `tol * (1 + |a - b|)` of that circle
/// (the pin's slack, scaled by the lines' span; the check is on the returned circle, whose
/// rounding is within its bounds, at most `2^-42` of its size, far under any such tolerance),
/// and no line may be longer than the radius, so that a few lines meeting at corners that lie
/// on one circle (two lines, three sides of a rectangle) are no arc.
///
/// # Errors
///
/// [`LinesOnCircleRefusal::TooFewLines`], [`LinesOnCircleRefusal::BadTolerance`],
/// [`LinesOnCircleRefusal::NotFinite`], [`LinesOnCircleRefusal::NoCircle`] (the cause from
/// [`three_point_circle_2d`]), [`LinesOnCircleRefusal::OffCircle`],
/// [`LinesOnCircleRefusal::LineLongerThanRadius`]; where the pin has `None` for each.
pub fn lines_on_circle_2d(
    lines: &[[[f64; 2]; 2]],
    tol: f64,
) -> Result<ArcCircle2, LinesOnCircleRefusal> {
    if lines.len() < 3 {
        return Err(LinesOnCircleRefusal::TooFewLines);
    }
    if !(tol.is_finite() && tol >= 0.0) {
        return Err(LinesOnCircleRefusal::BadTolerance);
    }
    let ends = || lines.iter().flatten().copied();
    if !ends().all(|[x, y]| x.is_finite() && y.is_finite()) {
        return Err(LinesOnCircleRefusal::NotFinite);
    }
    let distance = |p: [f64; 2], q: [f64; 2]| length_2d(sub_2d(p, q));
    // The last of equal maxima, as the pin's `max_by` keeps.
    let furthest = |from: &dyn Fn([f64; 2]) -> f64| {
        ends().fold(None, |best: Option<([f64; 2], f64)>, p| {
            let d = from(p);
            match best {
                Some((_, far)) if far > d => best,
                _ => Some((p, d)),
            }
        })
    };
    let Some(a) = ends().next() else {
        return Err(LinesOnCircleRefusal::TooFewLines);
    };
    let Some((b, _)) = furthest(&|p| distance(p, a)) else {
        return Err(LinesOnCircleRefusal::TooFewLines);
    };
    let Some((c, _)) = furthest(&|p| distance(p, a).min(distance(p, b))) else {
        return Err(LinesOnCircleRefusal::TooFewLines);
    };
    let circle = three_point_circle_2d(a, b, c)
        .map_err(LinesOnCircleRefusal::NoCircle)?
        .circle;
    let near = tol * (1.0 + distance(a, b));
    if !near.is_finite() {
        return Err(LinesOnCircleRefusal::NoCircle(ArcRefusal::Unrepresentable));
    }
    if !ends().all(|p| (distance(p, circle.centre) - circle.radius).abs() <= near) {
        return Err(LinesOnCircleRefusal::OffCircle);
    }
    if !lines.iter().all(|&[p, q]| distance(p, q) <= circle.radius) {
        return Err(LinesOnCircleRefusal::LineLongerThanRadius);
    }
    Ok(circle)
}

/// Not upstream: the circle through `s`, `e` and `t`: its centre, radius and the sweep
/// (radians) of the arc from `s` to `e` that passes through `t`. Refused only for points
/// that coincide or are on one line, both decided exactly (`orient2d`), or a circle beyond
/// the doubles' range: three points a hair off a line give their huge, valid circle.
///
/// For `a = s - t`, `b = e - t` and `d = 2 a x b`: the centre is
/// `(t d + (|a|^2 b - |b|^2 a)^perp) / d`; the radius is `|a| |b| |e - s| / |d|`; the sweep is
/// twice the angle at `t` away from the chord, `2 atan2(|a x b|, -(a . b))` (the inscribed
/// angle at `t` subtends the other arc), total for every such triple. Each result is first
/// computed in plain `f64` with a running bound on its error (a float filter), and returned
/// with that bound when the bound is within `2^-42` of the value; otherwise (an ill-conditioned
/// triple, or one near the doubles' limits) all of them are computed exactly from the points,
/// in expansions with unbounded exponents (`crate::expansion`), each rounded once at the end
/// (from a double-double), within `2^-52` relative (`2^-50` on the sweep) of the true circle's
/// however ill-conditioned the points (one at `1e300` beside two at `1e-300`, three nearly on
/// a line). Either way the bounds are certified. The pin computes the centre in plain `f64`
/// and the sweep as `2 asin` of the half chord over the radius, wrong by up to O(1) on such
/// points (`scx-difftest`'s `pin_defects::three_point_circle_2d`).
///
/// # Errors
///
/// As [`circumcentre_2d`].
pub fn three_point_circle_2d(
    s: [f64; 2],
    e: [f64; 2],
    t: [f64; 2],
) -> Result<ThreePointArc2, ArcRefusal> {
    circle_checks(s, e, t)?;
    three_point_filtered(s, e, t).map_or_else(|| three_point_exact(s, e, t), Ok)
}

/// [`three_point_circle_2d`] past its checks, exactly in expansions, each result rounded once.
fn three_point_exact(s: [f64; 2], e: [f64; 2], t: [f64; 2]) -> Result<ThreePointArc2, ArcRefusal> {
    let parts = circle_parts(s, e, t)?;
    let c2 = exact_len2(&exact_sub_2d(e, s));
    let da = parts.d.approx();
    let radius = parts
        .a2
        .approx()
        .mul(parts.b2.approx())
        .mul(c2.approx())
        .div(da.mul(da))
        .sqrt()
        .round();
    if !radius.is_finite() {
        return Err(ArcRefusal::Unrepresentable);
    }
    let centre = circle_centre(&parts, t)?;
    let [ax, ay] = &parts.a;
    let [bx, by] = &parts.b;
    let dot = ax.mul(bx).add(&ay.mul(by));
    let (y, x) = parts.cross.abs().approx().together(dot.neg().approx());
    Ok(ThreePointArc2 {
        circle: ArcCircle2 {
            centre,
            radius,
            centre_bound: rounded_once_bound(centre[0]).max(rounded_once_bound(centre[1])),
            radius_bound: rounded_once_bound(radius),
        },
        sweep: 2.0 * crate::fmath::atan2(y, x),
        sweep_bound: SWEEP_BOUND,
    })
}

/// [`three_point_circle_2d`] in [`Fe`]: `None` unless every result fits.
///
/// The sweep's bound: `(x, y) = (-(a . b), |a x b|)` each within its bound, their sum `delta`,
/// so the true point is within `delta` of the computed one, both above the x axis (the true
/// `y` is positive, the sign decided), and the angle between them at most
/// `asin(delta / r) <= delta / (r - delta)` for `r >= max(|x|, |y|) > delta`; `atan2`
/// correctly rounded adds half an ulp of at most `pi`, `2^-52`; doubled.
fn three_point_filtered(s: [f64; 2], e: [f64; 2], t: [f64; 2]) -> Option<ThreePointArc2> {
    let circle = circle_filtered(s, e, t)?;
    let c2 = fe_len2(fe_sub_2d(e, s));
    let radius = circle.a2.mul(circle.b2).mul(c2).sqrt().div(circle.d.abs());
    let [ax, ay] = circle.a;
    let [bx, by] = circle.b;
    let x = ax.mul(bx).add(ay.mul(by)).neg();
    let y = circle.cross.abs();
    let delta = (x.e + y.e) * FE_GROW;
    let r = x.v.abs().max(y.v);
    let room = (r - delta) * (1.0 - 4.0 * f64::EPSILON);
    if room.is_nan() || room <= 0.0 {
        return None;
    }
    let sweep = 2.0 * crate::fmath::atan2(y.v, x.v);
    let sweep_bound = 2.0 * (delta / room * FE_GROW + f64::EPSILON) * FE_GROW;
    (radius.fits() && sweep_bound <= FILTER_REL * sweep).then_some(ThreePointArc2 {
        circle: ArcCircle2 {
            centre: circle.centre.point,
            radius: radius.v,
            centre_bound: circle.centre.bound,
            radius_bound: radius.e,
        },
        sweep,
        sweep_bound,
    })
}

/// Not upstream: the third point (the middle) of the arc from `s` to `e` for the cursor `h`
/// with a radius or a sweep (radians; the sweep wins when both are given).
///
/// A sweep takes the cursor's side of the chord (`orient2d(s, e, h)`, exactly; a cursor on
/// the chord's line takes the left), and the middle is `(s + e + c' tan(sweep / 4)) / 2` for
/// the chord `c = e - s` turned a quarter turn, `c'`: total for every sweep in `(0, 2 pi)`
/// (the double nearest `2 pi` is below it), exact but for `tan`'s one rounding.
/// A radius picks, among the minor and major arcs on either side of the chord, the one
/// whose middle is nearest the cursor (the first on a tie): the middle is `r +- k` (and the
/// negations) along the unit normal from the chord's midpoint, `k = sqrt(r^2 - |c|^2 / 4)`,
/// the small one as `(|c|^2 / 4) / (r + k)` (no cancellation).
///
/// Each is first computed in plain `f64` with a running bound on its error (a float filter),
/// returned with that bound when it is within `2^-42` of each coordinate and (for a radius)
/// the nearest middle is clear of the others by more than every bound, so the choice is the
/// exact path's; otherwise in expansions, each coordinate rounded once.
///
/// # Errors
///
/// [`ArcRefusal::NotFinite`] (a point, or a radius used, not finite);
/// [`ArcRefusal::Coincident`] (`s == e`); [`ArcRefusal::SweepNotProper`];
/// [`ArcRefusal::NoSize`] (neither given); [`ArcRefusal::RadiusTooSmall`] (`4 r^2 < |c|^2`
/// exactly, or `r` negative); [`ArcRefusal::Unrepresentable`].
pub fn arc_third_point_2d(
    s: [f64; 2],
    e: [f64; 2],
    h: [f64; 2],
    radius: Option<f64>,
    sweep: Option<f64>,
) -> Result<ArcPoint2, ArcRefusal> {
    arc_finite(&[s, e, h])?;
    if s == e {
        return Err(ArcRefusal::Coincident);
    }
    if let Some(sweep) = sweep {
        if sweep.is_nan() || sweep <= 0.0 || sweep > core::f64::consts::TAU {
            return Err(ArcRefusal::SweepNotProper);
        }
        let pt = |[x, y]: [f64; 2]| Point2::new(x, y);
        let side = if crate::predicates::orient2d(pt(s), pt(e), pt(h)) == core::cmp::Ordering::Less
        {
            -1.0
        } else {
            1.0
        };
        let tan = side * crate::fmath::tan(sweep * 0.25);
        return third_by_sweep_filtered(s, e, tan)
            .map_or_else(|| third_by_sweep_exact(s, e, tan), Ok);
    }
    let r = radius.ok_or(ArcRefusal::NoSize)?;
    if !r.is_finite() {
        return Err(ArcRefusal::NotFinite);
    }
    if r < 0.0 {
        return Err(ArcRefusal::RadiusTooSmall);
    }
    third_by_radius_filtered(s, e, h, r).unwrap_or_else(|| third_by_radius_exact(s, e, h, r))
}

/// The bound on `tan`'s error: `2^-52` of it (correctly rounded, so half that) and the
/// subnormals' step.
fn tan_error(tan: f64) -> f64 {
    ROUNDED_ONCE * tan.abs() + f64::from_bits(1)
}

/// The middle for a sweep in [`Fe`], `tan`'s error carried in its bound; `None` unless both
/// coordinates fit.
fn third_by_sweep_filtered(s: [f64; 2], e: [f64; 2], tan: f64) -> Option<ArcPoint2> {
    let c = fe_sub_2d(e, s);
    let m = fe_add_2d(s, e);
    let t = Fe {
        v: tan,
        e: tan_error(tan),
    };
    fitted_point([
        m[0].sub(c[1].mul(t)).scale(0.5),
        m[1].add(c[0].mul(t)).scale(0.5),
    ])
}

/// The middle for a sweep, exactly in expansions but for `tan`, each coordinate rounded once.
fn third_by_sweep_exact(s: [f64; 2], e: [f64; 2], tan: f64) -> Result<ArcPoint2, ArcRefusal> {
    use crate::expansion::Expansion as X;
    let [cx, cy] = exact_sub_2d(e, s);
    let m = [X::of(s[0]).add(&X::of(e[0])), X::of(s[1]).add(&X::of(e[1]))];
    let c2 = exact_len2(&[cx.clone(), cy.clone()]);
    let tx = X::of(tan);
    let point = [
        m[0].sub(&cy.mul(&tx)).pow2(-1).approx().round(),
        m[1].add(&cx.mul(&tx)).pow2(-1).approx().round(),
    ];
    // tan within 2^-53 relative and the subnormals' step moves each coordinate by at
    // most |c| / 2 times that.
    let bound = rounded_once_bound(point[0]).max(rounded_once_bound(point[1]))
        + c2.approx()
            .sqrt()
            .mul(X::of(tan_error(tan)).approx())
            .round();
    if point.iter().all(|v| v.is_finite()) && bound.is_finite() {
        Ok(ArcPoint2 { point, bound })
    } else {
        Err(ArcRefusal::Unrepresentable)
    }
}

/// A filtered middle for a radius: the point, its distance from the cursor, and a bound on
/// how far the exact path's distance for the same candidate can be from the true one.
type FeCandidate = ([Fe; 2], Fe, f64);

/// The middle for a radius `r >= 0` in [`Fe`]: `Some(Err)` when `4 r^2 - |c|^2`'s sign is
/// decided negative; `None` (the exact path) when it is not decided, when a candidate is
/// not finite, when the nearest candidate's distance is not clear of every other's by more
/// than both bounds and the exact path's own errors (so both pick the same candidate), or
/// when the nearest does not fit.
fn third_by_radius_filtered(
    s: [f64; 2],
    e: [f64; 2],
    h: [f64; 2],
    r: f64,
) -> Option<Result<ArcPoint2, ArcRefusal>> {
    let c = fe_sub_2d(e, s);
    let m = fe_add_2d(s, e);
    let c2 = fe_len2(c);
    let rf = Fe::of(r);
    let k4 = rf.mul(rf).scale(4.0).sub(c2);
    if k4.sign()? == core::cmp::Ordering::Less {
        return Some(Err(ArcRefusal::RadiusTooSmall));
    }
    let k = k4.scale(0.25).sqrt();
    let big = rf.add(k);
    let small = c2.scale(0.25).div(big);
    let length = c2.sqrt();
    let unit = [c[1].neg().div(length), c[0].div(length)];
    let half = [m[0].scale(0.5), m[1].scale(0.5)];
    let candidate = |size: Fe, sign: Fe| -> FeCandidate {
        let along = size.mul(sign);
        let point = [
            half[0].add(unit[0].mul(along)),
            half[1].add(unit[1].mul(along)),
        ];
        let distance = fe_len2([point[0].sub(Fe::of(h[0])), point[1].sub(Fe::of(h[1]))]).sqrt();
        // The exact path's candidate is within 2^-52 of each coordinate and 2^-51 of size
        // of this one's true point, and its distance (a difference and a hypot, each
        // correctly rounded) within 2^-52 of it again: under 4 EPSILON of the sum.
        let reach = point[0].v.abs().max(point[1].v.abs())
            + point[0].e.max(point[1].e)
            + size.v
            + size.e
            + distance.v
            + distance.e;
        (
            point,
            distance,
            (4.0 * f64::EPSILON * reach + FE_SLOP) * FE_GROW,
        )
    };
    let (plus, minus) = (Fe::of(1.0), Fe::of(-1.0));
    // The pin's order: k + r, k - r, r - k, -k - r.
    let candidates = [
        candidate(big, plus),
        candidate(small, minus),
        candidate(small, plus),
        candidate(big, minus),
    ];
    let finite = |(point, distance, reach): &FeCandidate| {
        point.iter().all(|v| v.v.abs() < 1e307 && v.e.is_finite())
            && distance.v.is_finite()
            && distance.e.is_finite()
            && reach.is_finite()
    };
    if !candidates.iter().all(finite) {
        return None;
    }
    let (best, nearest) = candidates
        .iter()
        .enumerate()
        .reduce(|a, b| if b.1.1.v < a.1.1.v { b } else { a })?;
    let far = nearest.1.v + nearest.1.e + nearest.2;
    let clear = candidates
        .iter()
        .enumerate()
        .all(|(i, (_, distance, reach))| i == best || distance.v - distance.e - reach > far);
    if !clear {
        return None;
    }
    fitted_point(nearest.0).map(Ok)
}

/// The middle for a radius `r >= 0` exactly in expansions but for `k`, each coordinate
/// rounded once.
fn third_by_radius_exact(
    s: [f64; 2],
    e: [f64; 2],
    h: [f64; 2],
    r: f64,
) -> Result<ArcPoint2, ArcRefusal> {
    use crate::expansion::Expansion as X;
    let [cx, cy] = exact_sub_2d(e, s);
    let m = [X::of(s[0]).add(&X::of(e[0])), X::of(s[1]).add(&X::of(e[1]))];
    let c2 = exact_len2(&[cx.clone(), cy.clone()]);
    let rx = X::of(r);
    // 4 k^2 = 4 r^2 - |c|^2
    let k4 = rx.mul(&rx).pow2(2).sub(&c2);
    if k4.sign() < 0 {
        return Err(ArcRefusal::RadiusTooSmall);
    }
    let k = k4.pow2(-2).approx().sqrt().round();
    let big = rx.add(&X::of(k)).approx();
    let small = c2.pow2(-2).approx().div(big);
    let length = c2.approx().sqrt();
    // Half the offset along the chord turned a quarter turn, c' (offset / |c|), and the
    // middle at half scale, so no step overflows unless the middle does: the offset is
    // within 2^-52 |offset| of the true one (k's rounding and the quotient's), each half
    // coordinate is rounded once, and doubling is exact.
    let half = X::of(0.5).approx();
    let turned = [cy.neg().approx(), cx.approx()];
    let error = X::of(2.0 * ROUNDED_ONCE).approx();
    // The pin's order: k + r, k - r, r - k, -k - r.
    [(big, 1.0), (small, -1.0), (small, 1.0), (big, -1.0)]
        .into_iter()
        .filter_map(|(size, sign)| {
            let mut point = [0.0; 2];
            for ((v, mi), ti) in point.iter_mut().zip(&m).zip(turned) {
                let offset = sign * ti.mul(size).div(length).mul(half).round();
                if !offset.is_finite() {
                    return None;
                }
                *v = 2.0 * mi.pow2(-2).add(&X::of(offset)).approx().round();
            }
            let bound = rounded_once_bound(point[0]).max(rounded_once_bound(point[1]))
                + size.mul(error).round();
            (point.iter().all(|v| v.is_finite()) && bound.is_finite())
                .then_some(ArcPoint2 { point, bound })
        })
        .min_by(|x, y| length_2d(sub_2d(x.point, h)).total_cmp(&length_2d(sub_2d(y.point, h))))
        .ok_or(ArcRefusal::Unrepresentable)
}

/// [`f64::next_up`], bit for bit, tested with float comparisons. std tests the bits as 64-bit
/// integers, and baseline x86-64 (SSE2) has no 64-bit integer equality on vectors: each test
/// becomes three or four instructions per pair of lanes, which made [`Affine::transformed_box`]
/// a third slower (1,372 to 1,859 instructions a box). For `x` neither NaN nor `+inf`, the
/// float tests decide the same cases as std's bit tests: `x == 0.0` holds for both zeros,
/// `x > 0.0` for the positive bits, and the rest are negative and nonzero.
#[inline]
fn step_up(x: f64) -> f64 {
    if x.is_nan() || x == f64::INFINITY {
        x
    } else if x == 0.0 {
        f64::from_bits(1)
    } else if x > 0.0 {
        f64::from_bits(x.to_bits() + 1)
    } else {
        f64::from_bits(x.to_bits() - 1)
    }
}

/// [`f64::next_down`], bit for bit, by [`step_up`]'s float tests: `-step_up(-x)`, NaN
/// returned as is.
#[inline]
fn step_down(x: f64) -> f64 {
    if x.is_nan() { x } else { -step_up(-x) }
}

#[cfg(test)]
mod tests {
    fn q(x: f64, y: f64) -> Point2 {
        Point2::new(x, y)
    }

    #[test]
    fn square_rectangle_corners_keep_the_cursor_quadrant_and_the_larger_extent() {
        for (cursor, corner) in [
            (q(4.0, 2.0), q(4.0, 4.0)),
            (q(-4.0, 2.0), q(-4.0, 4.0)),
            (q(-4.0, -2.0), q(-4.0, -4.0)),
            (q(4.0, -2.0), q(4.0, -4.0)),
            (q(0.0, -2.0), q(2.0, -2.0)),
        ] {
            assert_eq!(
                rectangle_corner(Point2::ORIGIN, cursor, false, true, None, None),
                Some(corner)
            );
        }
        assert_eq!(
            rectangle_corner(q(10.0, 20.0), q(14.0, 22.0), false, false, None, None),
            Some(q(14.0, 22.0))
        );
    }

    #[test]
    fn one_typed_side_defines_the_square_and_two_sizes_take_priority() {
        let o = Point2::ORIGIN;
        let (a, h) = (q(10.0, 20.0), q(14.0, 18.0));
        assert_eq!(
            rectangle_corner(o, q(20.0, 0.0), false, false, Some(10.0), None),
            Some(q(10.0, 0.0))
        );
        assert_eq!(
            rectangle_corner(o, q(20.0, 0.0), true, false, Some(10.0), None),
            Some(q(5.0, 0.0))
        );
        assert_eq!(
            rectangle_corner(o, q(0.0, 20.0), false, false, None, Some(10.0)),
            Some(q(0.0, 10.0))
        );
        assert_eq!(
            rectangle_corner(a, h, false, true, Some(6.0), None),
            Some(q(16.0, 14.0))
        );
        assert_eq!(
            rectangle_corner(a, h, true, true, None, Some(6.0)),
            Some(q(13.0, 17.0))
        );
        assert_eq!(
            rectangle_corner(a, h, false, true, Some(6.0), Some(8.0)),
            Some(q(16.0, 12.0))
        );
        assert_eq!(
            rectangle_corner(a, h, true, true, Some(6.0), Some(8.0)),
            Some(q(13.0, 16.0))
        );
    }

    #[test]
    fn three_point_squares_keep_the_base_and_choose_the_cursors_side() {
        // A (3,4) base has length 5; its left quarter turn is (-4,3), also length 5.
        let (a, b) = (Point2::ORIGIN, q(3.0, 4.0));
        let left = Some([a, b, q(-1.0, 7.0), q(-4.0, 3.0)]);
        assert_eq!(rectangle_three_point(a, b, q(-8.0, 6.0), true), left);
        assert_eq!(
            rectangle_three_point(a, b, q(8.0, -6.0), true),
            Some([a, b, q(7.0, 1.0), q(4.0, -3.0)])
        );
        assert_eq!(rectangle_three_point(a, b, a, true), left);
        assert_eq!(rectangle_three_point(a, b, b, true), left);
        // The cursor is 10 from a horizontal base; its along-edge component is discarded.
        assert_eq!(
            rectangle_three_point(q(2.0, 3.0), q(7.0, 3.0), q(20.0, -7.0), false),
            Some([q(2.0, 3.0), q(7.0, 3.0), q(7.0, -7.0), q(2.0, -7.0)])
        );
    }

    #[test]
    fn three_point_squares_keep_the_cursors_side_across_product_ranges() {
        let (o, one) = (Point2::ORIGIN, q(1.0, 1.0));
        // (1,1) crossed with (tiny,1) is positive: the left quarter turn is (-1,1).
        for tiny in [1e-300, f64::from_bits(1)] {
            assert_eq!(
                rectangle_three_point(o, one, q(tiny, 1.0), true),
                Some([o, one, q(0.0, 2.0), q(-1.0, 1.0)])
            );
            assert_eq!(
                rectangle_three_point(o, one, q(1.0, tiny), true),
                Some([o, one, q(2.0, 0.0), q(1.0, -1.0)])
            );
        }
        // The cross product overflows, but the square's represented corners stay finite.
        assert_eq!(
            rectangle_three_point(o, q(1e150, 1e150), q(1e200, 0.0), true),
            Some([o, q(1e150, 1e150), q(2e150, 0.0), q(1e150, -1e150)])
        );
        // The products round to the same double, but (1+e)(1-e)-1 is exactly -e^2.
        let e = f64::EPSILON;
        assert_eq!(
            rectangle_three_point(o, q(1.0 + e, 1.0), q(1.0, 1.0 - e), true),
            Some([o, q(1.0 + e, 1.0), q(2.0 + e, -e), q(1.0, -1.0 - e)])
        );
    }

    #[test]
    fn three_point_rectangle_dimensions_keep_the_signed_cursor_height() {
        let o = Point2::ORIGIN;
        // The 3-4-5 base has unit left normal (-4/5,3/5): dot((-4/5,3/5),(-8,6))=10.
        assert_eq!(
            rectangle_three_point_dimensions(o, q(3.0, 4.0), q(-8.0, 6.0)),
            Some((5.0, 10.0))
        );
        assert_eq!(
            rectangle_three_point_dimensions(o, q(3.0, 4.0), q(8.0, -6.0)),
            Some((5.0, -10.0))
        );
        assert_eq!(
            rectangle_three_point_dimensions(o, q(5.0, 0.0), q(3.0, 0.0)),
            Some((5.0, 0.0))
        );
        assert_eq!(rectangle_three_point_dimensions(o, o, q(3.0, 0.0)), None);
        assert_eq!(
            rectangle_three_point_dimensions(o, q(5.0, 0.0), q(f64::NAN, 0.0)),
            None
        );
    }

    /// The pin's `rectangle_construction_refuses_bad_numbers_and_collapsed_geometry`
    /// (#22070): numbers not finite, sizes not positive, a collapsed square or base, a cursor
    /// on the base of a plain rectangle and corners that overflow or round onto each other
    /// give no rectangle.
    #[test]
    fn rectangle_construction_refuses_bad_numbers_and_collapsed_geometry() {
        let (o, one) = (Point2::ORIGIN, q(1.0, 1.0));
        for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            assert_eq!(
                rectangle_corner(o, q(bad, 1.0), false, true, None, None),
                None
            );
            assert_eq!(rectangle_corner(o, one, false, true, Some(bad), None), None);
            assert_eq!(
                rectangle_three_point(o, q(1.0, 0.0), q(bad, 1.0), true),
                None
            );
        }
        for bad in [0.0, -1.0] {
            assert_eq!(rectangle_corner(o, one, false, true, None, Some(bad)), None);
        }
        assert_eq!(rectangle_corner(o, o, false, true, None, None), None);
        assert_eq!(rectangle_three_point(o, o, one, true), None);
        assert_eq!(
            rectangle_three_point(o, q(1.0, 0.0), q(2.0, 0.0), false),
            None
        );
        // On the base's line, where the unit normal's rounding gives a height that is not 0.
        assert_eq!(
            rectangle_three_point(o, q(1.0, 3.0), q(3.0, 9.0), false),
            None
        );
        let (_, height) = rectangle_three_point_dimensions(o, q(1.0, 3.0), q(3.0, 9.0)).unwrap();
        assert_eq!(height, 0.0);
        // The points decide, not their differences, which round. All on `y = 3 x`: no height,
        // and the square on the left.
        let u = (1_u64 << 36) as f64;
        let b = q(u, 3.0 * u);
        let on = q(-0.5 * f64::EPSILON * u, -1.5 * f64::EPSILON * u);
        let h = q(2.0 * u, 6.0 * u);
        let (_, height) = rectangle_three_point_dimensions(on, b, h).unwrap();
        assert_eq!(height, 0.0);
        assert_eq!(rectangle_three_point(on, b, h, false), None);
        let [_, _, c, _] = rectangle_three_point(on, b, h, true).unwrap();
        assert!(c.x < b.x && c.y > b.y);
        // Off it by 6.1e-5, where both differences are on it. The height is the exact product
        // over the length; mirrored, it changes its sign and the square its side.
        let off = q(
            -1.110_223_024_625_156_5e-16 * u,
            1.350_442_217_560_132e-16 * u,
        );
        let h = q(7.0 * u, 21.0 * u);
        let want = 6.103_515_625e-5;
        for m in [1.0, -1.0] {
            let [off, b, h] = [off, b, h].map(|p| q(m * p.x, p.y));
            let (_, height) = rectangle_three_point_dimensions(off, b, h).unwrap();
            assert!((height - m * want).abs() < 1e-15 * want, "{height:e}");
            assert!(rectangle_three_point(off, b, h, false).is_some());
            let [_, _, c, _] = rectangle_three_point(off, b, h, true).unwrap();
            assert!(m * c.x < m * b.x, "{c:?}");
        }
        // A base so near an axis that a coordinate of its unit normal is below every double:
        // on its line there is no height, and beside it the lost coordinate decides the side.
        let b = q(crate::fmath::powi(2.0, 1000), crate::fmath::powi(2.0, -100));
        for (m, n) in [(1.0, 1.0), (-1.0, 1.0), (1.0, -1.0), (-1.0, -1.0)] {
            for swap in [false, true] {
                let at = |x: f64, y: f64| {
                    let (x, y) = (m * x, n * y);
                    if swap { q(y, x) } else { q(x, y) }
                };
                let turned = if swap { -m * n } else { m * n };
                let base = at(b.x, b.y);
                for k in [2.0, 0.5, -1.0] {
                    let on = at(k * b.x, k * b.y);
                    let (_, height) = rectangle_three_point_dimensions(o, base, on).unwrap();
                    assert_eq!(height, 0.0, "{base:?} {k}");
                    assert_eq!(rectangle_three_point(o, base, on, false), None);
                }
                // half as high as the base, and twice: below its line and above it
                for (k, want) in [(0.5, -0.5 * b.y), (2.0, b.y)] {
                    let off = at(b.x, k * b.y);
                    let (_, height) = rectangle_three_point_dimensions(o, base, off).unwrap();
                    assert_eq!(height, turned * want, "{base:?} {k}");
                    let [_, _, c, d] = rectangle_three_point(o, base, off, false).unwrap();
                    assert_eq!((c, d), (off, at(0.0, want)), "{base:?} {k}");
                }
            }
        }
        // Far too small for its cross product to be a double, and still a rectangle.
        let tiny = 1e-200;
        assert!(rectangle_three_point(o, q(tiny, 0.0), q(0.0, tiny), false).is_some());
        assert_eq!(
            rectangle_corner(q(f64::MAX, 0.0), q(-f64::MAX, 1.0), false, true, None, None),
            None
        );
        assert_eq!(
            rectangle_three_point(q(f64::MAX, 0.0), q(-f64::MAX, 0.0), q(0.0, 1.0), true),
            None
        );
        assert_eq!(
            rectangle_three_point(o, q(f64::MAX, f64::MAX), q(-f64::MAX, f64::MAX), true),
            None
        );
        assert_eq!(rectangle_three_point(o, one, q(-1e20, 1e20), false), None);
    }

    #[test]
    fn det3_is_the_integer_determinant() {
        // Small integer entries: every product and sum is exact, so `det3` must equal the
        // determinant computed in integers, whatever the order of its terms. The fourth
        // column is ignored.
        let mut seed = 0x9e37_79b9_7f4a_7c15_u64;
        let mut next = || {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            (seed % 41) as i64 - 20
        };
        for _ in 0..2000 {
            let a: [[i64; 4]; 3] = core::array::from_fn(|_| core::array::from_fn(|_| next()));
            let exact = a[0][0] * (a[1][1] * a[2][2] - a[1][2] * a[2][1])
                - a[0][1] * (a[1][0] * a[2][2] - a[1][2] * a[2][0])
                + a[0][2] * (a[1][0] * a[2][1] - a[1][1] * a[2][0]);
            let m = a.map(|r| r.map(|x| x as f64));
            assert_eq!(det3(&m), exact as f64, "{a:?}");
        }
        let id = [
            [1.0, 0.0, 0.0, 9.0],
            [0.0, 1.0, 0.0, 9.0],
            [0.0, 0.0, 1.0, 9.0],
        ];
        assert_eq!(det3(&id), 1.0);
        let swapped = [
            [0.0, 1.0, 0.0, 0.0],
            [1.0, 0.0, 0.0, 0.0],
            [0.0, 0.0, 1.0, 0.0],
        ];
        assert_eq!(det3(&swapped), -1.0);
        let singular = [
            [1.0, 2.0, 3.0, 0.0],
            [2.0, 4.0, 6.0, 0.0],
            [7.0, 8.0, 9.0, 0.0],
        ];
        assert_eq!(det3(&singular), 0.0);
    }

    use super::*;

    /// Rounding below `noise` along a world axis is dropped and the axes come back unit; a plane
    /// tilted for real, and one with nothing to drop, keep their axes; parallel, empty or
    /// non-finite axes and a bad `noise` give `None`.
    #[test]
    fn an_axis_squared_frame_drops_only_the_rounding() {
        let tilted = axis_squared_frame(
            Vec3::new(1.0, 2e-15, 0.0),
            Vec3::new(-3e-16, 1.0, 1e-15),
            1e-12,
        );
        assert_eq!(tilted, Some([Vec3::X, Vec3::Y]));
        let (s, c) = (crate::fmath::sin(0.3), crate::fmath::cos(0.3));
        let real = [Vec3::new(c, s, 0.0), Vec3::new(-s, c, 0.0)];
        assert_eq!(axis_squared_frame(real[0], real[1], 1e-12), Some(real));
        assert_eq!(
            axis_squared_frame(Vec3::X, Vec3::new(1.0, 1e-15, 0.0), 1e-12),
            None,
            "parallel once cleaned"
        );
        assert_eq!(
            axis_squared_frame(Vec3::new(1e-13, 0.0, 0.0), Vec3::Y, 1e-12),
            None,
            "no length once cleaned"
        );
        assert_eq!(
            axis_squared_frame(Vec3::new(f64::NAN, 0.0, 0.0), Vec3::Y, 1e-12),
            None
        );
        for noise in [-1.0, f64::INFINITY, f64::NAN] {
            assert_eq!(axis_squared_frame(Vec3::X, Vec3::Y, noise), None);
        }
    }

    /// A turn, a mirror and a few of them composed keep sizes; a scale written along the axes is
    /// that scale however small, and a scaled turn is one past the turn's own rounding.
    /// A map's columns are told square and of one length at every size alike: three rounded ones of
    /// a turn are, and are not once two of them lean or one is longer.
    #[test]
    fn square_and_even_is_told_at_any_size() {
        let turn = Affine::rotation(Point3::ORIGIN, Vec3::new(0.3, -0.5, 0.8), 0.74).unwrap();
        let [x, y, z] = [turn.x_axis(), turn.y_axis(), turn.z_axis()];
        let c = core::f64::consts::FRAC_1_SQRT_2;
        let uneven = [
            Vec3::new(1.5 * c, -c, 0.0),
            Vec3::new(1.5 * c, c, 0.0),
            Vec3::Z,
        ];
        let sizes = [
            1e-300, 1e-170, 1e-162, 1e-155, 1e-120, 1e-3, 1.0, 1e6, 1e150, 1e153, 1e154, 1.3e154,
            1e160, 1e300,
        ];
        for k in sizes {
            assert!(square_and_even(&[x * k, y * k, z * k]), "{k:e}");
            assert!(!square_and_even(&uneven.map(|v| v * k)), "{k:e}");
            assert!(!square_and_even(&[x * k, y * k, z * (3.0 * k)]), "{k:e}");
            assert!(!square_and_even(&[x * k, (y + x * 1e-9) * k]), "{k:e}");
        }
        for k in [1e-119, 1e-3, 1.0, 1e6, 1e150] {
            assert_eq!(square_range(&[x * k, Vec3::ZERO]), 1.0, "{k:e}");
        }
        assert_eq!(square_range(&[Vec3::ZERO]) * 0.0, 0.0);
    }

    #[test]
    fn a_turn_keeps_sizes_and_a_scale_does_not() {
        let o = Point3::ORIGIN;
        let turn = |i: u32| {
            let t = f64::from(i);
            let axis = Vec3::new(
                crate::fmath::sin(1.7 * t),
                crate::fmath::cos(2.3 * t),
                crate::fmath::sin(0.9 * t) + 0.2,
            );
            Affine::rotation(o, axis, 0.063 * t + 0.1).unwrap()
        };
        let scale = |n: f64| Affine::uniform_scaling(o, 1.0 + n * f64::EPSILON).unwrap();
        assert!(Affine::IDENTITY.keeps_sizes());
        assert!(Affine::uniform_scaling(o, -1.0).unwrap().keeps_sizes());
        let flip = Affine::reflection(o, Vec3::new(1.0, 2.0, 3.0)).unwrap();
        for i in 0..2000 {
            let a = turn(i);
            assert!(a.keeps_sizes(), "turn {i}");
            assert!((flip * a).keeps_sizes(), "mirrored turn {i}");
            assert!((turn(i + 7) * a).keeps_sizes(), "two turns {i}");
            assert!(!(a * scale(12.0)).keeps_sizes(), "scaled turn {i}");
        }
        for n in [-16.0, -0.5, 1.0, 2.0, 4.0, 12.0, 16.0, 17.0, 1e6] {
            assert!(!scale(n).keeps_sizes(), "{n}");
        }
        let shear = Affine::from_axes(Vec3::X, Vec3::new(1e-9, 1.0, 0.0), Vec3::Z, o);
        assert!(!shear.keeps_sizes());
        assert!(!Affine::from_axes(Vec3::X * f64::NAN, Vec3::Y, Vec3::Z, o).keeps_sizes());
    }

    #[test]
    fn rigid_maps_include_reflections_but_reject_scale_shear_and_hostile_entries() {
        let rigid = |m: Affine| m.is_rigid(1e-6);
        assert!(rigid(Affine::IDENTITY));
        assert!(rigid(Affine::translation(Vec3::new(3.0, -4.0, 5.0))));
        assert!(rigid(
            Affine::rotation(Point3::ORIGIN, Vec3::Z, 0.7).unwrap()
        ));
        assert!(rigid(Affine::reflection(Point3::ORIGIN, Vec3::X).unwrap()));
        for (row, col, value) in [
            (0, 0, 2.0),
            (1, 0, 0.01),
            (3, 0, f64::INFINITY),
            (2, 1, f64::NAN),
        ] {
            let m = with_entry(Affine::IDENTITY, row, col, value);
            assert!(!rigid(m), "{row} {col} {value}");
        }
        assert!(!Affine::IDENTITY.is_rigid(f64::NAN));
        assert!(!Affine::IDENTITY.is_rigid(0.0));
    }

    #[test]
    fn plane_motion_uses_the_plane_origin_and_axes_and_rejects_tilts_and_reflections() {
        // Plane normal X, with local axes Y and Z, away from the world origin.
        // A quarter turn about X maps (10, 20, 30) to (10, -30, 20).
        let origin = Point3::new(10.0, 20.0, 30.0);
        let motion = |m: Affine| m.plane_motion(origin, Vec3::Y, Vec3::Z, 1e-9, 1e-12);
        let turn = Affine::from_axes(Vec3::X, Vec3::Z, -Vec3::Y, Point3::ORIGIN);
        let (a, b) = motion(turn).unwrap();
        assert_eq!(a, [[0.0, -1.0], [1.0, 0.0]]);
        assert_eq!(b, Vec2::new(-50.0, -10.0));
        assert!(motion(Affine::IDENTITY).is_none());
        assert!(motion(Affine::rotation(Point3::ORIGIN, Vec3::Y, 0.2).unwrap()).is_none());
        assert!(motion(Affine::reflection(Point3::ORIGIN, Vec3::Y).unwrap()).is_none());
        // A normal displacement leaves every projected coordinate unchanged.
        let (a, b) = motion(Affine::translation(Vec3::X * 5.0)).unwrap();
        assert_eq!(a, [[1.0, 0.0], [0.0, 1.0]]);
        assert_eq!(b, Vec2::ZERO);
        assert!(motion(Affine::translation(Vec3::new(f64::NAN, 0.0, 0.0))).is_none());
    }

    /// `a` with upstream's matrix entry `[row][col]` (row-vector, `col` below 3) set to `value`.
    fn with_entry(a: Affine, row: usize, col: usize, value: f64) -> Affine {
        let mut m: [[f64; 4]; 4] = a.into();
        m[row][col] = value;
        Affine::try_from(m).unwrap()
    }

    #[test]
    fn upstream_matrices_read_back_exactly_and_a_projective_one_is_refused() {
        let m = [
            [2.0, 0.0, 0.0, 0.0],
            [1.0, -1.0, 0.0, 0.0],
            [0.0, 0.0, 1.0, 0.0],
            [10.0, 20.0, 30.0, 1.0],
        ];
        let map = Affine::try_from(m).unwrap();
        assert_eq!(<[[f64; 4]; 4]>::from(map), m);
        assert_eq!(
            map.apply(Point3::new(1.0, 2.0, 3.0)),
            Point3::new(14.0, 18.0, 33.0)
        );
        assert_eq!(map.x_axis(), Vec3::new(2.0, 0.0, 0.0));
        assert_eq!(map.translation_part(), Vec3::new(10.0, 20.0, 30.0));
        for (row, value) in [(0, 1.0), (1, 1e-300), (2, f64::NAN), (3, 0.0), (3, 2.0)] {
            let mut p = m;
            p[row][3] = value;
            assert!(matches!(
                Affine::try_from(p),
                Err(crate::error::NumError::InvalidInput { operation, .. }) if operation == OP_MAPS
            ));
        }
    }

    #[test]
    fn steps_are_std_next_up_and_next_down() {
        let tiny = f64::from_bits(1);
        let special = [
            0.0,
            -0.0,
            tiny,
            -tiny,
            1.0,
            -1.0,
            f64::MIN_POSITIVE,
            -f64::MIN_POSITIVE,
            f64::MAX,
            -f64::MAX,
            f64::INFINITY,
            f64::NEG_INFINITY,
            f64::NAN,
            -f64::NAN,
            f64::from_bits(0x7ff8_0000_dead_beef),
        ];
        let mut state = 0x9e37_79b9_7f4a_7c15_u64;
        let random = (0..100_000).map(|_| {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            f64::from_bits(state)
        });
        for x in special.into_iter().chain(random) {
            assert_eq!(step_up(x).to_bits(), x.next_up().to_bits(), "{x:e}");
            assert_eq!(step_down(x).to_bits(), x.next_down().to_bits(), "{x:e}");
        }
    }

    #[test]
    fn transformed_box_holds_its_moved_corners() {
        // A quarter turn about z, then a move by (10, 20, 30): x goes to y, y to -x.
        let map = Affine::from_axes(Vec3::Y, -Vec3::X, Vec3::Z, Point3::new(10.0, 20.0, 30.0));
        let b = Extent3d::spanning(Point3::new(0.0, 0.0, 0.0), Point3::new(1.0, 2.0, 3.0)).unwrap();
        let image = map.transformed_box(b).unwrap();
        let (lo, hi) = (image.min(), image.max());
        let (want_lo, want_hi) = (Point3::new(8.0, 20.0, 30.0), Point3::new(10.0, 21.0, 33.0));
        for (got, want, out) in [
            (lo.x, want_lo.x, -1.0),
            (lo.y, want_lo.y, -1.0),
            (lo.z, want_lo.z, -1.0),
            (hi.x, want_hi.x, 1.0),
            (hi.y, want_hi.y, 1.0),
            (hi.z, want_hi.z, 1.0),
        ] {
            // outside the exact image, by no more than its rounding
            assert!((got - want) * out > 0.0 && (got - want).abs() < 1e-13);
        }
        // 1 + 2^-53 rounds to 1: the box still holds it.
        let tiny = crate::fmath::powi(2.0, -53);
        let shift = Affine::translation(Vec3::new(1.0, 0.0, 0.0));
        let p = Point3::new(tiny, 0.0, 0.0);
        let image = shift
            .transformed_box(Extent3d::from_point(p).unwrap())
            .unwrap();
        let (lo, hi) = (image.min(), image.max());
        assert!(lo.x < 1.0 && hi.x > 1.0 && hi.x - lo.x < 1e-14);
    }

    /// The pin's `transformed_box_holds_the_moved_box_and_refuses_numbers_not_finite`
    /// (solidcore-ops affine.rs), for the checked box, plus the placement SolidCraft's
    /// contact depth must refuse (`contact_depth_refuses_an_overflowing_placement`): a
    /// 1 mm cube scaled by `f64::MAX` along x, and a map holding an infinity or a NaN.
    #[test]
    fn a_finite_box_holds_the_moved_box_and_refuses_numbers_not_finite() {
        use crate::error::{Invalid, NumError};
        let not_finite = |r: crate::error::Result<Extent3d>| {
            matches!(
                r,
                Err(NumError::InvalidInput {
                    reason: Invalid::NotFinite,
                    ..
                })
            )
        };
        let turn = Affine::from_axes(Vec3::Y, -Vec3::X, Vec3::Z, Point3::new(10.0, 20.0, 30.0));
        let b = Extent3d::spanning(Point3::ORIGIN, Point3::new(1.0, 2.0, 3.0)).unwrap();
        let image = turn.finite_box(b).unwrap();
        assert_eq!(Some(image), turn.transformed_box(b));
        let cube = Extent3d::spanning(Point3::ORIGIN, Point3::new(1.0, 1.0, 1.0)).unwrap();
        let entries = [f64::MAX, f64::INFINITY, f64::NEG_INFINITY, f64::NAN];
        for (i, x) in entries.into_iter().enumerate() {
            let mut m: [[f64; 4]; 4] = Affine::IDENTITY.into();
            m[0][0] = x;
            let map = Affine::try_from(m).unwrap();
            assert!(
                not_finite(map.finite_box(cube)),
                "{x}: {:?}",
                map.finite_box(cube)
            );
            // the same entries in the translation: at `f64::MAX` the box's rounding
            // allowance carries its far side past the largest double
            let mut m: [[f64; 4]; 4] = Affine::IDENTITY.into();
            m[3][i % 3] = x;
            let moved = Affine::try_from(m).unwrap();
            assert!(not_finite(moved.finite_box(cube)), "{x}");
        }
        // a flat box keeps a finite image under the f64::MAX scale: 0 * MAX is 0
        let mut m: [[f64; 4]; 4] = Affine::IDENTITY.into();
        m[0][0] = f64::MAX;
        let wall = Extent3d::spanning(Point3::ORIGIN, Point3::new(0.0, 1.0, 1.0)).unwrap();
        assert!(Affine::try_from(m).unwrap().finite_box(wall).is_ok());
    }

    /// The pin's `recentring_encloses_a_displacement_smaller_than_one_ulp` (cad-geom
    /// affine.rs): `b`'s 2.5e-5 mm translation, measured from 9e11 mm, rounds away (the
    /// doubles there are 1.2e-4 mm apart), and the bound holds what was lost.
    #[test]
    fn recentring_encloses_a_displacement_smaller_than_one_ulp() {
        let (far, small) = (9e11, 2.5e-5);
        let a = Affine::translation(Vec3::new(far, 0.0, 0.0));
        let b = Affine::translation(Vec3::new(-small, 0.0, 0.0));
        let ([a_local, b_local], error) = Affine::recentred_pair(&a, &b).unwrap();
        assert_eq!(a_local, Affine::IDENTITY);
        assert_eq!(b_local, Affine::translation(Vec3::new(-far, 0.0, 0.0)));
        assert!((small..2e-4).contains(&error), "{error}");
        // a pair at the origin moves by nothing and loses nothing
        let turn = Affine::from_axes(Vec3::Y, -Vec3::X, Vec3::Z, Point3::new(3.0, -4.0, 0.5));
        assert_eq!(
            Affine::recentred_pair(&Affine::IDENTITY, &turn).unwrap(),
            ([Affine::IDENTITY, turn], 0.0)
        );
    }

    /// Recentring refuses a map holding an infinity or a NaN, in its linear part or its
    /// translation, on either side, as the pin's `recenter_pair` does (its `then` checks
    /// both maps). `f64::MAX` in the linear part is finite and recentres; the box it moves
    /// is what overflows ([`Affine::finite_box`]).
    #[test]
    fn recentring_refuses_a_map_not_finite() {
        use crate::error::{Invalid, NumError};
        for x in [f64::INFINITY, f64::NEG_INFINITY, f64::NAN] {
            for (row, col) in [(0, 0), (1, 2), (3, 0), (3, 2)] {
                let mut m: [[f64; 4]; 4] = Affine::IDENTITY.into();
                m[row][col] = x;
                let bad = Affine::try_from(m).unwrap();
                for pair in [(bad, Affine::IDENTITY), (Affine::IDENTITY, bad)] {
                    let got = Affine::recentred_pair(&pair.0, &pair.1);
                    assert!(
                        matches!(
                            got,
                            Err(NumError::InvalidInput {
                                reason: Invalid::NotFinite,
                                ..
                            })
                        ),
                        "{x} at [{row}][{col}]: {got:?}"
                    );
                }
            }
        }
        let mut m: [[f64; 4]; 4] = Affine::IDENTITY.into();
        m[0][0] = f64::MAX;
        let wide = Affine::try_from(m).unwrap();
        let ([_, moved], error) = Affine::recentred_pair(&Affine::IDENTITY, &wide).unwrap();
        assert_eq!((moved, error), (wide, 0.0));
        // translations whose difference overflows have no finite moved map
        let a = Affine::translation(Vec3::new(f64::MAX, 0.0, 0.0));
        let b = Affine::translation(Vec3::new(-f64::MAX, 0.0, 0.0));
        assert!(Affine::recentred_pair(&a, &b).is_err());
    }

    #[test]
    fn repeated_rigid_turns_keep_plane_axes_square_and_keep_uv_scales() {
        use crate::certified::gamma;
        let tilt = Affine::rotation(Point3::ORIGIN, Vec3::X, 1.5e-6).unwrap();
        let turn = Affine::rotation(Point3::ORIGIN, Vec3::Z, 1_f64.to_radians()).unwrap();
        let [mut u, mut v] = tilt.rigid_plane_axes(Vec3::X * 2.0, Vec3::Y * 3.0).unwrap();
        for _ in 0..360 {
            [u, v] = turn.rigid_plane_axes(u, v).unwrap();
            assert!(u.dot(v).abs() <= gamma(3) * u.length() * v.length());
            assert!((u.length() - 2.0).abs() < 1e-12);
            assert!((v.length() - 3.0).abs() < 1e-12);
        }
    }

    #[test]
    fn a_rigid_turn_preserves_a_skew_plane_parametrisation() {
        let turn = Affine::rotation(Point3::ORIGIN, Vec3::Z, core::f64::consts::FRAC_PI_2).unwrap();
        let [u, v] = turn
            .rigid_plane_axes(Vec3::new(2.0, 0.0, 0.0), Vec3::new(1.0, 3.0, 0.0))
            .unwrap();
        assert!((u - Vec3::new(0.0, 2.0, 0.0)).length() < 1e-14);
        assert!((v - Vec3::new(-3.0, 1.0, 0.0)).length() < 1e-14);
        assert!((u.dot(v) - 2.0).abs() < 1e-14);
    }

    /// The largest difference between two matrices' entries.
    fn apart(a: &Affine, b: &Affine) -> f64 {
        let (a, b): ([[f64; 4]; 4], [[f64; 4]; 4]) = ((*a).into(), (*b).into());
        a.iter()
            .flatten()
            .zip(b.iter().flatten())
            .map(|(x, y)| (x - y).abs())
            .fold(0.0, f64::max)
    }

    #[test]
    fn a_quarter_turn_about_z_takes_x_to_y_and_keeps_its_line() {
        use crate::certified::Verdict;
        let q = core::f64::consts::FRAC_PI_2;
        let turn = Affine::rotation(Point3::ORIGIN, Vec3::new(0.0, 0.0, 2.0), q).unwrap();
        let want = Affine::from_axes(Vec3::Y, -Vec3::X, Vec3::Z, Point3::ORIGIN);
        assert!(apart(&turn, &want) <= 1e-15, "{turn:?}");
        // about the line through (10, 0, 0) along z: that point stays, (11, 0, 0) goes to
        // (10, 1, 0)
        let p = Point3::new(10.0, 0.0, 0.0);
        let turn = Affine::rotation(p, Vec3::Z, q).unwrap();
        assert!(turn.apply(p).distance(p) <= 1e-14);
        let image = turn.apply(Point3::new(11.0, 0.0, 0.0));
        assert!(
            image.distance(Point3::new(10.0, 1.0, 0.0)) <= 1e-14,
            "{image:?}"
        );
        // a turn about a skew axis keeps lengths and its axis
        let axis = Vec3::new(1.0, 2.0, 2.0);
        let turn = Affine::rotation(p, axis, 0.7).unwrap();
        assert!(turn.apply(p + axis * 3.0).distance(p + axis * 3.0) <= 1e-12);
        for r in turn.axis_lengths() {
            assert!((r - 1.0).abs() <= 1e-14);
        }
        assert_eq!(turn.is_regular(1e-9), Verdict::Yes);
    }

    /// The lengths of axis images whose squares leave the range.
    #[test]
    fn axis_lengths_hold_at_any_scale() {
        for s in [1e-300, 1e-170, 1e-160, 1.0, 1e155, 1e300] {
            let map = Affine::from_axes(
                Vec3::new(3.0 * s, 0.0, 4.0 * s),
                Vec3::new(0.0, -s, 0.0),
                Vec3::ZERO,
                Point3::ORIGIN,
            );
            let [x, y, z] = map.axis_lengths();
            assert!((x / s - 5.0).abs() <= 4e-15, "{s:e}: {x:e}");
            assert_eq!((y, z), (s, 0.0));
        }
        // the same bits on both sides of where the scale begins
        let image = Vec3::new(0.3, -1.7, 0.9);
        let length = |v: Vec3| Affine::from_axes(v, v, v, Point3::ORIGIN).axis_lengths()[0];
        for e in -900..=900 {
            let s = crate::fmath::powi(2.0, e);
            assert_eq!(length(image * s), length(image) * s, "2^{e}");
        }
        let least = Affine::from_axes(Vec3::X * 5e-324, Vec3::Y, Vec3::Z, Point3::ORIGIN);
        assert_eq!(least.axis_lengths(), [5e-324, 1.0, 1.0]);
        let axes = [Vec3::X * f64::INFINITY, Vec3::Y * f64::NAN];
        let bad = Affine::from_axes(axes[0], axes[1], Vec3::Z, Point3::ORIGIN).axis_lengths();
        assert!(!bad[0].is_finite() && bad[1].is_nan() && bad[2] == 1.0);
    }

    #[test]
    fn a_scale_keeps_its_centre_and_a_mirror_twice_is_the_identity() {
        let c = Point3::new(1.0, -2.0, 3.0);
        let scale = Affine::uniform_scaling(c, 2.5).unwrap();
        assert!(scale.apply(c).distance(c) <= 1e-14);
        let p = scale.apply(c + Vec3::X);
        assert!(p.distance(c + Vec3::X * 2.5) <= 1e-14, "{p:?}");
        // the mirror in y = 5, an axis normal of any length: every entry exact
        let mirror =
            Affine::reflection(Point3::new(7.0, 5.0, -1.0), Vec3::new(0.0, 3.0, 0.0)).unwrap();
        assert_eq!(
            mirror.apply(Point3::new(1.0, 2.0, 3.0)),
            Point3::new(1.0, 8.0, 3.0)
        );
        assert_eq!(mirror * mirror, Affine::IDENTITY);
        // a slanted mirror keeps its plane's points and reverses its normal
        let n = Vec3::new(1.0, 1.0, 0.0);
        let mirror = Affine::reflection(c, n).unwrap();
        assert!(mirror.apply(c).distance(c) <= 1e-14);
        let back = mirror.apply(c + n);
        assert!(back.distance(c - n) <= 1e-14, "{back:?}");
    }

    #[test]
    fn a_map_after_its_inverse_is_the_identity_and_a_singular_one_has_none() {
        // a turn about a line off the origin, then a move and a scale
        let turn =
            Affine::rotation(Point3::new(1.0, 2.0, 3.0), Vec3::new(1.0, -2.0, 2.0), 0.7).unwrap();
        let map = Affine::uniform_scaling(Point3::new(-1.0, 0.5, 2.0), 2.5).unwrap()
            * Affine::translation(Vec3::new(4.0, -5.0, 6.0))
            * turn;
        let inv = map.inverse().unwrap();
        let size = <[[f64; 4]; 4]>::from(map)
            .iter()
            .flatten()
            .fold(1.0_f64, |a, x| a.max(x.abs()));
        for (p, q) in [(map, inv), (inv, map)] {
            let back = q * p;
            assert!(apart(&back, &Affine::IDENTITY) <= 1e-15 * size, "{back:?}");
        }
        // a mirror in a plane square to an axis is its own inverse, exactly
        let mirror = Affine::reflection(Point3::new(7.0, 5.0, -1.0), Vec3::Y).unwrap();
        assert_eq!(mirror.inverse().unwrap(), mirror);
        // a flattening has none
        let flat = Affine::from_axes(Vec3::X, Vec3::Y, Vec3::ZERO, Point3::ORIGIN);
        assert_eq!(flat.inverse(), None);
    }

    /// The products of three entries underflow at a scale of 1e-103 and overflow at 1e103,
    /// and the inverse is in the range at both. Past about 5.6e-309 no inverse is.
    #[test]
    fn a_map_of_any_size_has_its_inverse_while_a_double_holds_it() {
        let map = |a: [f64; 3], b: [f64; 3], c: [f64; 3], t: [f64; 3]| {
            Affine::from_axes(
                Vec3::from_array(a),
                Vec3::from_array(b),
                Vec3::from_array(c),
                Point3::from_array(t),
            )
        };
        let near = |got: f64, want: f64| {
            (got - want).abs() <= 4.0 * f64::EPSILON * want.abs() + f64::from_bits(1)
        };
        for k in [1e-300, 1e-103, 1e-3, 1.0, 1e103, 1e300] {
            // the third of a turn about (1, 1, 1), scaled: the inverse is the turn back
            let m = map(
                [0.0, k, 0.0],
                [0.0, 0.0, k],
                [k, 0.0, 0.0],
                [k, 2.0 * k, 3.0 * k],
            );
            let [a, b, c] = m.inverse().unwrap().axes.map(Vec3::to_array);
            let t = m.inverse().unwrap().shift.to_array();
            for (got, one) in [(a, 2), (b, 0), (c, 1)] {
                for (i, x) in got.into_iter().enumerate() {
                    let want = if i == one { 1.0 / k } else { 0.0 };
                    assert!(near(x, want), "scale {k:e}: {x:e}, not {want:e}");
                }
            }
            for (x, want) in t.into_iter().zip([-2.0, -3.0, -1.0]) {
                assert!(near(x, want), "scale {k:e}: a shift of {x}, not {want}");
            }
        }
        // two small axes, along the frame's own and in a shear: the determinant is 1e-320
        let e = 1e-160;
        let small = map([1.0, 0.0, 0.0], [0.0, e, 0.0], [0.0, 0.0, e], [0.0; 3]);
        let shear = map([1.0, 0.0, 0.0], [1.0, e, 0.0], [1.0, 0.0, e], [0.0; 3]);
        let shear_back = [
            [1.0, 0.0, 0.0],
            [-1.0 / e, 1.0 / e, 0.0],
            [-1.0 / e, 0.0, 1.0 / e],
        ];
        // ordinary sizes but for one entry: the scaled determinant is 2^-1040, its reciprocal
        // past the range, the inverse 2^1020 at the most
        let (u, d) = (1_048_576.0, f64::from_bits(0x0030_0000_0000_0000));
        let thin = map([u, u, u], [u, 0.0, 0.0], [u, 0.0, d], [0.0; 3]);
        let thin_back = [
            [0.0, 1.0 / u, 0.0],
            [1.0 / u, 1.0 / d, -1.0 / d],
            [0.0, -1.0 / d, 1.0 / d],
        ];
        // a row far below the others, which only its own scale keeps from the subnormals
        let low = map(
            [1e300, 1e-20, 0.0],
            [1e300, 1e-10, 0.0],
            [0.0, 0.0, 1e300],
            [0.0; 3],
        );
        let d = 1.0 - 1e-10;
        let low_back = [
            [1e-300 / d, -1e-310 / d, 0.0],
            [-1e10 / d, 1e10 / d, 0.0],
            [0.0, 0.0, 1e-300],
        ];
        for (m, want) in [
            (
                small,
                [[1.0, 0.0, 0.0], [0.0, 1.0 / e, 0.0], [0.0, 0.0, 1.0 / e]],
            ),
            (shear, shear_back),
            (thin, thin_back),
            (low, low_back),
            // an entry that no scale of its row and column keeps in the range: the products
            // that give the 1e-264 are 1e-364 of the largest beside it
            (
                map(
                    [0.0, 1e-160, 1e126],
                    [1e-2, 1e76, 0.0],
                    [1e-100, 0.0, 0.0],
                    [0.0; 3],
                ),
                [
                    [0.0, 0.0, 1e100],
                    [0.0, 1e-76, -1e22],
                    [1e-126, 0.0, 1e-264],
                ],
            ),
        ] {
            let got = m.inverse().unwrap().axes.map(Vec3::to_array);
            for (x, want) in got.iter().flatten().zip(want.iter().flatten()) {
                assert!(near(*x, *want), "{x:e}, not {want:e}");
            }
        }
        // 1e310 is not a double, nor is a shift of 1e200 / 1e-200
        let k = 1e-310;
        let tiny = map([k, 0.0, 0.0], [0.0, k, 0.0], [0.0, 0.0, k], [0.0; 3]);
        assert!(tiny.is_regular(0.0).is_yes());
        assert_eq!(tiny.inverse(), None);
        let k = 1e-200;
        let far = map(
            [k, 0.0, 0.0],
            [0.0, k, 0.0],
            [0.0, 0.0, k],
            [1e200, 0.0, 0.0],
        );
        assert_eq!(far.inverse(), None);
        // of ordinary size and regular (the determinant is -7.7e-16), but it rounds to 0
        let bits = |v: [u64; 3]| v.map(f64::from_bits);
        let near_flat = map(
            bits([
                0xbc9d_0823_c02e_7620,
                0x3ff1_4f45_a107_b320,
                0x3ff1_30e1_bc2b_896b,
            ]),
            bits([
                0xbff1_c53a_f5bc_f63e,
                0x3ff0_a21d_d147_4278,
                0xbc9d_9434_874f_0038,
            ]),
            bits([
                0x3ff1_2cf4_6240_efdd,
                0xbc9d_7d07_0128_1de3,
                0x3fef_eeb8_5264_9b1f,
            ]),
            [0.0; 3],
        );
        assert!(near_flat.is_regular(0.0).is_yes());
        assert_eq!(near_flat.inverse(), None);
    }

    /// The exact first entry of the inverse is 2^1024 for each `b`, one rounding past the range:
    /// the entry as computed decides.
    #[test]
    fn an_inverse_at_the_end_of_the_range_is_decided_by_its_computed_entries() {
        let least = f64::from_bits(1 << 50);
        let inverse = |b: f64| {
            let map = Affine::from_axes(Vec3::X * least, Vec3::Y * b, Vec3::Z, Point3::ORIGIN);
            assert!(map.is_regular(0.0).is_yes(), "{b}");
            map.inverse()
        };
        assert_eq!(inverse(1.03), None);
        assert_eq!(inverse(1.27).unwrap().axes[0].x, f64::MAX);
    }

    /// An inverse that plain doubles give without leaving their range keeps their bits, inside
    /// and outside the sizes where [`Affine::inverse`] changes to [`Wide`].
    #[test]
    fn an_inverse_that_doubles_hold_keeps_their_bits() {
        let plain = |axes: [Vec3; 3]| {
            let [a, b, c] = axes;
            let (rows, s) = rows_of_inverse(a, b, c, 1.0);
            rows.map(|v| (v * s).to_array().map(f64::to_bits))
        };
        let check = |axes: [Vec3; 3]| {
            let [a, b, c] = axes;
            let map = Affine::from_axes(a, b, c, Point3::ORIGIN);
            let [x, y, z] = map.inverse().unwrap().axes;
            let rows = [[x.x, y.x, z.x], [x.y, y.y, z.y], [x.z, y.z, z.z]];
            assert_eq!(rows.map(|r| r.map(f64::to_bits)), plain(axes), "{axes:?}");
            rows
        };
        // no one power of two for each row and column holds this map's first cofactor
        let (k, t) = (1e90, 1e-90);
        let rows = check([
            Vec3::new(k, k, k),
            Vec3::new(k, t, 0.0),
            Vec3::new(k, 0.0, t),
        ]);
        assert!(
            (rows[0][0] / -5e-271 - 1.0).abs() < 1e-14,
            "{:e}",
            rows[0][0]
        );
        // turned, sheared and stretched maps at the sizes of models and far past them
        let u = Vec3::new(1.0, 2.0, -3.0).normalized().unwrap();
        for step in 0..200 {
            let angle = 0.1 + 0.031 * f64::from(step);
            let [a, b, c] = [Vec3::X, Vec3::Y, Vec3::Z].map(|v| v.rotate_vec_about_axis(u, angle));
            for size in [1e-60, 1e-6, 1.0, 25.4, 1e6, 1e60] {
                check([a * size, b * size, c * size]);
                check([a * size, (b + a * 0.3) * size, c * (0.01 * size)]);
                check([a * size, b, c * (1.0 / size)]);
            }
        }
        // an entry of the inverse under 2^-1022, where a second rounding would show: 1e-310 m^2
        for step in 0..200 {
            let m = 1.0 + f64::from(step) / 211.0;
            let rows = check([
                Vec3::new(1e100, 0.0, 0.0),
                Vec3::new(1e-5 * m, 1e100, 0.0),
                Vec3::new(0.0, 1e-5 * m, 1e100),
            ]);
            assert!(rows[0][2].is_subnormal(), "{:e}", rows[0][2]);
        }
    }

    /// The inverse of `2^e A` is `2^-e` times that of `A`, bit for bit, on both sides of the
    /// sizes where [`Affine::inverse`] changes from doubles to [`Wide`].
    #[test]
    fn the_size_of_a_map_changes_no_bit_of_its_inverse() {
        let u = Vec3::new(1.0, 2.0, -3.0).normalized().unwrap();
        let v = u.cross(Vec3::X).normalized().unwrap();
        let turn = [u.as_vec(), v.as_vec(), u.cross(*v)];
        // the entry of a turn that rounding leaves in place of a 0
        let residue = [
            Vec3::new(1.0, 6e-17, 0.0),
            Vec3::new(-6e-17, 1.0, 0.0),
            Vec3::Z,
        ];
        let shear = [Vec3::new(3.0, 0.1, 0.0), Vec3::new(1.0, 7.0, 0.3), Vec3::Z];
        for axes in [turn, residue, shear] {
            let sized = |k: f64| {
                let [a, b, c] = axes.map(|v| v * k);
                Affine::from_axes(a, b, c, Point3::ORIGIN)
                    .inverse()
                    .unwrap()
            };
            let one = sized(1.0).axes.map(|v| v.to_array().map(f64::to_bits));
            for e in -300..=300 {
                let k = crate::fmath::powi(2.0, e);
                let back = sized(k).axes.map(|v| (v * k).to_array().map(f64::to_bits));
                assert_eq!(back, one, "2^{e}");
            }
        }
    }

    #[test]
    fn maps_from_numbers_refuse_what_is_not_finite_or_has_no_size() {
        let bad = |r: crate::error::Result<Affine>| matches!(r, Err(crate::error::NumError::InvalidInput { operation, .. }) if operation == OP_MAPS);
        assert!(bad(Affine::rotation(Point3::ORIGIN, Vec3::ZERO, 1.0)));
        assert!(bad(Affine::rotation(Point3::ORIGIN, Vec3::Z, f64::NAN)));
        assert!(bad(Affine::rotation(
            Point3::new(f64::INFINITY, 0.0, 0.0),
            Vec3::Z,
            1.0
        )));
        assert!(bad(Affine::uniform_scaling(Point3::ORIGIN, 0.0)));
        assert!(bad(Affine::uniform_scaling(Point3::ORIGIN, f64::NAN)));
        assert!(bad(Affine::reflection(Point3::ORIGIN, Vec3::ZERO)));
        assert!(bad(Affine::reflection(
            Point3::ORIGIN,
            Vec3::new(f64::NAN, 1.0, 0.0)
        )));
        assert!(bad(Affine::into_plane_frame(
            Point3::ORIGIN,
            Vec3::ZERO,
            Vec3::Y
        )));
        assert!(bad(Affine::into_plane_frame(
            Point3::ORIGIN,
            Vec3::X,
            Vec3::new(-3.0, 0.0, 0.0)
        )));
        assert!(bad(Affine::into_plane_frame(
            Point3::new(f64::NAN, 0.0, 0.0),
            Vec3::X,
            Vec3::Y
        )));
    }

    /// Into a plane's frame: the plane's origin goes to the origin, a point along its x axis
    /// to X, along its normal to Z (its level above the plane), and the map is rigid. The
    /// plane through (3, 4, 5) with x = 2Z and y = (1, -1, 0) has the unit normal
    /// x̂ × ŷ = (1, 1, 0)/√2; a skew `y` in that plane gives the same frame.
    #[test]
    fn into_a_planes_frame_its_normal_is_z() {
        let o = Point3::new(3.0, 4.0, 5.0);
        let s = std::f64::consts::FRAC_1_SQRT_2;
        let n = Vec3::new(s, s, 0.0);
        let skew = Vec3::new(1.0, -1.0, 7.0);
        for y in [Vec3::new(1.0, -1.0, 0.0), skew] {
            let t = Affine::into_plane_frame(o, Vec3::new(0.0, 0.0, 2.0), y).unwrap();
            let near = |a: Point3, b: Point3| (a - b).length() < 1e-12;
            assert!(near(t.apply(o), Point3::ORIGIN));
            assert!(near(t.apply(o + Vec3::Z * 2.5), Point3::new(2.5, 0.0, 0.0)));
            assert!(near(t.apply(o + n * 4.0), Point3::new(0.0, 0.0, 4.0)));
            assert!(near(
                t.apply(o + Vec3::new(s, -s, 0.0)),
                Point3::new(0.0, 1.0, 0.0)
            ));
            assert!(t.is_regular(0.0).is_yes());
        }
    }

    /// Axes nearly along one line have a short cross product, whose rounding made unit is long:
    /// the map into their plane's frame is rigid all the same, and keeps the plane's side.
    #[test]
    fn into_a_planes_frame_is_rigid_for_axes_nearly_along_one_line() {
        let x = Vec3::new(0.5961316176502437, 0.5128002363001726, -0.6177888086459569);
        let side = x.cross(Vec3::X).normalized().unwrap();
        for t in [1.0, 0.1, 1e-2, 1e-4, 1e-6, 1e-8, 1e-10, 2e-12] {
            let y = x + side * t;
            let m = Affine::into_plane_frame(Point3::new(3.0, 4.0, 5.0), x, y).unwrap();
            assert!(m.keeps_sizes(), "{t:e}: {m:?}");
            assert!(m.apply_vec(*side).y > 0.99, "{t:e}: {m:?}");
        }
    }

    #[test]
    fn a_rigid_motion_is_regular_and_a_flattening_is_not() {
        use crate::certified::Verdict;
        let turn = Affine::from_axes(
            Vec3::new(0.6, 0.8, 0.0),
            Vec3::new(-0.8, 0.6, 0.0),
            Vec3::Z,
            Point3::new(1.0, 2.0, 3.0),
        );
        assert_eq!(turn.is_regular(1e-9), Verdict::Yes);
        // Scaled by 2, 3, 4: conditioning 0.5; the lower bound proves 24 / sqrt(29 * 244)
        // = 0.285, the rows' lengths cap it at 2 / 4.
        let stretch = Affine::from_axes(
            Vec3::new(2.0, 0.0, 0.0),
            Vec3::new(0.0, 3.0, 0.0),
            Vec3::new(0.0, 0.0, 4.0),
            Point3::ORIGIN,
        );
        assert_eq!(stretch.is_regular(0.28), Verdict::Yes);
        assert_eq!(stretch.is_regular(0.29), Verdict::Undecided);
        assert_eq!(stretch.is_regular(0.5), Verdict::Undecided);
        assert_eq!(stretch.is_regular(0.51), Verdict::No);
        // The identity's bound is 1 / 3 exactly: not proved above it.
        assert_eq!(Affine::IDENTITY.is_regular(1.0 / 3.0), Verdict::Undecided);
        // Every product of its determinant is exactly 0: proved singular.
        let flat = Affine::from_axes(Vec3::X, Vec3::Y, Vec3::new(1.0, 1.0, 0.0), Point3::ORIGIN);
        assert_eq!(flat.is_regular(0.0), Verdict::No);
        assert_eq!(flat.is_regular(1e-9), Verdict::No);
        // Nearly flat: a determinant of 1e-300 rounds relatively, so it is proved non-zero.
        let thin = Affine::from_axes(
            Vec3::X,
            Vec3::Y,
            Vec3::new(0.3, 0.7, 1e-300),
            Point3::ORIGIN,
        );
        assert_eq!(thin.is_regular(0.0), Verdict::Yes);
        let nan = Affine::translation(Vec3::new(f64::NAN, 0.0, 0.0));
        assert_eq!(nan.is_regular(0.0), Verdict::No);
        let zero_row = Affine::from_axes(Vec3::X, Vec3::ZERO, Vec3::Z, Point3::ORIGIN);
        assert_eq!(zero_row.is_regular(0.0), Verdict::No);
    }

    /// A map that flattens one direction against the others is not regular however its
    /// determinant compares with its rows' lengths (each row's scale apart, `(1e-300, 1, 1)`
    /// was proved regular); one that flattens by less than the ratio is.
    #[test]
    fn a_flattening_against_the_other_directions_is_refused() {
        use crate::certified::Verdict;
        let diag = |a: f64, b: f64, c: f64| {
            Affine::from_axes(
                Vec3::new(a, 0.0, 0.0),
                Vec3::new(0.0, b, 0.0),
                Vec3::new(0.0, 0.0, c),
                Point3::ORIGIN,
            )
        };
        assert_eq!(diag(1e-300, 1.0, 1.0).is_regular(1e-9), Verdict::No);
        assert_eq!(diag(1.0, 1e-10, 1.0).is_regular(1e-9), Verdict::No);
        assert_eq!(diag(1.0, 1.0, 1e-5).is_regular(1e-9), Verdict::Yes);
        // A row spanning more than 2^1022: the scaling flushes its small entry and the other
        // rows' products underflow; never a wrong answer (conditioning about 1e-300).
        let wide = Affine::from_axes(
            Vec3::new(1e300, 1e-300, 0.0),
            Vec3::Y,
            Vec3::Z,
            Point3::ORIGIN,
        );
        assert_eq!(wide.is_regular(1e-9), Verdict::No);
        assert_ne!(wide.is_regular(0.0), Verdict::No);
    }

    /// A uniform scale is regular however small or large, subnormal included: its
    /// conditioning is 1, which no underflow or overflow of the products may hide (a
    /// subnormal scale was `Undecided`: its row scale overflowed).
    #[test]
    fn a_tiny_or_huge_uniform_scale_is_regular() {
        for s in [1e-110, 1e110, 1e-300, 1e300, 1e-310, f64::from_bits(1)] {
            let m = Affine::from_axes(
                Vec3::new(s, 0.0, 0.0),
                Vec3::new(0.0, s, 0.0),
                Vec3::new(0.0, 0.0, s),
                Point3::ORIGIN,
            );
            assert_eq!(m.is_regular(1e-9), crate::certified::Verdict::Yes, "{s}");
        }
    }

    #[test]
    #[allow(clippy::approx_constant)]
    fn constants_match_upstream_literals() {
        // Upstream SmMath.h literals round to the std constants bit for bit.
        assert_eq!(PI, 3.1415926535897932384626433832795028841971693993751);
        assert_eq!(HALF_PI, 1.5707963267948965192313216916397514420985846996875);
        assert_eq!(TWO_PI, 6.2831853071795864769252867665590057683943387987502);
    }

    #[test]
    fn dot_cross_length() {
        let a = Vec3::new(1.0, 2.0, 3.0);
        let b = Vec3::new(-4.0, 5.0, 0.5);
        assert_eq!(a.dot(b), -4.0 + 10.0 + 1.5);
        assert_eq!(
            a.cross(b),
            Vec3::new(2.0 * 0.5 - 3.0 * 5.0, 3.0 * -4.0 - 0.5, 5.0 + 8.0)
        );
        assert_eq!(Vec3::X.cross(Vec3::Y), Vec3::Z);
        assert_eq!(Vec3::new(3.0, 4.0, 12.0).length(), 13.0);
        assert_eq!(a.cross(b).dot(a), 0.0);
    }

    #[test]
    fn apply_apply_vec_and_mul() {
        let rot_z = Affine::from_axes(Vec3::Y, -Vec3::X, Vec3::Z, Point3::ORIGIN);
        let tr = Affine::translation(Vec3::new(1.0, 2.0, 3.0));
        let p = Point3::new(1.0, 0.0, 0.0);
        assert_eq!(rot_z.apply(p), Point3::new(0.0, 1.0, 0.0));
        // `a * b` applies `b` first, then `a`.
        let both = tr * rot_z;
        assert_eq!(both.apply(p), Point3::new(1.0, 3.0, 3.0));
        assert_eq!(both.apply_vec(p.to_vec()), Vec3::new(0.0, 1.0, 0.0));
        assert_eq!(both * Affine::IDENTITY, both);
        assert_eq!(Affine::IDENTITY * both, both);
        assert_eq!(Affine::default(), Affine::IDENTITY);
    }

    #[test]
    fn pivot_displacement_makes_a_turn_about_the_origin_a_turn_about_the_pivot() {
        let rot_z = Affine::from_axes(Vec3::Y, -Vec3::X, Vec3::Z, Point3::ORIGIN);
        let pivot = Vec3::new(0.0, 10.0, 0.0);
        let d = rot_z.pivot_displacement(pivot);
        assert_eq!(d, Vec3::new(10.0, 10.0, 0.0));
        // The pivot stays where it is under the turn followed by the displacement.
        assert_eq!(rot_z.apply_vec(pivot) + d, pivot);
        // No turn, no displacement; a translation in the map is not read as a turn.
        assert_eq!(Affine::IDENTITY.pivot_displacement(pivot), Vec3::ZERO);
        let tr = Affine::translation(Vec3::new(1.0, 2.0, 3.0));
        assert_eq!(tr.pivot_displacement(pivot), Vec3::ZERO);
    }

    #[test]
    fn centroid_and_mean_radius_uses_the_arithmetic_mean_radius() {
        let points = [
            Point2::new(0.0, 0.0),
            Point2::new(6.0, 0.0),
            Point2::new(0.0, 6.0),
        ];
        let summary = centroid_and_mean_radius(&points).unwrap();
        assert_eq!(summary.centroid, Point2::new(2.0, 2.0));
        let expected = (2.0 * 2.0_f64.sqrt() + 4.0 * 5.0_f64.sqrt()) / 3.0;
        assert!((summary.mean_distance - expected).abs() <= 2.0 * f64::EPSILON * expected);
        assert_ne!(
            summary.mean_distance, 4.0,
            "the RMS radius is not the mean radius"
        );

        let moved = [
            Point2::new(0.0, 0.0),
            Point2::new(6.0, 0.0),
            Point2::new(0.0, 12.0),
        ];
        let moved_summary = centroid_and_mean_radius(&moved).unwrap();
        assert_eq!(moved_summary.centroid, Point2::new(2.0, 4.0));
        let moved_expected =
            (2.0 * 5.0_f64.sqrt() + 4.0 * 2.0_f64.sqrt() + 2.0 * 17.0_f64.sqrt()) / 3.0;
        assert!(
            (moved_summary.mean_distance - moved_expected).abs()
                <= 2.0 * f64::EPSILON * moved_expected
        );
    }

    #[test]
    fn centroid_and_mean_radius_accepts_single_and_duplicate_points() {
        let one = Point2::new(3.0, -4.0);
        assert_eq!(
            centroid_and_mean_radius(&[one]).unwrap(),
            PointSetSummary {
                centroid: one,
                mean_distance: 0.0,
            }
        );
        assert_eq!(
            centroid_and_mean_radius(&[one, one, one]).unwrap(),
            PointSetSummary {
                centroid: one,
                mean_distance: 0.0,
            }
        );
    }

    #[test]
    fn centroid_and_mean_radius_refuses_empty_non_finite_and_overflowing_sets() {
        assert!(centroid_and_mean_radius(&[]).is_err());
        assert!(centroid_and_mean_radius(&[Point2::new(f64::NAN, 0.0)]).is_err());
        assert!(centroid_and_mean_radius(&[Point2::new(0.0, f64::INFINITY)]).is_err());
        assert!(
            centroid_and_mean_radius(&[Point2::new(f64::MAX, 0.0), Point2::new(f64::MAX, 0.0),])
                .is_err()
        );
        assert!(
            centroid_and_mean_radius(&[Point2::new(-f64::MAX, 0.0), Point2::new(f64::MAX, 0.0),])
                .is_err()
        );
    }

    #[test]
    fn vec2_basics() {
        let a = Vec2::new(3.0, 4.0);
        assert_eq!(a.length(), 5.0);
        assert_eq!((a - a + a * 2.0).dot(-a), -50.0);
    }

    /// Each arc filter's result, where it gives one, against the exact path's on the same
    /// input: values within the sum of the two bounds, the same decisions, the same middle
    /// for a radius. Mixed scales, a quarter of the triples nearly on one line.
    #[test]
    fn arc_filters_agree_with_the_exact_paths() {
        let mut seed = 0x51a2_c0de_u64;
        let mut next = || {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            (seed >> 11) as f64 / (1u64 << 52) as f64 - 1.0
        };
        let near = |a: f64, b: f64, bound: f64| (a - b).abs() <= bound;
        let mut filtered = [0_u32; 7];
        for i in 0..4000 {
            let scale = [1.0, 1e-3, 1e5, 3e-150][i % 4];
            let mut p = || [next() * scale, next() * scale];
            let (a, b) = (p(), p());
            let c = if i % 4 == 1 {
                let l = next().abs();
                [a[0] + l * (b[0] - a[0]), a[1] + l * (b[1] - a[1])]
            } else {
                p()
            };
            if a == b || a == c || b == c {
                continue;
            }
            if let Some(f) = tangent_arc_filtered(a, b, c) {
                let x = tangent_arc_exact(a, b, c).unwrap();
                let cb = f.centre_bound + x.centre_bound;
                assert!(near(f.centre[0], x.centre[0], cb) && near(f.centre[1], x.centre[1], cb));
                assert!(near(f.radius, x.radius, f.radius_bound + x.radius_bound));
                filtered[0] += 1;
            }
            if let Some(f) = bisector_filtered(a, b, c) {
                let x = bisector_exact(a, b, c).unwrap();
                let pb = f.bound + x.bound;
                assert!(near(f.point[0], x.point[0], pb) && near(f.point[1], x.point[1], pb));
                filtered[1] += 1;
            }
            if let Some(f) = square_filtered(a, b, c) {
                assert_eq!(f, square_exact(a, b, c));
                filtered[2] += 1;
            }
            if let Some(f) = three_point_filtered(a, b, c) {
                let x = three_point_exact(a, b, c).unwrap();
                let cb = f.circle.centre_bound + x.circle.centre_bound;
                assert!(near(f.circle.centre[0], x.circle.centre[0], cb));
                assert!(near(f.circle.centre[1], x.circle.centre[1], cb));
                let rb = f.circle.radius_bound + x.circle.radius_bound;
                assert!(near(f.circle.radius, x.circle.radius, rb));
                assert!(near(f.sweep, x.sweep, f.sweep_bound + x.sweep_bound));
                filtered[3] += 1;
            }
            let tan = next() * 3.0;
            if let Some(f) = third_by_sweep_filtered(a, b, tan) {
                let x = third_by_sweep_exact(a, b, tan).unwrap();
                let pb = f.bound + x.bound;
                assert!(near(f.point[0], x.point[0], pb) && near(f.point[1], x.point[1], pb));
                filtered[4] += 1;
            }
            let half = length_2d(sub_2d(b, a)) * 0.5;
            for r in [half * (1.0 + next().abs() * 3.0), half * (1.0 - 1e-3)] {
                match third_by_radius_filtered(a, b, c, r) {
                    Some(Ok(f)) => {
                        let x = third_by_radius_exact(a, b, c, r).unwrap();
                        let pb = f.bound + x.bound;
                        assert!(
                            near(f.point[0], x.point[0], pb) && near(f.point[1], x.point[1], pb),
                            "{a:?} {b:?} {c:?} {r}: {f:?} {x:?}"
                        );
                        filtered[5] += 1;
                    }
                    Some(Err(refusal)) => {
                        assert_eq!(third_by_radius_exact(a, b, c, r), Err(refusal));
                        filtered[6] += 1;
                    }
                    None => {}
                }
            }
        }
        // the well-conditioned majority is decided by the filters
        assert!(filtered.iter().all(|&n| n > 1000), "{filtered:?}");
    }

    /// The [`Dw`] tier where it is needed: circles and bisector points within `1e-4` of the
    /// origin from points about `10` away (the [`Fe`] filter's `t + n / d` cancels there),
    /// at mixed scales, against the exact paths within the sum of the bounds.
    #[test]
    fn the_double_word_tier_agrees_with_the_exact_paths() {
        let mut seed = 0x0d0b_1e5e_u64;
        let mut next = || {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            (seed >> 11) as f64 / (1u64 << 52) as f64 - 1.0
        };
        let near = |a: f64, b: f64, bound: f64| (a - b).abs() <= bound;
        let (mut circles, mut bisectors, mut fe_missed) = (0_u32, 0_u32, 0_u32);
        for i in 0..2000 {
            let scale = [1.0, 1e-3, 1e5, 3e-50][i % 4];
            let centre = [next() * 1e-4 * scale, next() * 1e-4 * scale];
            let radius = (5.0 + 5.0 * next()) * scale;
            let mut on = || {
                let u = next() * 3.0;
                let w = 1.0 + u * u;
                [
                    centre[0] + radius * (1.0 - u * u) / w,
                    centre[1] + radius * 2.0 * u / w,
                ]
            };
            let (a, b, c) = (on(), on(), on());
            if a == b || a == c || b == c {
                continue;
            }
            let fe_fits = circle_filtered(a, b, c).is_some();
            if let Some(f) = dw_circle_centre(a, b, c) {
                let parts = circle_parts(a, b, c).unwrap();
                let x = circle_centre(&parts, c).unwrap();
                let xb = rounded_once_bound(x[0]).max(rounded_once_bound(x[1]));
                assert!(near(f.point[0], x[0], f.bound + xb), "{a:?} {b:?} {c:?}");
                assert!(near(f.point[1], x[1], f.bound + xb), "{a:?} {b:?} {c:?}");
                assert!(fe_fits, "the tier is reached from the filter");
                circles += 1;
            }
            let p = [next() * 1e-4 * scale, next() * 1e-4 * scale];
            if let Some(f) = dw_bisector(a, b, p) {
                let x = bisector_exact(a, b, p).unwrap();
                let pb = f.bound + x.bound;
                assert!(near(f.point[0], x.point[0], pb) && near(f.point[1], x.point[1], pb));
                bisectors += 1;
            }
            let plain = {
                let cd = fe_sub_2d(b, a);
                let turned = [cd[1].neg(), cd[0]];
                let m = fe_add_2d(a, b);
                let q = [
                    Fe::of(p[0]).scale(2.0).sub(m[0]),
                    Fe::of(p[1]).scale(2.0).sub(m[1]),
                ];
                let along = turned[0].mul(q[0]).add(turned[1].mul(q[1]));
                let t = along.div(fe_len2(cd).scale(2.0));
                fitted_point([
                    m[0].scale(0.5).add(turned[0].mul(t)),
                    m[1].scale(0.5).add(turned[1].mul(t)),
                ])
            };
            fe_missed += u32::from(plain.is_none());
        }
        // nearly every such input is certified by the tier, most of them missed by `Fe` alone
        assert!(circles > 1900 && bisectors > 1900, "{circles} {bisectors}");
        assert!(fe_missed > 1000, "{fe_missed}");
    }
}
