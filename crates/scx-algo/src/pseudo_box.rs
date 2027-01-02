// Moved from solidcore `solidcore/crates/solidcore/src/geom/pseudo_box.rs` at commit
// 03e16c9ee766de5b9b1ced845e5149d62ff493b8, with `Extent3d::circumscribe` from
// `solidcore/crates/solidcore/src/geom/extent3d.rs`.
// Upstream record (verbatim from those files): Upstream: `source/SMLib/src/SmPseudoBox.cpp`,
// `source/SMLib/inc/SmPseudoBox.h`. Upstream: `source/SMLib/src/SmExtent3d.cpp`,
// `source/SMLib/inc/SmExtent3d.h`.
// Changes: a box is an immutable value built whole (no `init`, setters, `add_point` or
// `_into` forms); its basis is a `BoxBasis` checked once, so coordinates cannot fail and the
// `UNDEF` fallbacks are gone; intervals are never inside out; the measures take explicit
// tolerances and return `Option`s; projections take unit vectors and fail rather than return
// a box of NaN corners. Results unchanged otherwise; the cases that differ are in the
// Deviations below.
//! Pseudo boxes: boxes spanned by three unit, possibly non-orthogonal, basis vectors and an
//! interval along each (tight bounding volumes for curves and surfaces).
//!
//! Upstream: `source/SMLib/src/SmPseudoBox.cpp`, `source/SMLib/inc/SmPseudoBox.h`.
//!
//! | Rust | Upstream |
//! |---|---|
//! | [`BoxBasis`], [`BoxBasis::new`] | `SetBasis` + the `InvertAbsolute` determinant check |
//! | [`BoxBasis::coordinates`] | `InvertAbsolute` |
//! | [`PseudoBox`] | `SmPseudoBox` |
//! | [`PseudoBox::new`] | `SmPseudoBox(xDir, yDir, zDir, xIvl, yIvl, zIvl)` |
//! | [`PseudoBox::from_extent3d`] | `SmPseudoBox(const SmExtent3d&)`, `operator=(const SmExtent3d&)` |
//! | [`PseudoBox::bounding`] | `SetBasis`, `Init`, then `AddPoint3d` for each point |
//! | [`PseudoBox::with_interval`] | `SetInterval` |
//! | [`PseudoBox::expanded`] | `ExpandAbsolute` |
//! | [`PseudoBox::union`] | `Union` |
//! | [`PseudoBox::contains_point`] | `ContainsPoint3d` |
//! | [`PseudoBox::evaluate`] | `Evaluate` |
//! | [`PseudoBox::classify_point`] | `ClassifyPoint3d` |
//! | [`PseudoBox::distance_to_point`] | `DistanceToPoint` |
//! | [`PseudoBox::intersect_line`] | `IntersectLine` |
//! | [`PseudoBox::max_dimension`], [`PseudoBox::xy_area`], [`PseudoBox::volume`] | `GetMaxDimension`, `GetXYArea`, `GetVolume` |
//! | [`PseudoBox::point_sized`], [`PseudoBox::linear`], [`PseudoBox::planar`] | `IsPointSized`, `IsLinear`, `IsPlanar` |
//! | [`PseudoBox::relative_zero`] | `IsPointSized`/`IsLinear`/`IsPlanar`'s `dTol == SM_EFF_ZERO` case |
//! | [`PseudoBox::are_disjoint`] | `AreDisjoint` (no projection) |
//! | [`PseudoBox::are_project_disjoint`] | `AreProjectDisjoint`, `AreDisjoint` (with a projection normal) |
//! | [`PseudoBox::is_contained_by`] | `IsContainedBy` |
//! | [`PseudoBox::planes`] | `CalcPlanes` |
//! | [`PseudoBox::axis_map`], [`PseudoBox::alignment_with`], [`SignedAxis`] | `IsAxisAligned`, `AreAligned` and their `alAxisMap` |
//! | [`PseudoBox::corners`], [`PseudoBox::edges`] | `CalcCorners`/`GetCorners`, `GetEdges` |
//! | [`PseudoBox::project_to_plane`], [`Projection`] | `ProjectToPlane`, `SmProjectionType` |
//! | [`PseudoBox::circumscribing_extent`] | `SmExtent3d::Circumscribe` (`SmExtent3d.cpp`) |
//! | `impl` [`ScaledZero`] | `SmTol::GetScaledZero(const SmPseudoBox&)` (`SmTol.cpp`) |
//!
//! Deviations:
//! - A basis is checked when it is made: [`BoxBasis::new`] refuses what `SetBasis` refuses
//!   (`|b0 · (b1 × b2)| < SM_EFF_ZERO`) and also what makes `InvertAbsolute` fail later
//!   (the unitised determinant within `SM_EFF_ZERO`) and non-finite vectors. Upstream
//!   ignored `SetBasis` and `InvertAbsolute` failures in most callers and then used the
//!   uninitialised point (`SM_UNDEF_DOUBLE` coordinates) or kept the previous basis; here
//!   no such box exists.
//! - Intervals are `Extent1d`s, never inside out, so `HasNegativeVolume`, `Init`'s empty
//!   box and `DistanceToPoint`'s "outside more than three planes" `SM_ERR` (only an
//!   inside-out box gives it) are gone. [`PseudoBox::bounding`] of no finite coordinates is
//!   `None`. It starts from an empty hull, not upstream's `±1e20`, so a coordinate past
//!   `1e20` is kept.
//! - Coordinates and the basis determinant use upstream's six-term expansion
//!   (`smgu_Determinant3Vectors`), so a point on a face classifies as upstream's does.
//! - [`PseudoBox::intersect_line`] refuses a line through a point, or along a direction,
//!   that is not finite (`InvalidInput`): upstream clipped its NaN parameters on.
//! - `IsPointSized`/`IsLinear`/`IsPlanar` read `dTol == SM_EFF_ZERO` as "scale it by the
//!   box": the caller passes [`PseudoBox::relative_zero`] for that. Each returns its
//!   outputs only when the test passes.
//! - `IsPlanar`'s normal runs along the last flat interval's direction (the pin's WR-790):
//!   upstream's is `basis[0] × basis[1]` whichever interval is flat.
//! - [`PseudoBox::distance_to_point`] is the exact Euclidean distance, from a least-squares
//!   solve on each face, edge and vertex flat facing the point (`TV3b`). Upstream intersected
//!   the planes the point is outside of, which is exact only for a square basis: on a skew
//!   box it could exceed the distance to the nearest corner. It is 0 only inside (upstream
//!   called a point within `SM_EFF_ZERO` outside a face plane inside), and NaN for a point
//!   not finite (upstream answered 0 for most).
//! - A projection takes unit vectors. `ProjectToPlane` writes into a caller's box whose
//!   basis survives a rejected `SetBasis`; here a rejected projected basis is the axes,
//!   which is what upstream's callers (all starting from a fresh box) got. A projection
//!   whose box corners are not finite (a perspective eye on the view plane) fails: upstream
//!   made a box of NaN, and `AreDisjoint` called NaN corners separated (#59).
//!   A perspective projection of a box not strictly on one side of the plane through the
//!   eye parallel to the view plane fails too: its image is unbounded (the corners behind
//!   the eye fold through infinity), where upstream answered a bounded box of the corners.
//! - [`PseudoBox::are_disjoint`] answers `true` only for a gap larger than the rounding.
//!   Upstream's limit is `SM_EFF_ZERO` at each distance from the origin, thus it called flat
//!   boxes that cross far from the origin disjoint.
//! - [`PseudoBox::are_project_disjoint`] does not compute the images: it tests the lines of
//!   sight of the two boxes. Upstream compared the two projected boxes. The rounding of their
//!   corners, and a perspective box made from a parallel projection, could show a gap between
//!   images that overlap. An unbounded image is "not known disjoint". For a rotation, only
//!   the heights along the axis are compared.
//! - `IsAxisAligned`/`AreAligned` return a map of [`SignedAxis`] in place of `±1, ±2, ±3`.

use scx_num::error::{Invalid, NumError, Result};
use scx_num::extent1d::{Extent1d, ExtentPointType, Hull1d};
use scx_num::extent3d::{Extent3d, LineHit};
use scx_num::math::{BIG_DOUBLE, EFF_ZERO, EFF_ZERO_SQ, Point3};
use scx_num::tol::{ScaledZero, are_same, is_zero, is_zero_to_tol};
use scx_num::vector3d::{Axis, UnitVec3, Vec3};

use crate::geom::plane::Plane;
use crate::polynomial::solve_quadratic;

/// Three unit, linearly independent basis vectors (`m_aBasis` with `m_bOrthogonalBasis`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct BoxBasis {
    vectors: [Vec3; 3],
    det: f64,
    orthogonal: bool,
}

impl BoxBasis {
    /// The axes `x, y, z`.
    pub const AXES: Self = Self {
        vectors: [Vec3::X, Vec3::Y, Vec3::Z],
        det: 1.0,
        orthogonal: true,
    };

    /// The basis of `b0`, `b1`, `b2`, each unitised (`SetBasis`): `None` when the vectors
    /// are nearly dependent (`|b0 · (b1 × b2)| < SM_EFF_ZERO` as given, or within
    /// `SM_EFF_ZERO` once unitised) or not finite once unitised.
    #[must_use]
    pub fn new(b0: Vec3, b1: Vec3, b2: Vec3) -> Option<Self> {
        // Basis vectors must be linearly independent; a NaN determinant is refused too
        // (an infinite one is judged once unitised).
        let raw = det3(b0, b1, b2);
        if raw.is_nan() || raw.abs() < EFF_ZERO {
            return None;
        }
        // Basis vectors must be unitised.
        let unit = |b: Vec3| {
            let d = b.length_squared();
            if is_zero(d - 1.0) {
                b
            } else {
                b / scx_num::vector3d::sqrt(d)
            }
        };
        let vectors = [unit(b0), unit(b1), unit(b2)];
        let [v0, v1, v2] = vectors;
        let det = det3(v0, v1, v2);
        if is_zero(det) || !det.is_finite() {
            return None;
        }
        let orthogonal = v0.dot(v1).abs() < EFF_ZERO
            && v1.dot(v2).abs() < EFF_ZERO
            && v2.dot(v0).abs() < EFF_ZERO;
        Some(Self {
            vectors,
            det,
            orthogonal,
        })
    }

    /// The three unit vectors.
    #[must_use]
    pub const fn vectors(&self) -> [Vec3; 3] {
        self.vectors
    }

    /// Whether the vectors are pairwise square (each `|dot| < SM_EFF_ZERO`).
    #[must_use]
    pub const fn is_orthogonal(&self) -> bool {
        self.orthogonal
    }

    /// The coordinates `(a, b, c)` with `p = a b0 + b b1 + c b2` (`InvertAbsolute`, Cramer's
    /// rule).
    #[must_use]
    pub fn coordinates(&self, p: Point3) -> [f64; 3] {
        let [b0, b1, b2] = self.vectors;
        let p = p.to_vec();
        let det = self.det;
        [
            det3(p, b1, b2) / det,
            det3(b0, p, b2) / det,
            det3(b0, b1, p) / det,
        ]
    }
}

/// A projection onto a plane (`SmProjectionType` with its point and vector arguments).
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Projection {
    /// `SM_PT_PARALLEL`: along `normal` onto the plane through `point`.
    Parallel {
        /// A point of the plane.
        point: Point3,
        /// The plane normal.
        normal: UnitVec3,
    },
    /// `SM_PT_PERSPECTIVE`: towards `eye` onto the plane (`point`, `normal`).
    Perspective {
        /// A point of the plane.
        point: Point3,
        /// The plane normal.
        normal: UnitVec3,
        /// The eye.
        eye: Point3,
    },
    /// `SM_PT_ROTATION`: about the axis (`point`, `axis`) into the plane spanned by `axis`
    /// and `x_axis`.
    ///
    /// The meaning is open until a first caller shows it. It can be a turn, which keeps the
    /// distance from the axis, or the orthogonal projection onto that plane, as in
    /// [`rotate_project_to_plane`](scx_num::vector3d::Vec3::rotate_project_to_plane). The two
    /// keep the height along the axis, and [`PseudoBox::are_project_disjoint`] uses only that.
    Rotation {
        /// A point of the rotation axis.
        point: Point3,
        /// The rotation axis direction.
        axis: UnitVec3,
        /// A direction square to the axis in the target plane.
        x_axis: UnitVec3,
    },
}

impl Projection {
    /// `cpProjPoint`: the plane point or the point on the rotation axis.
    #[must_use]
    pub const fn point(&self) -> Point3 {
        match *self {
            Self::Parallel { point, .. }
            | Self::Perspective { point, .. }
            | Self::Rotation { point, .. } => point,
        }
    }

    /// `cpProjUnitVector`: the plane normal or the rotation axis.
    #[must_use]
    pub const fn unit_vector(&self) -> UnitVec3 {
        match *self {
            Self::Parallel { normal, .. } | Self::Perspective { normal, .. } => normal,
            Self::Rotation { axis, .. } => axis,
        }
    }
}

/// A basis axis's direction along a reference axis ([`PseudoBox::axis_map`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct SignedAxis {
    /// The reference axis it runs along.
    pub axis: Axis,
    /// Whether it runs against that axis.
    pub reversed: bool,
}

/// What [`PseudoBox::point_sized`] finds.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PointSized {
    /// The box centre.
    pub center: Point3,
    /// The largest half interval length.
    pub deviation: f64,
}

/// What [`PseudoBox::linear`] finds.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Linear {
    /// The box centre.
    pub point: Point3,
    /// Basis vector 0.
    pub tangent: Vec3,
    /// The larger of the second and third half interval lengths.
    pub deviation: f64,
}

/// What [`PseudoBox::planar`] finds.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Planar {
    /// The box centre.
    pub point: Point3,
    /// Along the last flat interval's direction: the cross product of the other two basis
    /// vectors in cyclic order; `basis[0] × basis[1]` when the last interval is flat. Not
    /// unitised, as upstream.
    pub normal: Vec3,
    /// The smallest half interval length.
    pub deviation: f64,
}

/// A box spanned by three unit, not necessarily orthogonal, basis vectors and an interval
/// along each (`SmPseudoBox`): the points `a b0 + b b1 + c b2` with `a`, `b`, `c` in the
/// intervals.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PseudoBox {
    basis: BoxBasis,
    intervals: [Extent1d; 3],
}

/// Corner index pairs of the 12 box edges, in `ProjectToPlane`'s order.
const EDGE_CORNERS: [(usize, usize); 12] = [
    (0, 1),
    (1, 2),
    (2, 3),
    (3, 0),
    (4, 5),
    (5, 6),
    (6, 7),
    (7, 4),
    (0, 4),
    (1, 5),
    (2, 6),
    (3, 7),
];

/// A box being sized by points: one hull per basis coordinate.
struct Sizer {
    basis: BoxBasis,
    hulls: [Hull1d; 3],
}

impl Sizer {
    const fn new(basis: BoxBasis) -> Self {
        Self {
            basis,
            hulls: [Hull1d::EMPTY; 3],
        }
    }

    /// `AddPoint3d`: a NaN coordinate leaves its hull alone, as upstream's `<`/`>` do.
    fn add(&mut self, p: Point3) {
        for (h, a) in self.hulls.iter_mut().zip(self.basis.coordinates(p)) {
            h.add(a);
        }
    }

    fn finish(self) -> Option<PseudoBox> {
        let [h0, h1, h2] = self.hulls;
        Some(PseudoBox {
            basis: self.basis,
            intervals: [h0.finish()?, h1.finish()?, h2.finish()?],
        })
    }
}

impl ScaledZero for PseudoBox {
    /// `SmTol::GetScaledZero(const SmPseudoBox&)`: `SM_EFF_ZERO (1 + max |end|)` over the
    /// three intervals.
    fn scaled_zero(&self) -> f64 {
        let [i0, i1, i2] = &self.intervals;
        EFF_ZERO
            * (1.0
                + i0.max_dimension()
                    .max(i1.max_dimension())
                    .max(i2.max_dimension()))
    }
}

/// The determinant of the matrix with rows `a`, `b`, `c`, expanded in upstream's six terms
/// (`smgu_Determinant3Vectors`). As accurate as [`Vec3::triple_product`], which rounds
/// differently; the box's basis tests, coordinates and orientation keep upstream's rounding
/// so that a point on a face classifies as upstream's does.
fn det3(a: Vec3, b: Vec3, c: Vec3) -> f64 {
    a.x * b.y * c.z - a.x * b.z * c.y + a.y * b.z * c.x - a.y * b.x * c.z + a.z * b.x * c.y
        - a.z * b.y * c.x
}

/// The largest of three, as upstream's `SM_MAX3` (`a > b ? a : b`, then with `c`).
fn max3(a: f64, b: f64, c: f64) -> f64 {
    let ab = if a > b { a } else { b };
    if ab > c { ab } else { c }
}

/// The smallest of three, as upstream's `SM_MIN3`.
fn min3(a: f64, b: f64, c: f64) -> f64 {
    let ab = if a < b { a } else { b };
    if ab < c { ab } else { c }
}

impl PseudoBox {
    /// The box of `basis` and `intervals` (`SmPseudoBox(xDir, yDir, zDir, xIvl, yIvl,
    /// zIvl)`).
    #[must_use]
    pub const fn new(basis: BoxBasis, intervals: [Extent1d; 3]) -> Self {
        Self { basis, intervals }
    }

    /// The axis-aligned box of `e` (`SmPseudoBox(const SmExtent3d&)`).
    #[must_use]
    pub const fn from_extent3d(e: &Extent3d) -> Self {
        Self {
            basis: BoxBasis::AXES,
            intervals: [e.x_interval(), e.y_interval(), e.z_interval()],
        }
    }

    /// The smallest box of `basis` holding `points` (`SetBasis`, `Init`, then `AddPoint3d`
    /// for each); `None` when an axis has no coordinate that is not NaN, or one that overflows.
    #[must_use]
    pub fn bounding<I: IntoIterator<Item = Point3>>(basis: BoxBasis, points: I) -> Option<Self> {
        let mut sizer = Sizer::new(basis);
        for p in points {
            sizer.add(p);
        }
        sizer.finish()
    }

    /// This box with interval `axis` (0, 1, 2 for x, y, z) replaced (`SetInterval`).
    #[must_use]
    pub fn with_interval(self, axis: Axis, ivl: Extent1d) -> Self {
        let [i0, i1, i2] = self.intervals;
        let intervals = match axis {
            Axis::X => [ivl, i1, i2],
            Axis::Y => [i0, ivl, i2],
            Axis::Z => [i0, i1, ivl],
        };
        Self { intervals, ..self }
    }

    /// Every interval grown by `d` at both ends (`ExpandAbsolute`; [`Extent1d::expanded`]),
    /// or `None` where an end leaves the finite range.
    #[must_use]
    pub fn expanded(self, d: f64) -> Option<Self> {
        let [i0, i1, i2] = self.intervals;
        Some(Self {
            intervals: [i0.expanded(d)?, i1.expanded(d)?, i2.expanded(d)?],
            ..self
        })
    }

    /// The box of `basis` holding both boxes' corners (`Union`); `None` where
    /// [`PseudoBox::bounding`] of the corners is.
    #[must_use]
    pub fn union(&self, other: &Self, basis: BoxBasis) -> Option<Self> {
        Self::bounding(basis, self.corners().into_iter().chain(other.corners()))
    }

    /// The basis.
    #[must_use]
    pub const fn basis(&self) -> &BoxBasis {
        &self.basis
    }

    /// The intervals along the three basis vectors.
    #[must_use]
    pub const fn intervals(&self) -> &[Extent1d; 3] {
        &self.intervals
    }

    /// Whether `p` is within `tol` of the box in each basis coordinate (`ContainsPoint3d`).
    #[must_use]
    pub fn contains_point(&self, p: Point3, tol: f64) -> bool {
        let [a0, a1, a2] = self.basis.coordinates(p);
        let [i0, i1, i2] = &self.intervals;
        i0.contains_value(a0, tol) && i1.contains_value(a1, tol) && i2.contains_value(a2, tol)
    }

    /// The point at normalised coordinates `(nx, ny, nz)`, 0 to 1 across each interval
    /// (`Evaluate`).
    #[must_use]
    pub fn evaluate(&self, nx: f64, ny: f64, nz: f64) -> Point3 {
        let [b0, b1, b2] = self.basis.vectors;
        let [i0, i1, i2] = &self.intervals;
        (b0 * i0.evaluate(nx) + b1 * i1.evaluate(ny) + b2 * i2.evaluate(nz)).to_point()
    }

    /// Where `p` lies against each interval (`ClassifyPoint3d`).
    #[must_use]
    pub fn classify_point(&self, p: Point3, tol: f64) -> [ExtentPointType; 3] {
        let [a0, a1, a2] = self.basis.coordinates(p);
        let [i0, i1, i2] = &self.intervals;
        [
            i0.classify_point(a0, tol),
            i1.classify_point(a1, tol),
            i2.classify_point(a2, tol),
        ]
    }

    /// The Euclidean distance from `p` to the box, 0 inside, NaN for a `p` not finite
    /// (`DistanceToPoint`).
    ///
    /// For a square basis the coordinates' gaps are the offsets. Otherwise the nearest
    /// point lies on a face, edge or vertex of the box that faces `p`: each is
    /// a set of coordinates held at an interval end with the others free, and the nearest
    /// point of its flat is a 0, 1 or 2 unknown least-squares solve. The distance is the
    /// least over the flats whose solve lands inside the box, so it is exact for a skew
    /// basis too (upstream intersected the face planes `p` is outside, which assumes square
    /// faces and on a skew box can exceed the distance to the nearest corner).
    ///
    /// A distance whose square overflows (a gap past about `1e154`) is taken on the box and
    /// point scaled by `2^-600`, exactly, and scaled back.
    #[must_use]
    pub fn distance_to_point(&self, p: Point3) -> f64 {
        if !p.is_finite() {
            return f64::NAN;
        }
        let d = self.distance_unscaled(p);
        if d.is_finite() {
            return d;
        }
        // 2^-600 and 2^600: powers of two, so the scaling itself rounds nothing (a value
        // under 2^-422 goes subnormal, far below a distance past 1e154)
        let down = f64::from_bits(0x1A70_0000_0000_0000);
        let up = f64::from_bits(0x6570_0000_0000_0000);
        let [i0, i1, i2] = self.intervals.map(|i| i.scaled(down));
        match (i0, i1, i2) {
            (Some(i0), Some(i1), Some(i2)) => {
                Self::new(self.basis, [i0, i1, i2]).distance_unscaled(p.map(|c| c * down)) * up
            }
            _ => d,
        }
    }

    /// [`PseudoBox::distance_to_point`] of a finite `p`, before any rescaling.
    fn distance_unscaled(&self, p: Point3) -> f64 {
        let a = self.basis.coordinates(p);
        if self
            .intervals
            .iter()
            .zip(a)
            .all(|(i, c)| i.contains_value(c, 0.0))
        {
            return 0.0;
        }
        // a square basis: the coordinates are distances, so the gap in each is the
        // nearest point's offset
        if self.basis.orthogonal {
            let gap2 = self
                .intervals
                .iter()
                .zip(a)
                .map(|(i, c)| {
                    let g = (i.min() - c).max(c - i.max()).max(0.0);
                    g * g
                })
                .sum::<f64>();
            return scx_num::vector3d::sqrt(gap2);
        }
        let [i0, i1, i2] = self.intervals;
        let [a0, a1, a2] = a;
        let [b0, b1, b2] = self.basis.vectors;
        let axes = [(i0, a0, b0), (i1, a1, b1), (i2, a2, b2)];
        // the faces p is outside of, as the end each coordinate is past (1 min, 2 max)
        let past = axes.map(|(iv, c, _)| {
            if c < iv.min() {
                1
            } else if c > iv.max() {
                2
            } else {
                0
            }
        });
        let mut best = f64::INFINITY;
        // each coordinate free (0), held at its min (1) or at its max (2)
        for code in 1_u8..27 {
            let held = [code % 3, code / 3 % 3, code / 9];
            // the nearest point is on a face p is outside of (its normal cone holds p)
            if !held.iter().zip(past).any(|(&h, e)| h != 0 && h == e) {
                continue;
            }
            let mut r = p.to_vec();
            let mut free = [(i0, b0); 2];
            let mut n_free = 0;
            for (&h, &(iv, _, v)) in held.iter().zip(&axes) {
                match h {
                    1 => r -= iv.min() * v,
                    2 => r -= iv.max() * v,
                    _ => {
                        if let Some(f) = free.get_mut(n_free) {
                            *f = (iv, v);
                        }
                        n_free += 1;
                    }
                }
            }
            let d = match (n_free, free) {
                (0, _) => r.length(),
                // along the edge: the unit vector's coordinate is the projection
                (1, [(iv, v), _]) => {
                    let t = r.dot(v);
                    if !iv.contains_value(t, 0.0) {
                        continue;
                    }
                    (r - t * v).length()
                }
                // across the face: the 2x2 Gram system of two unit vectors
                (2, [(iu, u), (iv, v)]) => {
                    let c = u.dot(v);
                    let (ru, rv) = (r.dot(u), r.dot(v));
                    let det = 1.0 - c * c;
                    let s = (ru - c * rv) / det;
                    let t = (rv - c * ru) / det;
                    if !iu.contains_value(s, 0.0) || !iv.contains_value(t, 0.0) {
                        continue;
                    }
                    (r - s * u - t * v).length()
                }
                _ => continue,
            };
            best = best.min(d);
        }
        best
    }

    /// Where the line `p + t v` crosses the box (`IntersectLine`, slab by slab), from the
    /// midpoint of the crossing parameters tested against the box.
    ///
    /// # Errors
    /// [`NumError::InvalidInput`] when `|v|² < SM_EFF_ZERO_SQ`.
    pub fn intersect_line(&self, p: Point3, v: Vec3) -> Result<LineHit> {
        // a point or direction not finite is no line (as `Extent3d::intersect_line`)
        if !p.is_finite() || !v.is_finite() || v.length_squared() < EFF_ZERO_SQ {
            return Err(NumError::invalid_input(
                "pseudo_box::PseudoBox::intersect_line",
                Invalid::UndefinedLine,
            ));
        }
        let [b0, b1, b2] = self.basis.vectors;
        let [i0, i1, i2] = &self.intervals;
        // the box's plane normals
        let normals = [b1.cross(b2), b2.cross(b0), b0.cross(b1)];
        // the min and max corners
        let min_pt = (i0.min() * b0 + i1.min() * b1 + i2.min() * b2).to_point();
        let max_pt = (i0.max() * b0 + i1.max() * b1 + i2.max() * b2).to_point();

        let slab = |n: Vec3| -> (f64, f64) {
            let ndv = n.dot(v);
            if ndv > EFF_ZERO {
                ((min_pt - p).dot(n) / ndv, (max_pt - p).dot(n) / ndv)
            } else if ndv < -EFF_ZERO {
                ((max_pt - p).dot(n) / ndv, (min_pt - p).dot(n) / ndv)
            } else {
                (-BIG_DOUBLE, BIG_DOUBLE)
            }
        };
        let [n0, n1, n2] = normals;
        let (tmin_x, tmax_x) = slab(n0);
        let (tmin_y, tmax_y) = slab(n1);
        let (tmin_z, tmax_z) = slab(n2);

        // the crossing runs from the largest entry to the smallest exit
        let d_min = max3(tmin_z, tmin_x, tmin_y);
        let d_max = min3(tmax_z, tmax_x, tmax_y);

        let mid = p + ((d_min + d_max) / 2.0) * v;
        let tol = EFF_ZERO * (1.0 + mid.max_dimension());
        Ok(if !self.contains_point(mid, tol) {
            LineHit::Miss
        } else if (d_min - d_max).abs() < EFF_ZERO {
            // the average makes the crossing exactly one parameter
            LineHit::Touch {
                t: (d_min + d_max) / 2.0,
            }
        } else if d_min < d_max {
            LineHit::Through {
                enter: d_min,
                exit: d_max,
            }
        } else {
            LineHit::Miss
        })
    }

    /// The longest interval length (`GetMaxDimension`).
    #[must_use]
    pub fn max_dimension(&self) -> f64 {
        let [i0, i1, i2] = &self.intervals;
        max3(i0.length(), i1.length(), i2.length())
    }

    /// The area of the face spanned by basis vectors 0 and 1 (`GetXYArea`).
    #[must_use]
    pub fn xy_area(&self) -> f64 {
        let [i0, i1, _] = &self.intervals;
        let [b0, b1, _] = self.basis.vectors;
        i0.length() * i1.length() * b0.cross(b1).length()
    }

    /// The volume, signed by the basis's handedness (`GetVolume`).
    #[must_use]
    pub fn volume(&self) -> f64 {
        let [i0, i1, i2] = &self.intervals;
        let [b0, b1, b2] = self.basis.vectors;
        i0.length() * i1.length() * i2.length() * b0.triple_product(b1, b2)
    }

    /// `SM_EFF_ZERO (1 + max_dimension)`: the tolerance upstream's flatness tests use when
    /// asked for `SM_EFF_ZERO`.
    #[must_use]
    pub fn relative_zero(&self) -> f64 {
        EFF_ZERO * (1.0 + self.max_dimension())
    }

    fn lengths(&self) -> [f64; 3] {
        self.intervals.map(|i| i.length())
    }

    /// The centre and the largest half length when every half interval length is below
    /// `tol` (`IsPointSized`).
    #[must_use]
    pub fn point_sized(&self, tol: f64) -> Option<PointSized> {
        let [d0, d1, d2] = self.lengths();
        (d0 / 2.0 < tol && d1 / 2.0 < tol && d2 / 2.0 < tol).then(|| PointSized {
            center: self.evaluate(0.5, 0.5, 0.5),
            deviation: max3(d0, d1, d2) / 2.0,
        })
    }

    /// The centre line when the second and third half interval lengths are below `tol`
    /// (`IsLinear`).
    #[must_use]
    pub fn linear(&self, tol: f64) -> Option<Linear> {
        let [_, d1, d2] = self.lengths();
        (d1 / 2.0 < tol && d2 / 2.0 < tol).then(|| Linear {
            point: self.evaluate(0.5, 0.5, 0.5),
            tangent: self.basis.vectors[0],
            deviation: if d1 > d2 { d1 } else { d2 } / 2.0,
        })
    }

    /// The centre plane when some half interval length is below `tol` (`IsPlanar`).
    #[must_use]
    pub fn planar(&self, tol: f64) -> Option<Planar> {
        let [d0, d1, d2] = self.lengths();
        let flat = |d: f64| d / 2.0 < tol;
        if !(flat(d0) || flat(d1) || flat(d2)) {
            return None;
        }
        // across the last flat interval (WR-790)
        let [b0, b1, b2] = self.basis.vectors;
        let normal = if !flat(d2) && flat(d1) {
            b2.cross(b0)
        } else if !flat(d2) && flat(d0) {
            b1.cross(b2)
        } else {
            b0.cross(b1)
        };
        Some(Planar {
            point: self.evaluate(0.5, 0.5, 0.5),
            normal,
            deviation: min3(d0, d1, d2) / 2.0,
        })
    }

    /// The least and the largest `n · x` over the points `x` of the box.
    fn span_along(&self, n: Vec3) -> (f64, f64) {
        let [b0, b1, b2] = self.basis.vectors;
        let [i0, i1, i2] = &self.intervals;
        let ends = |b: Vec3, i: &Extent1d| {
            let h = n.dot(b);
            let (p, q) = (i.min() * h, i.max() * h);
            if p < q { (p, q) } else { (q, p) }
        };
        let (l0, h0) = ends(b0, i0);
        let (l1, h1) = ends(b1, i1);
        let (l2, h2) = ends(b2, i2);
        (l0 + l1 + l2, h0 + h1 + h2)
    }

    /// The sum of the largest `|end|` of the three intervals. No point of the box is farther
    /// from the origin.
    fn reach(&self) -> f64 {
        let [i0, i1, i2] = &self.intervals;
        i0.max_dimension() + i1.max_dimension() + i2.max_dimension()
    }

    /// Whether the spans of the two boxes along a face normal of this box have a gap of
    /// `limit` or more.
    fn face_normal_separates(&self, other: &Self, limit: f64) -> bool {
        let [b0, b1, b2] = self.basis.vectors;
        [(b1, b2), (b2, b0), (b0, b1)].into_iter().any(|(u, v)| {
            let n = u.cross(v);
            let (lo, hi) = self.span_along(n);
            let (other_lo, other_hi) = other.span_along(n);
            let gap = (other_lo - hi).max(lo - other_hi);
            // `n` is not a unit vector, thus the limit has its length. An infinite gap is an
            // overflow and proves nothing. A NaN fails the two comparisons.
            gap < f64::INFINITY && gap >= limit * scx_num::vector3d::sqrt(n.length_squared())
        })
    }

    /// Whether a face plane of one box has the other box wholly outside it (`AreDisjoint`
    /// without a projection). `true` is a proven gap. `false` says only that no face plane
    /// separates them by more than the rounding, or by `SM_EFF_ZERO`.
    ///
    /// # The limit
    ///
    /// If the spans `n · x` of the two boxes are apart, the boxes are apart. This is true for
    /// each vector `n`, thus the rounding of the normal does not matter. Let `u = 2^-53`, and
    /// let `m` be the sum of the largest `|end|` of the six intervals. All errors here are
    /// distances, that is, they are divided by `|n|`:
    /// - The arithmetic has an error of `7 u m` or less: 3 for the dot product of `n` and a
    ///   unit basis vector, 1 for the product with an end, 2 for the sum of three terms and 1
    ///   for the difference of two spans.
    /// - The boxes are themselves rounded. An error of `8 u` in the length of each basis vector
    ///   moves a point by `8 u m` or less.
    /// - An error of `16 u m` in each interval end moves a point by `48 u m` or less, because
    ///   the three `|n · b| / |n|` have a sum of 3 or less.
    ///
    /// The sum is `63 u m`. The limit is `64 u m`, and the last unit holds the terms in `u²`.
    /// A box from points on a basis that is almost dependent can have larger errors in its
    /// ends. The caller must grow such a box.
    #[must_use]
    pub fn are_disjoint(&self, other: &Self) -> bool {
        // 64 u = 32 EPSILON; upstream's limit applies where it is larger
        let limit = EFF_ZERO.max(32.0 * f64::EPSILON * (self.reach() + other.reach()));
        self.face_normal_separates(other, limit) || other.face_normal_separates(self, limit)
    }

    /// Whether the spans of the two boxes along `n` have a gap that [`is_clear`].
    fn apart_along(&self, other: &Self, n: Vec3, limit: f64) -> bool {
        let (lo, hi) = self.span_along(n);
        let (other_lo, other_hi) = other.span_along(n);
        is_clear((other_lo - hi).max(lo - other_hi), n, limit)
    }

    /// The least and the largest `n · (x - eye)` over the points `x` of the box.
    fn span_from(&self, eye: Point3, n: Vec3) -> (f64, f64) {
        let at = n.dot(eye.to_vec());
        let (lo, hi) = self.span_along(n);
        (lo - at, hi - at)
    }

    /// The side of the plane through `eye` across `n` that holds the whole box: `Some(true)`
    /// for the side that `n` points to. `None` for a box that is not clear of the plane.
    fn side_of(&self, eye: Point3, n: Vec3, limit: f64) -> Option<bool> {
        let (lo, hi) = self.span_from(eye, n);
        if is_clear(lo, n, limit) {
            Some(true)
        } else if is_clear(-hi, n, limit) {
            Some(false)
        } else {
            None
        }
    }

    /// Whether a plane through `eye` shows a gap between the images of the two boxes. The
    /// planes tried hold an edge of this box and are turned a little to `other`. `facing` says
    /// that the two boxes are on one side of the plane through `eye` across `normal`. If so,
    /// the images are apart when a tried plane has the boxes on its two sides. If not, the
    /// images are apart when the boxes are on one side of it.
    fn edge_separates(
        &self,
        other: &Self,
        eye: Point3,
        normal: Vec3,
        facing: bool,
        limit: f64,
    ) -> bool {
        let [b0, b1, b2] = self.basis.vectors;
        let [r0, r1, r2, r3, r4, r5, _, r7] = self.corners().map(|c| c - eye);
        // the ends of `other` nearest to and farthest from the plane through the eye across `n`
        let ends = |n: Vec3| {
            let (lo, hi) = other.span_from(eye, n);
            if lo > 0.0 { (lo, hi) } else { (hi, lo) }
        };
        let (_, depth) = ends(normal);
        [
            (r0, b0),
            (r3, b0),
            (r4, b0),
            (r7, b0),
            (r0, b1),
            (r1, b1),
            (r4, b1),
            (r5, b1),
            (r0, b2),
            (r1, b2),
            (r2, b2),
            (r3, b2),
        ]
        .into_iter()
        .any(|(r, b)| {
            let n = r.cross(b);
            let (gap, end) = ends(n);
            // The two ends have one sign if the plane does not cut `other`. It touches this
            // box. In the image, half of the gap comes on each side of the turned plane.
            gap * end > 0.0 && {
                let n = n - normal * (0.5 * gap / depth);
                match (self.side_of(eye, n, limit), other.side_of(eye, n, limit)) {
                    (Some(s), Some(t)) => (s == t) != facing,
                    _ => false,
                }
            }
        })
    }

    /// Whether the images of the two boxes under `proj` have a gap between them
    /// (`AreProjectDisjoint`; `AreDisjoint` with a projection normal is the
    /// [`Projection::Parallel`] case). `true` is a proven gap. `false` says only that no gap
    /// larger than the rounding was found.
    ///
    /// The images are not computed: the rounding of a projected corner grows with the
    /// distance of the plane. Two points have one image exactly when one line of sight holds
    /// them, thus the test is on the boxes, and the distance of the plane does not matter:
    /// - [`Projection::Parallel`]: the spans of the boxes along an `n = normal × b` have a
    ///   gap, where `b` is a basis vector of a box. A step along `normal` keeps `n · x`.
    /// - [`Projection::Perspective`]: a plane through the eye has the images on its two
    ///   sides. Each box must be on one side of the plane through the eye parallel to the
    ///   view plane, because its image is unbounded otherwise. An eye on the view plane has
    ///   no images, and gives `false`.
    /// - [`Projection::Rotation`]: the spans of the boxes along the axis have a gap. A turn
    ///   about the axis keeps the height along it. Boxes that are apart only in their
    ///   distances from the axis give `false`.
    ///
    /// # The limit
    ///
    /// Let `u = 2^-53`, and let `m` be the sum of the largest `|end|` of the six intervals
    /// and, for a perspective, of the largest `|coordinate|` of the eye. For an `n` with no
    /// coordinate above 1, the errors of a gap are:
    /// - `11 u m` for the spans, and `2 u m` for their difference;
    /// - `3 u m` for the rounding of `normal × b`, because a step along `normal` from one box
    ///   to the other is not longer than `m`. The rounding of `n` does not matter for a
    ///   perspective, because the test is good for each plane through the eye;
    /// - `12 u` times the coordinate of the eye for `n · eye` and the difference with it. The
    ///   same limit, for the vector from the eye to `point`, tells an eye on the view plane.
    ///
    /// The sum is at most `16 u m`. The limit is `64 u m`, or `EFF_ZERO` where that is larger.
    /// The rest is for the rounding of the boxes themselves, as in
    /// [`PseudoBox::are_disjoint`].
    #[must_use]
    pub fn are_project_disjoint(&self, other: &Self, proj: &Projection) -> bool {
        let reach = self.reach() + other.reach();
        let limit = |size: f64| EFF_ZERO.max(32.0 * f64::EPSILON * size);
        match *proj {
            Projection::Parallel { normal, .. } => {
                let [a0, a1, a2] = self.basis.vectors;
                let [b0, b1, b2] = other.basis.vectors;
                [a0, a1, a2, b0, b1, b2]
                    .into_iter()
                    .any(|b| self.apart_along(other, normal.cross(b), limit(reach)))
            }
            Projection::Perspective { point, normal, eye } => {
                let to_plane = point - eye;
                let depth = normal.dot(to_plane).abs();
                let seen = is_clear(depth, *normal, limit(to_plane.max_dimension()));
                let limit = limit(reach + eye.max_dimension());
                match (
                    self.side_of(eye, *normal, limit),
                    other.side_of(eye, *normal, limit),
                ) {
                    (Some(s), Some(t)) if seen => {
                        self.edge_separates(other, eye, *normal, s == t, limit)
                            || other.edge_separates(self, eye, *normal, s == t, limit)
                    }
                    _ => false,
                }
            }
            Projection::Rotation { axis, .. } => self.apart_along(other, *axis, limit(reach)),
        }
    }

    /// Whether every corner is within `tol` of `other` (`IsContainedBy`).
    #[must_use]
    pub fn is_contained_by(&self, other: &Self, tol: f64) -> bool {
        self.corners().iter().all(|c| other.contains_point(*c, tol))
    }

    /// The six face planes, normals out of the box (`CalcPlanes`): the low and high face
    /// across basis vector 0, then 1, then 2, each through its face's centre.
    #[must_use]
    pub fn planes(&self) -> [Plane; 6] {
        let [b0, b1, b2] = self.basis.vectors;
        let [i0, i1, i2] = &self.intervals;
        let no_flip = self.basis.det > 0.0;
        let origin = b0 * i0.min() + b1 * i1.min() + b2 * i2.min();
        let vec0 = b0 * i0.length();
        let vec1 = b1 * i1.length();
        let vec2 = b2 * i2.length();

        // The cross product of two vectors of a checked basis is at least its determinant
        // long, so it always has a direction.
        let pair = |normal: Vec3, a: Vec3, b: Vec3, far: Vec3| {
            let n = normal.normalized().unwrap_or(UnitVec3::Z);
            let p_lo = (origin + 0.5 * (a + b)).to_point();
            let v_lo = if no_flip { -n } else { n };
            (Plane::new(p_lo, v_lo), Plane::new(p_lo + far, -v_lo))
        };
        let (p0, p1) = pair(b1.cross(b2), vec1, vec2, vec0);
        let (p2, p3) = pair(b2.cross(b0), vec2, vec0, vec1);
        let (p4, p5) = pair(b0.cross(b1), vec0, vec1, vec2);
        [p0, p1, p2, p3, p4, p5]
    }

    fn signed_axes(&self, refs: [Vec3; 3]) -> Option<[SignedAxis; 3]> {
        let mut map = [SignedAxis {
            axis: Axis::X,
            reversed: false,
        }; 3];
        for (m, b) in map.iter_mut().zip(self.basis.vectors) {
            let len = b.length();
            *m = Axis::ALL.into_iter().zip(refs).find_map(|(axis, r)| {
                let dot = b.dot(r) / len;
                if are_same(dot, 1.0) {
                    Some(SignedAxis {
                        axis,
                        reversed: false,
                    })
                } else if are_same(dot, -1.0) {
                    Some(SignedAxis {
                        axis,
                        reversed: true,
                    })
                } else {
                    None
                }
            })?;
        }
        Some(map)
    }

    /// For an orthogonal basis along the coordinate axes, the axis each basis vector runs
    /// along (`IsAxisAligned`).
    #[must_use]
    pub fn axis_map(&self) -> Option<[SignedAxis; 3]> {
        if !self.basis.orthogonal {
            return None;
        }
        self.signed_axes([Vec3::X, Vec3::Y, Vec3::Z])
    }

    /// For an orthogonal basis along `other`'s basis vectors, which of them each basis
    /// vector runs along (`AreAligned`).
    #[must_use]
    pub fn alignment_with(&self, other: &Self) -> Option<[SignedAxis; 3]> {
        if !self.basis.orthogonal {
            return None;
        }
        self.signed_axes(other.basis.vectors.map(|o| o / o.length()))
    }

    /// The corners: `000, 100, 110, 010`, then the same at the top of interval 2
    /// (`CalcCorners`).
    #[must_use]
    pub fn corners(&self) -> [Point3; 8] {
        let [b0, b1, b2] = self.basis.vectors;
        let [i0, i1, i2] = &self.intervals;
        // the min corner
        let c0 = (b0 * i0.min() + b1 * i1.min() + b2 * i2.min()).to_point();
        // vectors to the far corners
        let del0 = b0 * i0.length();
        let del1 = b1 * i1.length();
        let del2 = b2 * i2.length();
        let c1 = c0 + del0;
        let c2 = c1 + del1;
        let c3 = c0 + del1;
        [c0, c1, c2, c3, c0 + del2, c1 + del2, c2 + del2, c3 + del2]
    }

    /// The 12 edges as point pairs, in upstream's order (`GetEdges`).
    #[must_use]
    pub fn edges(&self) -> [(Point3, Point3); 12] {
        const N: [([f64; 3], [f64; 3]); 12] = [
            ([0.0, 0.0, 0.0], [0.0, 0.0, 1.0]),
            ([0.0, 0.0, 1.0], [0.0, 1.0, 1.0]),
            ([0.0, 1.0, 1.0], [0.0, 1.0, 0.0]),
            ([0.0, 1.0, 0.0], [0.0, 0.0, 0.0]),
            ([1.0, 0.0, 0.0], [1.0, 0.0, 1.0]),
            ([1.0, 0.0, 1.0], [1.0, 1.0, 1.0]),
            ([1.0, 1.0, 1.0], [1.0, 1.0, 0.0]),
            ([1.0, 1.0, 0.0], [1.0, 0.0, 0.0]),
            ([0.0, 0.0, 0.0], [1.0, 0.0, 0.0]),
            ([0.0, 0.0, 1.0], [1.0, 0.0, 1.0]),
            ([0.0, 1.0, 1.0], [1.0, 1.0, 1.0]),
            ([0.0, 1.0, 0.0], [1.0, 1.0, 0.0]),
        ];
        N.map(|([ax, ay, az], [bx, by, bz])| (self.evaluate(ax, ay, az), self.evaluate(bx, by, bz)))
    }

    /// The box `proj` projects this one to (`ProjectToPlane`): its basis puts x along the
    /// longest projected edge, its intervals hold the projected corners, and for a
    /// rotation the extreme points of the rotated edges.
    ///
    /// # Errors
    /// [`NumError::InvalidInput`] when the projected corners or basis vectors are not
    /// finite (a perspective eye on the plane) or no orthogonal frame can be built about
    /// the longest projected vector.
    pub fn project_to_plane(&self, proj: &Projection) -> Result<Self> {
        const OP: &str = "pseudo_box::PseudoBox::project_to_plane";
        let proj_point = proj.point();
        let proj_unit = *proj.unit_vector();
        if let Projection::Perspective { normal, eye, .. } = *proj {
            // Seen from the eye, a box reaching the plane through the eye parallel to the
            // view plane has an unbounded image: every corner must be strictly on one side.
            let sides = self.corners().map(|c| {
                let r = c - eye;
                let s = r.dot(*normal);
                let tol = EFF_ZERO * (1.0 + r.length());
                if s > tol {
                    1
                } else if s < -tol {
                    -1
                } else {
                    0
                }
            });
            if !(sides.iter().all(|&s| s == 1) || sides.iter().all(|&s| s == -1)) {
                return Err(NumError::invalid_input(OP, Invalid::Overflows));
            }
        }

        // projected vector * interval lengths, and the projected basis vectors, sorted by
        // length in upstream's insertion order
        let mut len = [0.0_f64; 4];
        let mut basis = [Vec3::ZERO; 4];
        for (ii, (b, ivl)) in self.basis.vectors.iter().zip(&self.intervals).enumerate() {
            let projected = match *proj {
                Projection::Parallel { normal, .. } => b.project_to_plane(*normal),
                Projection::Rotation { axis, x_axis, .. } => {
                    b.rotate_project_to_plane(*axis, *x_axis)
                }
                Projection::Perspective { point, normal, eye } => {
                    b.perspective_project_to_plane(point, point, *normal, eye)
                }
            };
            basis[3] = projected;
            len[3] = projected.length() * (ivl.max() - ivl.min());
            match ii {
                0 => {
                    basis[1] = basis[3];
                    len[1] = len[3];
                }
                1 => {
                    basis[2] = basis[3];
                    len[2] = len[3];
                    if len[2] > len[1] {
                        len[0] = len[2];
                        basis[0] = basis[2];
                    } else {
                        len[0] = len[1];
                        basis[0] = basis[1];
                        len[1] = len[2];
                        basis[1] = basis[2];
                    }
                }
                _ => {
                    if len[3] > len[0] {
                        len[2] = len[1];
                        basis[2] = basis[1];
                        len[1] = len[0];
                        basis[1] = basis[0];
                        len[0] = len[3];
                        basis[0] = basis[3];
                    } else if len[3] > len[1] {
                        len[2] = len[1];
                        basis[2] = basis[1];
                        len[1] = len[3];
                        basis[1] = basis[3];
                    } else {
                        len[2] = len[3];
                        basis[2] = basis[3];
                    }
                }
            }
        }
        if !basis.iter().take(3).all(|b| b.is_finite()) {
            return Err(NumError::invalid_input(OP, Invalid::Overflows));
        }

        let unit = |v: Vec3| v.normalized().map_or(Vec3::Z, |u| *u);
        let out_basis = if len[0] < EFF_ZERO {
            // every basis vector projects to (nearly) nothing
            BoxBasis::AXES
        } else {
            // x along the longest projected vector
            let x_cross_y = basis[0].cross(basis[1]);
            let x_cross_z = basis[0].cross(basis[2]);
            if x_cross_y.length_squared() > EFF_ZERO_SQ {
                // projected x and y are independent; a rejected basis leaves the axes
                BoxBasis::new(unit(basis[0]), unit(basis[1]), unit(x_cross_y))
                    .unwrap_or(BoxBasis::AXES)
            } else if x_cross_z.length_squared() > EFF_ZERO_SQ {
                // projected x and z are independent
                BoxBasis::new(unit(basis[0]), unit(basis[2]), unit(x_cross_z))
                    .unwrap_or(BoxBasis::AXES)
            } else {
                // any orthogonal basis about basis[0] with x and y in the projection plane
                let y_ref = match *proj {
                    Projection::Rotation { axis, x_axis, .. } => {
                        let x_cross_rot_axis = basis[0].cross(*axis);
                        let x_cross_x_axis = basis[0].cross(*x_axis);
                        if x_cross_rot_axis.length_squared() > x_cross_x_axis.length_squared() {
                            *axis
                        } else {
                            *x_axis
                        }
                    }
                    _ => basis[0].cross(proj_unit),
                };
                let [x, y, z] = basis[0].make_unit_ortho_vectors(Some(y_ref))?;
                // upstream does not refresh the orthogonality flag here: the fresh box's
                // `true`, which a unit orthogonal frame is
                BoxBasis::new(*x, *y, *z)
                    .ok_or(NumError::invalid_input(OP, Invalid::DependentAxes))?
            }
        };

        // size the new box by every projected corner
        let mut corners = self.corners();
        let mut sizer = Sizer::new(out_basis);
        for c in &mut corners {
            *c = c.project_point_to_plane(proj_point, proj_unit);
            if !c.is_finite() {
                return Err(NumError::invalid_input(OP, Invalid::Overflows));
            }
            sizer.add(*c);
        }
        if let Projection::Rotation {
            point: c_pt,
            axis: n,
            x_axis: x,
        } = *proj
        {
            add_rotated_edge_extrema(
                &corners,
                c_pt.to_vec(),
                *n,
                *x,
                proj_point,
                proj_unit,
                &mut sizer,
            );
        }
        sizer
            .finish()
            .ok_or(NumError::invalid_input(OP, Invalid::Empty))
    }

    /// The axis-aligned box holding this one (`SmExtent3d::Circumscribe`): copied interval
    /// by interval for an axis-aligned box, else the bounding box of the corners, `None`
    /// where a corner leaves the finite range.
    #[must_use]
    pub fn circumscribing_extent(&self) -> Option<Extent3d> {
        if let Some(map) = self.axis_map() {
            // basis `ii` runs along axis `m.axis`: its interval belongs there, negated when
            // reversed
            let mut ivls = self.intervals;
            for (ivl, m) in self.intervals.iter().zip(map) {
                if let Some(slot) = ivls.get_mut(axis_index(m.axis)) {
                    *slot = if m.reversed { ivl.negated() } else { *ivl };
                }
            }
            let [x, y, z] = ivls;
            return Some(Extent3d::from_intervals(x, y, z));
        }
        Extent3d::hull(self.corners())
    }
}

/// Whether `gap`, a difference of values `n · x`, is larger than its rounding: `limit` is for
/// an `n` with no coordinate above 1. An infinite gap is an overflow and proves nothing. A
/// NaN fails the two comparisons.
fn is_clear(gap: f64, n: Vec3, limit: f64) -> bool {
    gap < f64::INFINITY && gap >= limit * n.max_dimension().max(1.0)
}

const fn axis_index(axis: Axis) -> usize {
    match axis {
        Axis::X => 0,
        Axis::Y => 1,
        Axis::Z => 2,
    }
}

/// Adds the points of the 12 edges (between the projected `corners`) where a rotation about
/// (`c`, `n`) into the plane of `n` and `x` takes them furthest along the new box's first
/// two basis vectors: the roots in `(0, 1)` of a quadratic in the edge parameter.
#[allow(clippy::too_many_arguments)]
fn add_rotated_edge_extrema(
    corners: &[Point3; 8],
    c: Vec3,
    n: Vec3,
    x: Vec3,
    proj_point: Point3,
    proj_unit: Vec3,
    out: &mut Sizer,
) {
    let [a0, a1, _] = out.basis.vectors;
    let dcc = c.dot(c);
    let a0x = a0.dot(x);
    let a0n = a0.dot(n);
    let a1x = a1.dot(x);
    let a1n = a1.dot(n);

    for (i0, i1) in EDGE_CORNERS {
        let (Some(p0), Some(p1)) = (corners.get(i0), corners.get(i1)) else {
            continue;
        };
        let (p0, p1) = (p0.to_vec(), p1.to_vec());
        let p10 = p1 - p0;

        // the quadratic's terms that depend on the edge
        let p0p0 = p0.dot(p0);
        let p0p1 = p0.dot(p1);
        let p1p1 = p1.dot(p1);

        let p0p10 = p0.dot(p10);
        let p1p10 = p1.dot(p10);
        let p0n = p0.dot(n);
        let p1n = p1.dot(n);
        let p10n = p10.dot(n);
        let p0c = p0.dot(c);
        let p1c = p1.dot(c);
        let p10c = p10.dot(c);
        let cn = c.dot(n);

        let ax_ss_coef =
            (p0p10 * p0p10) - 2.0 * (p0p10 * p1p10) + (p1p10 * p1p10) + (p0n * p0n * p10n * p10n)
                - 2.0 * (p0n * p1n * p10n * p10n)
                + (p1n * p1n * p10n * p10n)
                + (p0p10 * p0n * -2.0 * p10n)
                - (p1p10 * p0n * -2.0 * p10n)
                - (p0p10 * p1n * -2.0 * p10n)
                + (p1p10 * p1n * -2.0 * p10n);
        let ax_s_coef = 2.0 * (p0p10 * p1p10) - 2.0 * (p0p10 * p0p10) - 2.0 * (p0p10 * -p10c)
            + 2.0 * (p1p10 * -p10c)
            - 2.0 * (p0p10 * p0n * -2.0 * p10n)
            + (p1p10 * p0n * -2.0 * p10n)
            - (-p10c * p0n * -2.0 * p10n)
            + (p0p10 * p1n * -2.0 * p10n)
            + (-p10c * p1n * -2.0 * p10n)
            - (p0p10 * -cn * -2.0 * p10n)
            + (p1p10 * -cn * -2.0 * p10n)
            - 2.0 * (p0n * p0n * p10n * p10n)
            + 2.0 * (p1n * p0n * p10n * p10n)
            - 2.0 * (p0n * -cn * p10n * p10n)
            + 2.0 * (p1n * -cn * p10n * p10n);
        let ax_const = 1.0 * (p0p10 * p0p10)
            + 2.0 * (p0p10 * -p10c)
            + 1.0 * (-p10c * -p10c)
            + 1.0 * (p0p10 * p0n * -2.0 * p10n)
            + 1.0 * (p0p10 * -cn * -2.0 * p10n)
            + 1.0 * (-p10c * p0n * -2.0 * p10n)
            + 1.0 * (-p10c * -cn * -2.0 * p10n)
            + 1.0 * (p0n * p0n * p10n * p10n)
            + 2.0 * (p0n * -cn * p10n * p10n)
            + 1.0 * (-cn * -cn * p10n * p10n);

        let an_ss_coef =
            1.0 * (p0p0 + p0n * -p0n) - 2.0 * (p0p1 + p1n * -p0n) + 1.0 * (p1p1 + p1n * -p1n);
        let an_s_coef = -2.0 * (p0p0 + p0n * -p0n) + 2.0 * (p0p1 + p1n * -p0n)
            - 2.0 * (-p0c + p0n * cn)
            + 2.0 * (-p1c + p1n * cn);
        let an_const = 1.0 * (p0p0 + p0n * -p0n) + 2.0 * (-p0c + p0n * cn) + 1.0 * (dcc + -cn * cn);

        // for both basis vectors
        for (ax, an) in [(a0x, a0n), (a1x, a1n)] {
            let coef = [
                ax * ax * ax_ss_coef - p10n * p10n * an * an * an_ss_coef,
                ax * ax * ax_s_coef - p10n * p10n * an * an * an_s_coef,
                ax * ax * ax_const - p10n * p10n * an * an * an_const,
            ];
            // solve A s² + B s + C = 0
            let scaled_zero = EFF_ZERO * (1.0 + max3(coef[0], coef[1], coef[2]));
            let roots = solve_quadratic(&coef, scaled_zero);
            let sols = roots.as_slice();
            for (mm, &s) in sols.iter().enumerate() {
                // unique roots strictly inside (0, 1) (`SM_IS_BETWEEN_TO_TOL(s, 0, 1,
                // SM_EFF_ZERO)`)
                let between = (0.0 + EFF_ZERO) < s && s < (1.0 - EFF_ZERO);
                let unique = mm == 0
                    || match sols {
                        [s0, s1, ..] => !is_zero_to_tol(s0 - s1, EFF_ZERO),
                        _ => true,
                    };
                if between && unique {
                    // the edge point, projected
                    let p = ((1.0 - s) * p0 + s * p1).to_point();
                    out.add(p.project_point_to_plane(proj_point, proj_unit));
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn unit_box() -> PseudoBox {
        PseudoBox::new(BoxBasis::AXES, [Extent1d::spanning(0.0, 1.0).unwrap(); 3])
    }

    #[test]
    fn dependent_basis_is_refused() {
        assert!(BoxBasis::new(Vec3::X, Vec3::Y, Vec3::X).is_none());
        assert!(BoxBasis::new(Vec3::X, Vec3::Y, Vec3::new(f64::NAN, 0.0, 1.0)).is_none());
        assert!(BoxBasis::new(Vec3::X * 2.0, Vec3::Y, Vec3::Z).is_some_and(|b| b.is_orthogonal()));
    }

    #[test]
    fn coordinates_invert_a_skew_basis() {
        let b = BoxBasis::new(Vec3::X, Vec3::new(1.0, 1.0, 0.0), Vec3::Z).unwrap();
        let [b0, b1, b2] = b.vectors();
        let p = (2.0 * b0 + 3.0 * b1 - 1.0 * b2).to_point();
        let [a0, a1, a2] = b.coordinates(p);
        assert!((a0 - 2.0).abs() < 1e-15 && (a1 - 3.0).abs() < 1e-15 && (a2 + 1.0).abs() < 1e-15);
    }

    #[test]
    fn distance_to_point_is_euclidean_for_a_cube() {
        let b = unit_box();
        assert!(b.distance_to_point(Point3::new(0.5, 0.5, 0.5)).abs() < 1e-15);
        assert!((b.distance_to_point(Point3::new(3.0, 0.5, 0.5)) - 2.0).abs() < 1e-15);
        assert!((b.distance_to_point(Point3::new(4.0, 5.0, 0.5)) - 5.0).abs() < 1e-14);
        assert!((b.distance_to_point(Point3::new(3.0, 3.0, 2.0)) - 3.0).abs() < 1e-14);
    }

    #[test]
    fn line_crossings_of_a_cube() {
        let b = unit_box();
        let hit = b
            .intersect_line(Point3::new(-1.0, 0.5, 0.5), Vec3::X)
            .unwrap();
        assert_eq!(
            hit,
            LineHit::Through {
                enter: 1.0,
                exit: 2.0
            }
        );
        let miss = b
            .intersect_line(Point3::new(-1.0, 2.0, 0.5), Vec3::X)
            .unwrap();
        assert_eq!(miss, LineHit::Miss);
        assert!(b.intersect_line(Point3::ORIGIN, Vec3::ZERO).is_err());
    }

    #[test]
    fn separated_boxes_are_disjoint() {
        let a = unit_box();
        let b = PseudoBox::new(BoxBasis::AXES, [Extent1d::spanning(2.0, 3.0).unwrap(); 3]);
        assert!(a.are_disjoint(&b) && b.are_disjoint(&a));
        assert!(!a.are_disjoint(&a));
        assert!(a.is_contained_by(&a.expanded(0.5).unwrap(), 0.0));
    }

    #[test]
    fn circumscribe_reversed_axes() {
        let basis = BoxBasis::new(-Vec3::Y, Vec3::X, Vec3::Z).unwrap();
        let b = PseudoBox::new(
            basis,
            [
                Extent1d::spanning(1.0, 2.0).unwrap(),
                Extent1d::spanning(3.0, 4.0).unwrap(),
                Extent1d::spanning(5.0, 6.0).unwrap(),
            ],
        );
        let e = b.circumscribing_extent().unwrap();
        assert_eq!((e.x_min(), e.x_max()), (3.0, 4.0));
        assert_eq!((e.y_min(), e.y_max()), (-2.0, -1.0));
        assert_eq!((e.z_min(), e.z_max()), (5.0, 6.0));
    }

    #[test]
    fn eye_on_the_plane_fails_the_projection() {
        let b = unit_box();
        let proj = Projection::Perspective {
            point: Point3::ORIGIN,
            normal: UnitVec3::Z,
            eye: Point3::new(0.5, 0.5, 0.0),
        };
        assert!(b.project_to_plane(&proj).is_err());
        assert!(!b.are_project_disjoint(&b, &proj));
    }
}
