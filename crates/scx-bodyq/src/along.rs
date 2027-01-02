// Written for solidcorex. Apache-2.0.
//! What [`tangent_all_along`](crate::tangent_all_along) and
//! [`continuity`](crate::continuity) share (research 74 §25): each face's normal field as a
//! closed form of a point, the curvature of its normal section across the edge, the edge's
//! curve as a Taylor model over a piece of its interval, and the adaptive proof over the
//! pieces.
//!
//! **The faces at a point of the edge.** At the edge curve's point `p = C(t)` each analytic
//! face's surface is reached along its own normal field: the unit normal `n0(p)` of the
//! level sets of its distance (the plane's axis; the radial direction of a cylinder; the
//! direction from a sphere's centre; a cone's slant normal; a torus's direction from its tube
//! circle) and the signed distance `delta0(p)`, so the foot is `p - delta0 n0` and the
//! surface's normal there is `n0`, exactly. Nothing is solved and no pcurve is read: the
//! same closed forms take a NURBS edge curve as well as an analytic one. A NURBS face has no
//! such field: `Unsupported`.
//!
//! **The section across the edge.** At a foot `p*` with oriented normal `n`, the direction
//! across the edge is `w = n x T` (normalised), `T` the curve's tangent. The surface's height
//! `z(a)` over the line `p* + a w`, along `n`, solves `F(p* + a w + z(a) n) = 0` for its
//! implicit polynomial `F`; with `z(0) = z'(0) = 0`, each coefficient `z_k` (`k = 2, 3, 4`)
//! is `-E_k / g`, `E_k` the `a^k` coefficient of `F` with `z_k` still 0 and `g` the
//! derivative of `F` along `n`: `F`'s `a^k` coefficient is linear in `z_k`. The section's
//! curvature, its arc-length derivative and that derivative's are `2 z2`, `6 z3` and
//! `24 z4 - 24 z2^3`.
//!
//! **One code, two rings.** Every formula is written over [`Num`]: an [`Ivl`] gives a
//! certified bracket at one parameter, a [`TmN`] an enclosure over a piece that keeps the
//! correlation of the quantities built from one curve (a constant angle cancels to rounding
//! over a whole piece, where intervals would not shrink with it).

use core::ops::{Add, Mul, Sub};

use scx_brep::{Brep, EdgeId, EdgeShape, Entity, FaceId, UseGeom};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::expansion::Expansion;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::interval::{Ivl, round_up};
use scx_num::jet::CurveJet;
use scx_num::taylor_model::TmN;
use scx_num::trig::Trig;
use scx_num::vector3d::Vec3;
use scx_nurbs::Approach;
use scx_surface::Surface;

use crate::error::{BodyqError, BodyqRefusal, BodyqUnsupported};
use crate::form::Form;
use crate::net_use::{NetUse, Reading, blocks};
use crate::tangent::Image;

/// The Taylor models' coefficient count: degree 5 in a piece's parameter.
pub(crate) const N: usize = 6;

/// A Taylor model of the edge's parameter over one piece.
pub(crate) type Tm = TmN<N>;

/// A number the formulas run over: a range at one parameter ([`Ivl`]) or a function of the
/// parameter over a piece ([`TmN`]). Each operation encloses the exact one.
pub(crate) trait Num:
    Copy + Add<Output = Self> + Sub<Output = Self> + Mul<Output = Self>
{
    /// The constant `x`.
    fn of(x: Ivl) -> Self;
    /// `1 / self`, where its range excludes 0.
    fn inv(self) -> Option<Self>;
    /// The square root, where its range is positive.
    fn root(self) -> Option<Self>;

    /// The number `x`, exact.
    fn num(x: f64) -> Self {
        Self::of(Ivl::from(x))
    }
}

impl Num for Ivl {
    fn of(x: Ivl) -> Self {
        x
    }

    fn inv(self) -> Option<Self> {
        (self.lo > 0.0 || self.hi < 0.0).then(|| Ivl::from(1.0) / self)
    }

    fn root(self) -> Option<Self> {
        self.is_positive().then(|| self.sqrt())
    }
}

impl<const M: usize> Num for TmN<M> {
    fn of(x: Ivl) -> Self {
        Self::constant(x)
    }

    fn inv(self) -> Option<Self> {
        let r = TmN::range(&self);
        (r.lo > 0.0 || r.hi < 0.0).then(|| self.recip())
    }

    fn root(self) -> Option<Self> {
        TmN::range(&self).is_positive().then(|| self.sqrt_tm())
    }
}

/// `v`'s coordinates as constants.
fn lift<T: Num>(v: Vec3) -> Vec3<T> {
    Vec3::new(T::num(v.x), T::num(v.y), T::num(v.z))
}

/// `v` normalised, where its length is positive.
fn unit<T: Num>(v: Vec3<T>) -> Option<Vec3<T>> {
    let inv = v.dot(v).root()?.inv()?;
    Some(v * inv)
}

// ---- a face's normal field ------------------------------------------------------------------

/// An analytic surface's kind and sizes, as its normal field reads them.
#[derive(Clone, Copy, Debug)]
enum Shape {
    Plane,
    Cylinder {
        r: f64,
    },
    /// `rho = r + k h`; `c = 1 / sqrt(1 + k^2)`, the slant normal's scale. `k` encloses the
    /// surface's stored slope (`tan` of the half-angle, to a few ulps).
    Cone {
        r: f64,
        k: Ivl,
        c: Ivl,
    },
    Sphere {
        r: f64,
    },
    Torus {
        major: f64,
        minor: f64,
    },
}

/// A face's surface as a normal field: `n0(p)`, `delta0(p)`, and its implicit polynomial.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Field {
    o: Vec3,
    x: Vec3,
    y: Vec3,
    /// The axis heights are measured along: the frame's z times the surface's sense (the
    /// plane's own z).
    z: Vec3,
    shape: Shape,
    /// The face's oriented normal is `sign * n0` (the natural normal's sign times the face's
    /// orientation across the edge, [`Faces::of`]).
    sign: f64,
}

/// The normal field at a point: `n0` and the signed distance along it.
pub(crate) struct Foot<T> {
    pub(crate) n0: Vec3<T>,
    pub(crate) delta: T,
}

impl Field {
    /// `surface`'s field, and the sign of its natural normal against `n0`; `None` for a
    /// NURBS surface (or a kind this does not know yet).
    pub(crate) fn of(surface: &Surface) -> Option<(Self, f64)> {
        let at = |frame: &scx_num::frame::Frame, s: f64, shape| {
            (
                Self {
                    o: frame.origin() - scx_num::vector3d::Point3::ORIGIN,
                    x: *frame.x(),
                    y: *frame.y(),
                    z: *frame.z() * s,
                    shape,
                    sign: 1.0,
                },
                s,
            )
        };
        Some(match surface {
            Surface::Plane(p) => at(p.frame(), 1.0, Shape::Plane),
            Surface::Cylinder(c) => at(
                c.frame(),
                c.sense().sign(),
                Shape::Cylinder { r: c.radius().mm() },
            ),
            Surface::Cone(c) => {
                let t = fmath::tan(c.half_angle());
                // tan rounds to within an ulp or two; four ulps out each way covers it
                let mut k = Ivl::outward_ulp(t, t);
                for _ in 0..3 {
                    k = Ivl::outward_ulp(k.lo, k.hi);
                }
                let c2 = Ivl::from(1.0) + k * k;
                let scale = Ivl::from(1.0) / c2.sqrt();
                at(
                    c.frame(),
                    c.sense().sign(),
                    Shape::Cone {
                        r: c.radius().mm(),
                        k,
                        c: scale,
                    },
                )
            }
            Surface::Sphere(s) => at(
                s.frame(),
                s.sense().sign(),
                Shape::Sphere { r: s.radius().mm() },
            ),
            Surface::Torus(t) => at(
                t.frame(),
                t.sense().sign(),
                Shape::Torus {
                    major: t.major().mm(),
                    minor: t.minor().mm(),
                },
            ),
            Surface::Procedural(p) => return Self::spindle(p),
            _ => return None,
        })
    }

    /// The field of a procedural revolution that is one part of a spindle torus
    /// ([`Revolution::spindle`](scx_surface::Revolution::spindle): its generator a circle
    /// whose plane holds the axis and which crosses the axis, the whole generator on one side
    /// of it), and the sign of the surface's natural normal against `n0`: the torus's field
    /// with the tube centre the circle's, `R` from the axis on the generator's side (the
    /// apple) or across it (the lemon, a negative major radius); `None` for any other
    /// procedural surface. The torus's sizes are the circle's as the view reads them (its
    /// centre's distance from the axis rounded once); the edge points the field is read at
    /// lie off the surface by their own accuracy, far more than that rounding.
    ///
    /// The sign is the natural normal's (`S_u x S_v`, [`Procedural::normal`]) against `n0`
    /// at the generator's middle on the turn's start: the two are parallel there, so their
    /// unit dot product is 1 or -1 up to the roundings of two evaluations; one further than
    /// half from either (a generator that does not point there) gives no field.
    fn spindle(p: &scx_surface::Procedural) -> Option<(Self, f64)> {
        let scx_surface::Definition::Revolution(r) = p.definition() else {
            return None;
        };
        let view = r.spindle()?;
        let major = match view.generator_part()? {
            scx_surface::TorusPart::Apple => view.major().mm(),
            scx_surface::TorusPart::Lemon => -view.major().mm(),
        };
        let frame = view.frame();
        let field = Self {
            o: frame.origin() - scx_num::vector3d::Point3::ORIGIN,
            x: *frame.x(),
            y: *frame.y(),
            z: *frame.z(),
            shape: Shape::Torus {
                major,
                minor: view.minor().mm(),
            },
            sign: 1.0,
        };
        let range = r.range();
        let uv = scx_num::vector2d::Point2::new(0.0, 0.5 * (range.min() + range.max()));
        let natural = p.normal(uv, [Approach::Above; 2])?.as_vec();
        let at = p.point(uv) - scx_num::vector3d::Point3::ORIGIN;
        let n0 = field.foot::<Ivl>(lift(at))?.n0;
        let dot = Vec3::new(n0.x.mid(), n0.y.mid(), n0.z.mid()).dot(natural);
        let sense = if dot > 0.5 {
            1.0
        } else if dot < -0.5 {
            -1.0
        } else {
            return None;
        };
        // the frame's z times the sense, as every other field holds it
        Some((
            Self {
                z: field.z * sense,
                ..field
            },
            sense,
        ))
    }

    /// Whether every rotation about the line through `o` along `z` maps the field to itself,
    /// exactly, as its closed forms read it (not to a tolerance). A plane's field reads only
    /// its normal, so the normal must be parallel to `z`. A sphere's field reads only its
    /// centre, so the centre must lie on the line. A cylinder's, cone's or torus's field reads
    /// its whole frame: the frame's z must be parallel to `z`, its origin on the line, and the
    /// frame exactly orthonormal, so that its radial part is the exact projection off the
    /// axis. Every test is exact ([`Expansion`]).
    pub(crate) fn turns_about(&self, o: Vec3, z: Vec3) -> bool {
        match self.shape {
            Shape::Plane => parallel(self.z, z),
            Shape::Sphere { .. } => on_line(self.o, o, z),
            Shape::Cylinder { .. } | Shape::Cone { .. } | Shape::Torus { .. } => {
                parallel(self.z, z) && on_line(self.o, o, z) && orthonormal(self.x, self.y, self.z)
            }
        }
    }

    /// `surface`'s field oriented as its natural normal; `None` where [`Field::of`] is.
    pub(crate) fn natural(surface: &Surface) -> Option<Self> {
        let (mut f, sense) = Self::of(surface)?;
        f.sign = sense;
        Some(f)
    }

    /// `n0` and `delta0` at `p` (a point's coordinates); `None` where the field has no
    /// direction (the axis of a cylinder or cone, a sphere's centre, a torus's tube circle)
    /// or the range is too wide to tell.
    pub(crate) fn foot<T: Num>(&self, p: Vec3<T>) -> Option<Foot<T>> {
        let d = p - lift(self.o);
        let radial = |d: Vec3<T>| {
            let (xl, yl) = (d.dot(lift(self.x)), d.dot(lift(self.y)));
            let rho = (xl * xl + yl * yl).root()?;
            let inv = rho.inv()?;
            Some((
                (lift::<T>(self.x) * xl + lift::<T>(self.y) * yl) * inv,
                rho,
                inv,
            ))
        };
        Some(match self.shape {
            Shape::Plane => Foot {
                n0: lift(self.z),
                delta: d.dot(lift(self.z)),
            },
            Shape::Cylinder { r } => {
                let (e, rho, _) = radial(d)?;
                Foot {
                    n0: e,
                    delta: rho - T::num(r),
                }
            }
            Shape::Cone { r, k, c } => {
                let (e, rho, _) = radial(d)?;
                let h = d.dot(lift(self.z));
                let (k, c) = (T::of(k), T::of(c));
                Foot {
                    n0: (e - lift::<T>(self.z) * k) * c,
                    delta: c * (rho - T::num(r) - k * h),
                }
            }
            Shape::Sphere { r } => {
                let l = d.dot(d).root()?;
                Foot {
                    n0: d * l.inv()?,
                    delta: l - T::num(r),
                }
            }
            Shape::Torus { major, minor } => {
                let (_, rho, inv) = radial(d)?;
                let h = d.dot(lift(self.z));
                let (xl, yl) = (d.dot(lift(self.x)), d.dot(lift(self.y)));
                let f = T::num(1.0) - T::num(major) * inv;
                let q =
                    (lift::<T>(self.x) * xl + lift::<T>(self.y) * yl) * f + lift::<T>(self.z) * h;
                let off = rho - T::num(major);
                let l = (off * off + h * h).root()?;
                Foot {
                    n0: q * l.inv()?,
                    delta: l - T::num(minor),
                }
            }
        })
    }

    /// A cone's squared distance from `p` to its apex, the most `p` is from the cone: what
    /// bounds the foot where [`Field::foot`] has no direction near the apex. `None` for
    /// other surfaces.
    fn apex_reach2<T: Num>(&self, p: Vec3<T>) -> Option<T> {
        let Shape::Cone { r, k, .. } = self.shape else {
            return None;
        };
        // the radius `r + k h` is zero at the apex's height
        let h0 = Ivl::from(-r) / k;
        let at = |x: f64| T::of(Ivl::from(x) * h0);
        let apex = Vec3::new(at(self.z.x), at(self.z.y), at(self.z.z)) + lift(self.o);
        let w = p - apex;
        Some(w.dot(w))
    }

    /// The implicit polynomial `F` at a point given by its series: zero on the surface, its
    /// gradient a positive or negative multiple of `n0` there.
    fn implicit<T: Num>(&self, q: Vec3<Ser<T>>) -> Ser<T> {
        let c = |x: f64| Ser::constant(T::num(x));
        let dot = |a: Vec3<Ser<T>>, v: Vec3| a.x * c(v.x) + a.y * c(v.y) + a.z * c(v.z);
        let d = Vec3::new(q.x - c(self.o.x), q.y - c(self.o.y), q.z - c(self.o.z));
        let planar = |d: Vec3<Ser<T>>| {
            let (xl, yl) = (dot(d, self.x), dot(d, self.y));
            xl * xl + yl * yl
        };
        match self.shape {
            Shape::Plane => dot(d, self.z),
            Shape::Cylinder { r } => planar(d) - Ser::constant(T::num(r) * T::num(r)),
            Shape::Cone { r, k, .. } => {
                let s = Ser::constant(T::num(r)) + Ser::constant(T::of(k)) * dot(d, self.z);
                planar(d) - s * s
            }
            Shape::Sphere { r } => {
                d.x * d.x + d.y * d.y + d.z * d.z - Ser::constant(T::num(r) * T::num(r))
            }
            Shape::Torus { major, minor } => {
                let dd = d.x * d.x + d.y * d.y + d.z * d.z;
                let rr = Ser::constant(T::num(major)) * Ser::constant(T::num(major))
                    - Ser::constant(T::num(minor)) * Ser::constant(T::num(minor));
                let s = dd + rr;
                let four_r2 = Ser::constant(T::num(4.0) * T::num(major) * T::num(major));
                s * s - four_r2 * planar(d)
            }
        }
    }

    /// The normal section's curvature `kappa`, its arc-length derivative and that
    /// derivative's at the foot `foot` with oriented normal `n`, across the unit direction `w`
    /// (square to `n`).
    pub(crate) fn bends<T: Num>(&self, foot: Vec3<T>, n: Vec3<T>, w: Vec3<T>) -> Option<[T; 3]> {
        let zero = T::num(0.0);
        // g: F's derivative along n at the foot
        let along = |dir: Vec3<T>, z: [T; 3]| {
            let comp = |p: T, d: T, nk: T| Ser {
                c: [p, d, z[0] * nk, z[1] * nk, z[2] * nk],
            };
            Vec3::new(
                comp(foot.x, dir.x, n.x),
                comp(foot.y, dir.y, n.y),
                comp(foot.z, dir.z, n.z),
            )
        };
        let [_, g, ..] = self.implicit(along(n, [zero; 3])).c;
        let ginv = g.inv()?;
        let mut z = [zero; 3];
        for k in 0..3 {
            let e = self.implicit(along(w, z)).c;
            let ek = e.get(k + 2).copied().unwrap_or(zero);
            if let Some(zk) = z.get_mut(k) {
                *zk = zero - ek * ginv;
            }
        }
        let [z2, z3, z4] = z;
        Some([
            T::num(2.0) * z2,
            T::num(6.0) * z3,
            T::num(24.0) * z4 - T::num(24.0) * z2 * z2 * z2,
        ])
    }
}

// ---- power series in the across-edge parameter ----------------------------------------------

/// A power series in `a` to `a^4`, its coefficients numbers of `T`.
#[derive(Clone, Copy)]
struct Ser<T> {
    c: [T; 5],
}

impl<T: Num> Ser<T> {
    fn constant(x: T) -> Self {
        let z = T::num(0.0);
        Self { c: [x, z, z, z, z] }
    }
}

impl<T: Num> Add for Ser<T> {
    type Output = Self;
    fn add(self, o: Self) -> Self {
        let mut c = self.c;
        for (x, y) in c.iter_mut().zip(o.c) {
            *x = *x + y;
        }
        Self { c }
    }
}

impl<T: Num> Sub for Ser<T> {
    type Output = Self;
    fn sub(self, o: Self) -> Self {
        let mut c = self.c;
        for (x, y) in c.iter_mut().zip(o.c) {
            *x = *x - y;
        }
        Self { c }
    }
}

impl<T: Num> Mul for Ser<T> {
    type Output = Self;
    fn mul(self, o: Self) -> Self {
        let c = core::array::from_fn(|k| {
            self.c
                .iter()
                .take(k + 1)
                .zip(o.c.iter().take(k + 1).rev())
                .fold(T::num(0.0), |s, (&x, &y)| s + x * y)
        });
        Self { c }
    }
}

/// A vector's coordinates, exactly.
fn exact(v: Vec3) -> [Expansion; 3] {
    [Expansion::of(v.x), Expansion::of(v.y), Expansion::of(v.z)]
}

/// Whether `a x b` is exactly zero.
fn cross_zero(a: &[Expansion; 3], b: &[Expansion; 3]) -> bool {
    let [a0, a1, a2] = a;
    let [b0, b1, b2] = b;
    [(a1, b2, a2, b1), (a2, b0, a0, b2), (a0, b1, a1, b0)]
        .into_iter()
        .all(|(p, q, r, s)| p.mul(q).sub(&r.mul(s)).sign() == 0)
}

/// Whether `a` and `b` are exactly parallel (either way).
fn parallel(a: Vec3, b: Vec3) -> bool {
    cross_zero(&exact(a), &exact(b))
}

/// Whether the point `p` lies exactly on the line through `o` along `z`.
fn on_line(p: Vec3, o: Vec3, z: Vec3) -> bool {
    let d = [
        Expansion::difference(p.x, o.x),
        Expansion::difference(p.y, o.y),
        Expansion::difference(p.z, o.z),
    ];
    cross_zero(&d, &exact(z))
}

/// Whether `x`, `y` and `z` are exactly orthonormal.
fn orthonormal(x: Vec3, y: Vec3, z: Vec3) -> bool {
    let dot = |a: &[Expansion; 3], b: &[Expansion; 3]| {
        let [a0, a1, a2] = a;
        let [b0, b1, b2] = b;
        a0.mul(b0).add(&a1.mul(b1)).add(&a2.mul(b2))
    };
    let (x, y, z) = (exact(x), exact(y), exact(z));
    let one = Expansion::of(1.0);
    [(&x, &y), (&y, &z), (&z, &x)]
        .into_iter()
        .all(|(a, b)| dot(a, b).sign() == 0)
        && [&x, &y, &z]
            .into_iter()
            .all(|a| dot(a, a).sub(&one).sign() == 0)
}

// ---- the edge and its two faces --------------------------------------------------------------

/// The two faces across an edge.
pub(crate) enum Faces<'a> {
    /// One analytic surface on both sides with one oriented normal field (a seam, or two
    /// faces of one surface): every drop across the edge is exactly 0.
    Same,
    /// Two fields, each signed to its face's orientation across the edge.
    Two(Box<[Field; 2]>),
    /// At least one face with no field (a NURBS face, a blend), each such face's normal read
    /// from its use's pcurve on its NURBS form ([`NetUse`]). Only the angle between the
    /// normals is read this way.
    Uses {
        /// Face a's and face b's.
        sides: Box<[Side<'a>; 2]>,
        /// The first face read through its use.
        net: FaceId,
    },
}

/// One face across the edge, by how its normal is read.
pub(crate) enum Side<'a> {
    /// A closed-form field of the edge curve's point.
    Field(Field),
    /// The use's pcurve on the face's NURBS form.
    Net(NetUse<'a>),
}

/// An edge to run along: its curve, its interval and where to cut it first (a NURBS curve's
/// interior knots), and its two faces.
pub(crate) struct Edge<'a> {
    pub(crate) curve: &'a Curve,
    /// The curve as a polynomial curve over a number where it is a rational NURBS curve whose
    /// weights are all one number ([`polynomial_twin`]): the same curve, whose models over a
    /// piece have no remainder past its degree.
    poly: Option<(Curve, f64)>,
    pub(crate) lo: f64,
    pub(crate) hi: f64,
    pub(crate) faces: Faces<'a>,
    /// Whether [`Edge::pieces_with`] pays for the lists it walks: an edge read by
    /// [`Edge::metered`] beside a face read through its use, or by [`Edge::across_metered`].
    walks: bool,
}

/// `curve` as a polynomial curve over a number, where it is a rational NURBS curve whose weights
/// are all one number: the same curve exactly. It is that of the control points over 1 where they
/// are no distance from it ([`NurbsCurve::as_polynomial`](scx_nurbs::NurbsCurve::as_polynomial)).
/// Else the products it is made of are rounded, and it is that of the products over the weight,
/// both scaled by one power of two: the distance stated bounds no derivative.
/// Read over a piece as a rational curve, its jets are quotients of interval sums whose
/// widths grow with the piece far faster than the curve bends: a blend rim's degree-3 curve
/// stored with unit weights halved its pieces to 1/256 of its span for its gap (PF2897).
fn polynomial_twin(curve: &Curve) -> Option<(Curve, f64)> {
    let Curve::Nurbs(n) = curve else { return None };
    if !n.is_rational() {
        return None;
    }
    let (poly, apart) = n.as_polynomial()?;
    let (poly, by) = if apart == 0.0 {
        (poly.into_owned(), 1.0)
    } else {
        let (h, w) = scx_nurbs::homogeneous_near_one(n.weighted_points()?, n.weights()?)?;
        let knots = n.knot_vector().clone();
        (
            scx_nurbs::NurbsCurve::new(knots, h, None).ok()?,
            *w.first()?,
        )
    };
    Some((Curve::Nurbs(std::sync::Arc::new(poly)), by))
}

impl Faces<'_> {
    /// The faces on surfaces `a` and `b`, face b's natural normal turned where `turn` is
    /// `-1` (its use runs the same way along the edge as face a's).
    ///
    /// One analytic surface oriented alike on both sides is [`Faces::Same`]: its normal is
    /// a function of the point, so the two sides agree to every order. A NURBS surface has no
    /// field: `Unsupported` here; [`Edge::of`] reads such a face through its use.
    pub(crate) fn between(
        [(sa, fa), (sb, fb)]: [(&Surface, FaceId); 2],
        turn: f64,
    ) -> Result<Self, BodyqError> {
        if sa == sb && turn > 0.0 && Field::of(sa).is_some() {
            return Ok(Self::Same);
        }
        let field = |s: &Surface, f: FaceId| {
            Field::of(s).ok_or(BodyqError::Unsupported(BodyqUnsupported::Nurbs {
                at: Entity::Face(f),
            }))
        };
        let (mut a, ka) = field(sa, fa)?;
        let (mut b, kb) = field(sb, fb)?;
        a.sign = ka;
        b.sign = kb * turn;
        Ok(Self::Two(Box::new([a, b])))
    }
}

impl<'a> Faces<'a> {
    /// [`Faces::between`], where a surface with no field may be read through its NURBS form
    /// along `pcurve`, the curve's image on it at the curve's own parameter over `interval`
    /// (as [`Edge::of`] reads a face through its use), with the sense the face's loop runs it
    /// in. Face a's normal is its natural one, face b's turned where `turn` is `-1`. The sense
    /// is each use's own and says only which side of the pcurve the face is on, so which span a
    /// pcurve along a knot line is read on; `turn` says only how the two normals compare. A
    /// surface with neither a field nor a net and a pcurve is `Unsupported`.
    pub(crate) fn between_read(
        [(sa, fa, pa), (sb, fb, pb)]: [(&'a Surface, FaceId, Option<Image<'a>>); 2],
        interval: Extent1d,
        turn: f64,
    ) -> Result<Self, BodyqError> {
        if Field::of(sa).is_some() && Field::of(sb).is_some() {
            return Self::between([(sa, fa), (sb, fb)], turn);
        }
        let side = |s: &'a Surface, f: FaceId, p: Option<Image<'a>>, k: f64| {
            if let Some((mut field, sense)) = Field::of(s) {
                field.sign = sense * k;
                return Ok(Side::Field(field));
            }
            match (Form::of(s), p) {
                (Some(net), Some((p, run))) => Ok(Side::Net(NetUse::new(net, p, interval, run, k))),
                _ => Err(BodyqError::Unsupported(BodyqUnsupported::Nurbs {
                    at: Entity::Face(f),
                })),
            }
        };
        let net = if Field::of(sa).is_none() { fa } else { fb };
        Ok(Self::Uses {
            sides: Box::new([side(sa, fa, pa, 1.0)?, side(sb, fb, pb, turn)?]),
            net,
        })
    }
}

impl<'a> Edge<'a> {
    /// The part `[lo, hi]` of `curve`, with `faces` across it.
    pub(crate) fn across(curve: &'a Curve, lo: f64, hi: f64, faces: Faces<'a>) -> Self {
        Self {
            curve,
            poly: polynomial_twin(curve),
            lo,
            hi,
            faces,
            walks: false,
        }
    }

    /// [`Edge::across`], for sides read beside it: every list [`Edge::pieces_with`] walks for them, and
    /// every line of a net it looks for a crossing of, is paid for before it is walked.
    pub(crate) fn across_metered(curve: &'a Curve, lo: f64, hi: f64, faces: Faces<'a>) -> Self {
        Self {
            walks: true,
            ..Self::across(curve, lo, hi, faces)
        }
    }

    /// `edge` of `body`.
    ///
    /// The faces' normals are oriented coherently across the edge: face a's natural normal
    /// as it is, face b's as it is where its use runs the other way along the edge from face
    /// a's (two faces of an oriented sheet), turned where both run the same way.
    pub(crate) fn of(body: &'a Brep, edge: EdgeId) -> Result<Self, BodyqError> {
        Self::paid(body, edge, &mut |_| Ok(()))
    }

    /// [`Edge::of`], what it walks beside a face read through its use paid for before it is walked,
    /// and what [`Edge::pieces_with`] walks later too: the face's uses up to the edge's, the lines
    /// of its form, the knots and pieces of the pcurve and of the edge's curve. Between two faces
    /// with fields there is nothing to pay.
    ///
    /// # Errors
    ///
    /// [`Edge::of`]'s, `budget`'s and `stop`'s.
    pub(crate) fn metered(
        body: &'a Brep,
        edge: EdgeId,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, BodyqError> {
        let mut e = Self::paid(body, edge, &mut metered(budget, stop))?;
        e.walks = matches!(e.faces, Faces::Uses { .. });
        Ok(e)
    }

    /// [`Edge::of`], `pay` asked before each step of what it walks beside a face with no field.
    fn paid(body: &'a Brep, edge: EdgeId, pay: Pay<'_>) -> Result<Self, BodyqError> {
        let at = Entity::Edge(edge);
        let e = body
            .edge(edge)
            .ok_or(BodyqError::Refused(BodyqRefusal::NoEntity { entity: at }))?;
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            return Err(BodyqError::Refused(BodyqRefusal::Collapsed { edge }));
        };
        // two are read; a third is one too many, however many more there are
        let fins: Vec<_> = e.fins().take(3).collect();
        let [fa, fb] = match fins.as_slice() {
            [a, b] => [*a, *b],
            [] | [_] => return Err(BodyqError::Refused(BodyqRefusal::OneSided { edge })),
            _ => {
                return Err(BodyqError::Unsupported(BodyqUnsupported::NonManifold {
                    at,
                }));
            }
        };
        let surface = |f: FaceId| {
            body.face(f)
                .map(scx_brep::Face::surface)
                .ok_or(BodyqError::Refused(BodyqRefusal::NoEntity {
                    entity: Entity::Face(f),
                }))
        };
        let (sa, sb) = (surface(fa.face)?, surface(fb.face)?);
        let turn = if fa.sense == fb.sense { -1.0 } else { 1.0 };
        let faces = if Field::of(sa).is_some() && Field::of(sb).is_some() {
            Faces::between([(sa, fa.face), (sb, fb.face)], turn)?
        } else {
            // A face with no field is read through its use: its pcurve on its NURBS form.
            let mut side =
                |s: &'a Surface, fin: scx_brep::Fin, k: f64| -> Result<Side<'a>, BodyqError> {
                    if let Some((mut f, sense)) = Field::of(s) {
                        f.sign = sense * k;
                        return Ok(Side::Field(f));
                    }
                    Side::net_paid(body, edge, fin, k, pay)
                };
            let net = if Field::of(sa).is_none() {
                fa.face
            } else {
                fb.face
            };
            let sides = Box::new([side(sa, fa, 1.0)?, side(sb, fb, turn)?]);
            // the weights and points its polynomial twin is made from
            if let Curve::Nurbs(n) = curve
                && n.is_rational()
            {
                pay(n.points().len())?;
            }
            Faces::Uses { sides, net }
        };
        Ok(Self::across(curve, interval.min(), interval.max(), faces))
    }

    /// The first pieces: the interval cut at the curve's interior knots, so that no piece's
    /// Taylor model straddles a knot.
    pub(crate) fn pieces(&self) -> Vec<(f64, f64)> {
        let mut cuts = vec![self.lo];
        if let Curve::Nurbs(n) = self.curve {
            for &k in n.knots() {
                if k > self.lo && k < self.hi && cuts.last().is_some_and(|&l| k > l) {
                    cuts.push(k);
                }
            }
        }
        cuts.push(self.hi);
        cuts.windows(2)
            .filter_map(|w| match w {
                [a, b] => Some((*a, *b)),
                _ => None,
            })
            .collect()
    }

    /// [`Edge::pieces`] cut at `sides`' pcurve knots as well, so that no piece's model of a
    /// face read through its use straddles one, and then where each pcurve crosses a knot
    /// line of its net ([`NetUse::crossings`]), so that a piece's box lies in one cell of it.
    ///
    /// # Errors
    ///
    /// `budget`'s and `stop`'s, which the crossings of a screw's stations are charged to, and for an
    /// edge read by [`Edge::metered`] or [`Edge::across_metered`] every list walked.
    pub(crate) fn pieces_with<'s, 'b: 's>(
        &self,
        sides: impl IntoIterator<Item = &'s Side<'b>> + Clone,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<(f64, f64)>, BodyqError> {
        self.pieces_paid(sides, &mut metered(budget, stop))
    }

    /// [`Edge::pieces_with`], `pay` asked before each step.
    pub(crate) fn pieces_paid<'s, 'b: 's>(
        &self,
        sides: impl IntoIterator<Item = &'s Side<'b>> + Clone,
        pay: Pay<'_>,
    ) -> Result<Vec<(f64, f64)>, BodyqError> {
        let walks = self.walks;
        let mut walk = |n: usize| if walks { pay(n) } else { Ok(()) };
        let mut cuts = vec![self.lo];
        let mut cut = |k: f64| {
            if k > self.lo && k < self.hi && cuts.last() != Some(&k) {
                cuts.push(k);
            }
        };
        if let Curve::Nurbs(n) = self.curve {
            blocks(n.knots(), &mut walk, &mut cut)?;
        }
        for s in sides.clone() {
            blocks(s.stored_knots(), &mut walk, &mut cut)?;
        }
        cuts.push(self.hi);
        // the sort, and the spans made of it
        walk(cuts.len())?;
        cuts.sort_by(f64::total_cmp);
        cuts.dedup();
        let spans = windows(&cuts);
        let own = cuts.len();
        for s in sides {
            if let Side::Net(n) = s {
                cuts.extend(
                    n.crossings(&spans, walks, pay)?
                        .into_iter()
                        .filter(|&t| t > self.lo && t < self.hi),
                );
            }
        }
        // no line crossed: the spans are the pieces
        if cuts.len() == own {
            return Ok(spans);
        }
        if walks {
            pay(cuts.len())?;
        }
        cuts.sort_by(f64::total_cmp);
        cuts.dedup();
        Ok(windows(&cuts))
    }

    /// The curve's point and derivative over `[lo, hi]` as Taylor models in
    /// `s = (t - m) / delta`, `m` the middle ([`Span`]); `None` if the jets are not finite.
    pub(crate) fn piece(&self, lo: f64, hi: f64) -> Option<(Vec3<Tm>, Vec3<Tm>)> {
        let [c, dc] = self.models::<{ N + 1 }, 2>(lo, hi, 0)?;
        Some((c, dc))
    }

    /// The curve's first and second derivatives over `[lo, hi]` as Taylor models, as
    /// [`Edge::piece`]'s: each its Taylor polynomial at the middle from the exact jet there,
    /// and the Lagrange remainder from the jet over the piece, which is zero past a
    /// polynomial piece's degree. Their ranges are far narrower than the jet over the whole
    /// piece at once, whose basis form grows with the control points' size (as the pin's
    /// `curve_derivs_over` takes the span's Taylor polynomial at the middle). The piece must
    /// not straddle a knot of the curve. `None` if the jets are not finite.
    pub(crate) fn turn(&self, lo: f64, hi: f64) -> Option<(Vec3<Tm>, Vec3<Tm>)> {
        let [dc, ddc] = self.models::<{ N + 2 }, 2>(lo, hi, 1)?;
        Some((dc, ddc))
    }

    /// The jet its models over a piece are read from, over `t`: its polynomial twin's where it
    /// has one ([`polynomial_twin`]), else its own. The two are one curve.
    fn jet<const K: usize>(&self, t: Ivl) -> CurveJet<K, Ivl> {
        let Some((poly, by)) = &self.poly else {
            return self.curve.jet_over::<Ivl, K>(t, Approach::Above);
        };
        let mut jet = poly.jet_over::<Ivl, K>(t, Approach::Above);
        if *by != 1.0 {
            let by = Ivl::from(*by);
            let p = jet.point;
            jet.point = scx_num::vector3d::Point3::new(p.x / by, p.y / by, p.z / by);
            jet.d = jet.d.map(|d| Vec3::new(d.x / by, d.y / by, d.z / by));
        }
        jet
    }

    /// Whether the curve is a polynomial of degree below `N + first` on each knot span (a
    /// NURBS curve with no weights, or weights all one number): its derivatives of order
    /// `N + first` and above are then exactly zero on a piece within a span, and the models
    /// of its derivatives from `first` on need no jet over the piece (their remainders are
    /// zero).
    fn low_polynomial(&self, first: usize) -> bool {
        let curve = self.poly.as_ref().map_or(self.curve, |(poly, _)| poly);
        matches!(curve, Curve::Nurbs(n) if n.weights().is_none() && n.degree() < N + first)
    }

    /// The models of the curve's derivatives `first..first + M` over `[lo, hi]` (the 0th its
    /// point), from its jets of order `K` (at least `first + M - 1 + N`) at the middle and
    /// over the piece.
    fn models<const K: usize, const M: usize>(
        &self,
        lo: f64,
        hi: f64,
        first: usize,
    ) -> Option<[Vec3<Tm>; M]> {
        let span = Span::of(lo, hi);
        let at = self.jet::<K>(Ivl::from(span.m));
        // A low polynomial's remainders are exactly zero (no jet over the piece).
        let over = if self.low_polynomial(first) {
            None
        } else {
            Some(self.jet::<K>(Ivl::new(lo, hi)))
        };
        let p0 = Vec3::new(at.point.x, at.point.y, at.point.z);
        // derivative k of C at m (k = 0 the point), and over the piece
        let der = |k: usize| -> Option<Vec3<Ivl>> {
            if k == 0 {
                Some(p0)
            } else {
                at.d.get(k - 1).copied()
            }
        };
        let der_over = |k: usize| match &over {
            Some(o) => o.d.get(k - 1).copied(),
            None => Some(Vec3::new(Ivl::from(0.0), Ivl::from(0.0), Ivl::from(0.0))),
        };
        let model = |shift: usize| -> Option<Vec3<Tm>> {
            let r = der_over(N + shift)?;
            let axis =
                |f: fn(&Vec3<Ivl>) -> Ivl| span.model(|k| der(k + shift).map(|v| f(&v)), f(&r));
            Some(Vec3::new(axis(|v| v.x)?, axis(|v| v.y)?, axis(|v| v.z)?))
        };
        let finite = |v: &Vec3<Tm>| {
            [v.x, v.y, v.z]
                .iter()
                .all(|t| t.rem.is_finite() && t.c.iter().all(|x| x.is_finite()))
        };
        let mut out = [Vec3::new(Tm::whole(), Tm::whole(), Tm::whole()); M];
        for (i, slot) in out.iter_mut().enumerate() {
            let m = model(first + i)?;
            if !finite(&m) {
                return None;
            }
            *slot = m;
        }
        Some(out)
    }

    /// Whether the piece `[lo, hi]` is at the rounding of the curve's point: the curve moves
    /// no farther over it (its length times the greatest speed over it) than the width of
    /// its point's bracket at the middle, so its halves' points are the same to the
    /// arithmetic and splitting it reads nothing new (PF2390). A point read exactly has the
    /// floats' own floor: the piece splits while its middle lies strictly inside it.
    pub(crate) fn resolves(&self, lo: f64, hi: f64) -> bool {
        let m = 0.5 * (lo + hi);
        if !(lo < m && m < hi) {
            return true;
        }
        let (p, _) = self.point(m);
        let width = |x: Ivl| x.hi - x.lo;
        let rounding = width(p.x).max(width(p.y)).max(width(p.z));
        let [d] = self.jet::<1>(Ivl::new(lo, hi)).d;
        let speed = (d.x * d.x + d.y * d.y + d.z * d.z).sqrt().hi;
        // not finite (a jet past its domain) reads as moving: split on
        speed.is_finite() && rounding.is_finite() && (hi - lo) * speed <= rounding
    }

    /// The curve's point and derivative at `t`, as brackets.
    pub(crate) fn point(&self, t: f64) -> (Vec3<Ivl>, Vec3<Ivl>) {
        let j = self.curve.jet_over::<Ivl, 1>(Ivl::from(t), Approach::Above);
        let [d] = j.d;
        (Vec3::new(j.point.x, j.point.y, j.point.z), d)
    }
}

/// The pieces between consecutive `cuts`.
fn windows(cuts: &[f64]) -> Vec<(f64, f64)> {
    cuts.windows(2)
        .filter_map(|w| match w {
            [a, b] => Some((*a, *b)),
            _ => None,
        })
        .collect()
}

/// A piece `[lo, hi]` of the edge's parameter as a Taylor model's variable:
/// `s = (t - m) / delta` over `[-1, 1]`, `m` the middle and `delta` the half width rounded up.
/// Every model over one piece is in this one variable, so the two faces' models combine.
pub(crate) struct Span {
    /// The middle.
    pub(crate) m: f64,
    /// `delta^k / k!`, `k = 0..=N`.
    scale: [Ivl; N + 1],
    /// The range of `s^N` over `[-1, 1]`.
    power: Ivl,
}

impl Span {
    /// The piece `[lo, hi]`.
    pub(crate) fn of(lo: f64, hi: f64) -> Self {
        let m = 0.5 * (lo + hi);
        let delta = round_up((hi - m).max(m - lo));
        let ds = Ivl::from(delta);
        let mut scale = [Ivl::from(1.0); N + 1];
        for k in 1..=N {
            let prev = scale.get(k - 1).copied().unwrap_or(Ivl::whole());
            if let Some(s) = scale.get_mut(k) {
                *s = prev * ds / Ivl::from(k as f64);
            }
        }
        let power = if N.is_multiple_of(2) {
            Ivl::new(0.0, 1.0)
        } else {
            Ivl::new(-1.0, 1.0)
        };
        Self { m, scale, power }
    }

    /// The Taylor model of a function whose derivative `k < N` at the middle is `at(k)` (`k = 0`
    /// its value) and whose derivative `N` over the whole piece is `over`: Taylor's theorem
    /// with the Lagrange remainder.
    pub(crate) fn model(&self, at: impl Fn(usize) -> Option<Ivl>, over: Ivl) -> Option<Tm> {
        let mut cs = [Ivl::from(0.0); N];
        for (k, c) in cs.iter_mut().enumerate() {
            *c = at(k)? * self.scale.get(k).copied()?;
        }
        let r = over * (self.scale.get(N).copied()? * self.power);
        Some(Tm::from_poly(&cs, r))
    }
}

// ---- what the queries measure ---------------------------------------------------------------

// On a circular edge each coordinate is a + b cos(t) + c sin(t).
// Keep the harmonics together until subtracting the two normals. This
// also works when the frames agree only to rounding: no axis is snapped.
type Wave = [Ivl; 3];

fn wave_length([a, b, c]: Wave, [d, e, f]: Wave) -> Option<Ivl> {
    // sin² = 1 - cos². Enclose the linear and mixed terms separately.
    let two = Ivl::from(2.);
    let unit = Ivl::new(-1., 1.);
    let constant = a * a + d * d + c * c + f * f;
    let linear = two * ((a * b + d * e) * unit + (a * c + d * f) * unit + (b * c + e * f) * unit);
    let quadratic = (b * b + e * e - c * c - f * f) * Ivl::new(0., 1.);
    (constant + linear + quadratic).root()
}

// On a parallel, the radial distance is (nearly) constant. On a
// meridian, the radial direction is (nearly) constant instead: where
// x stays strictly on one side of zero, rho = |x| sqrt(1+(y/x)^2).
fn radial_wave(x: Wave, y: Wave, t: Ivl) -> Option<(Wave, Wave, Wave)> {
    let (s, c) = t.sin_cos();
    let value = |[a, b, d]: Wave| a + b * c + d * s;
    let (u, v) = (value(x), value(y));
    let zero = Ivl::from(0.);
    let one = Ivl::from(1.);
    let ray = |x: Wave, a: Ivl, b: Ivl| {
        let slope = b * a.inv()?;
        // This only chooses the narrower representation. The
        // interval proof below still uses the entire slope range.
        if slope.mag() > 1e-4 {
            return None;
        }
        let norm = (one + slope * slope).root()? * Ivl::from(if a.lo > 0. { 1. } else { -1. });
        let inv = norm.inv()?;
        Some((
            [inv, zero, zero],
            [slope * inv, zero, zero],
            x.map(|k| k * norm),
        ))
    };
    if let Some(q) = ray(x, u, v) {
        return Some(q);
    }
    if let Some((a, b, r)) = ray(y, v, u) {
        return Some((b, a, r));
    }
    let rho = wave_length(x, y)?;
    let inv = rho.inv()?;
    Some((x.map(|k| k * inv), y.map(|k| k * inv), [rho, zero, zero]))
}

fn circle_normal(field: &Field, p: [Vec3<Ivl>; 3], t: Ivl) -> Option<[Vec3<Ivl>; 3]> {
    let [o, b, c] = p;
    let d = [o - lift(field.o), b, c];
    let (x, y, z) = (
        lift::<Ivl>(field.x),
        lift::<Ivl>(field.y),
        lift::<Ivl>(field.z),
    );
    let sign = Ivl::from(field.sign);
    if matches!(field.shape, Shape::Plane) {
        let zero = lift::<Ivl>(Vec3::new(0., 0., 0.));
        return Some([z * sign, zero, zero]);
    }
    let project = |axis| d.map(|w| w.dot(axis));
    let (a, b, mut r) = radial_wave(project(x), project(y), t)?;
    let zip = |[i, j, k]: Wave, [l, m, n]: Wave| [(i, l), (j, m), (k, n)];
    let unit = zip(a, b).map(|(i, j)| x * i + y * j);
    match field.shape {
        Shape::Cylinder { .. } => Some(unit.map(|q| q * sign)),
        Shape::Torus { major, .. } => {
            // As in Field::foot: radial component (rho-major), axial h.
            let h = project(z);
            r[0] = r[0] - Ivl::from(major);
            let scale = wave_length(r, h)?.inv()? * sign;
            let [u, v, w] = unit;
            let [i, j, k] = h;
            let [l, m, n] = r;
            // Each product has a constant factor: for a meridian the
            // unit direction, for a parallel the radial distance.
            Some([
                (u * l + z * i) * scale,
                (u * m + v * l + z * j) * scale,
                (u * n + w * l + z * k) * scale,
            ])
        }
        _ => None,
    }
}

fn circle_angle(edge: &Edge<'_>, fields: &[Field; 2]) -> Option<[Ivl; 2]> {
    let Curve::Circle(c) = edge.curve else {
        return None;
    };
    let frame = c.frame();
    let o = frame.origin() - scx_num::vector3d::Point3::ORIGIN;
    let r = Ivl::from(c.radius().mm());
    let p = [
        lift(o),
        lift(*frame.x()) * r,
        lift(*frame.y()) * (r * Ivl::from(c.sense().sign())),
    ];
    let t = Ivl::new(edge.lo, edge.hi);
    let [a, b] = fields;
    let [i, j, k] = circle_normal(a, p, t)?;
    let [l, m, n] = circle_normal(b, p, t)?;
    let (s, c) = t.sin_cos();
    let d = (i - l) + (j - m) * c + (k - n) * s;
    let sum = (i + l) + (j + m) * c + (k + n) * s;
    Some([d.dot(d), sum.dot(sum)])
}

/// The two faces' oriented normals at the curve's point `p`.
pub(crate) fn normals<T: Num>(f: &[Field; 2], p: Vec3<T>) -> Option<[Vec3<T>; 2]> {
    let [a, b] = f;
    let na = a.foot(p)?.n0 * T::num(a.sign);
    let nb = b.foot(p)?.n0 * T::num(b.sign);
    Some([na, nb])
}

/// `|na - nb|^2` and `|na + nb|^2`: the angle `phi` between the normals is
/// `2 asin(sqrt(D) / 2) = 2 acos(sqrt(S) / 2)`, the first well conditioned near 0 and the
/// second near pi.
pub(crate) fn chord<T: Num>(n: [Vec3<T>; 2]) -> (T, T) {
    let [a, b] = n;
    let (d, s) = (a - b, a + b);
    (d.dot(d), s.dot(s))
}

/// The squared distance between the two feet of `p`.
///
/// Where a field has no direction but a cone's apex is within the point's reach (PF2390:
/// an edge running into the apex, where `n0` is lost within the point's rounding), the
/// feet are each no farther from `p` than its reach (the apex's distance, or `|delta|`),
/// so `|gap|^2` lies in `[0, 2 (reach_a^2 + reach_b^2)]`.
pub(crate) fn gap2<T: Num>(f: &[Field; 2], p: Vec3<T>) -> Option<T> {
    let [a, b] = f;
    match (a.foot(p), b.foot(p)) {
        (Some(fa), Some(fb)) => {
            let g = fb.n0 * fb.delta - fa.n0 * fa.delta;
            Some(g.dot(g))
        }
        (fa, fb) => {
            let reach2 = |field: &Field, ft: Option<Foot<T>>| match ft {
                Some(ft) => Some(ft.delta * ft.delta),
                None => field.apex_reach2(p),
            };
            let sum = reach2(a, fa)? + reach2(b, fb)?;
            Some(T::of(Ivl::new(0.0, 1.0)) * (T::num(2.0) * sum))
        }
    }
}

/// Face a's section values minus face b's, each across its own `w = n x T`.
pub(crate) fn jumps<T: Num>(f: &[Field; 2], p: Vec3<T>, dp: Vec3<T>) -> Option<[T; 3]> {
    let tangent = unit(dp)?;
    let side = |field: &Field| -> Option<[T; 3]> {
        let ft = field.foot(p)?;
        let n = ft.n0 * T::num(field.sign);
        let foot = p - ft.n0 * ft.delta;
        let w = unit(n.cross(tangent))?;
        field.bends(foot, n, w)
    };
    let [a, b] = f;
    let [ka, ka1, ka2] = side(a)?;
    let [kb, kb1, kb2] = side(b)?;
    Some([ka - kb, ka1 - kb1, ka2 - kb2])
}

/// How far [`angle_of`] moves its bracket out: the inverse functions' rounding, an ulp or two
/// of an angle up to pi, with a wide margin.
const PAD: f64 = 1e-14;

/// The angle bracket from the ranges of `D` and `S` ([`chord`]): each read through its
/// inverse, intersected, and moved out by the inverse functions' rounding.
///
/// The half chords are enclosed before the inverses read them: near 1 an arcsine or arccosine
/// turns one rounding of its argument into about 1e-8 of angle, far past [`PAD`]. The reading
/// from the other range is the well conditioned one there, and the intersection keeps it.
pub(crate) fn angle_of(d: Ivl, s: Ivl) -> Ivl {
    let half = |q: Ivl| {
        let root = q.sqrt();
        [root.lo, root.hi].map(|x| (0.5 * x).clamp(0.0, 1.0))
    };
    let ([d_lo, d_hi], [s_lo, s_hi]) = (half(d), half(s));
    let (a_lo, a_hi) = (2.0 * fmath::asin(d_lo), 2.0 * fmath::asin(d_hi));
    let (b_lo, b_hi) = (2.0 * fmath::acos(s_hi), 2.0 * fmath::acos(s_lo));
    let (lo, hi) = (a_lo.max(b_lo), a_hi.min(b_hi));
    // the two readings meet unless rounding put them apart: then take both
    let (lo, hi) = if lo <= hi {
        (lo, hi)
    } else {
        (a_lo.min(b_lo), a_hi.max(b_hi))
    };
    // the double nearest pi is below it
    let most = core::f64::consts::PI.next_up();
    Ivl::new((lo - PAD).max(0.0), (hi + PAD).min(most))
}

/// The thresholds `(2 sin(theta / 2))^2` and `(2 cos(theta / 2))^2` an angle `theta` sets on
/// `D` and `S`, as brackets.
pub(crate) fn thresholds(theta: f64) -> (Ivl, Ivl) {
    let half = Ivl::from(theta) * Ivl::from(0.5);
    let (s, c) = half.sin_cos();
    let two = Ivl::from(2.0);
    ((two * s) * (two * s), (two * c) * (two * c))
}

// ---- the proof over the pieces --------------------------------------------------------------

/// What one piece's enclosure says.
pub(crate) enum OnPiece {
    /// The claim holds over the whole piece; the range of the measured quantity.
    Holds(Ivl),
    /// It cannot tell.
    Open,
}

/// What a bracket at one parameter says.
pub(crate) enum AtPoint {
    /// The claim holds there.
    Holds,
    /// The claim fails there, certified: the quantity's bracket.
    Fails(Ivl),
    /// The bracket straddles the claim's threshold.
    Open(Ivl),
}

/// How the proof over an edge ended.
#[derive(Debug)]
pub(crate) enum Proof {
    /// Proved over every piece: the hull of the quantity's ranges.
    Holds(Ivl),
    /// A certified witness: the parameter and the quantity's bracket there.
    Fails(f64, Ivl),
    /// Neither: the parameter where the bracket straddled the threshold (or a piece could no
    /// longer be split), and the bracket.
    Open(f64, Ivl),
}

/// How many levels a piece whose middle straddled the threshold is searched below that
/// middle for a witness: the straddle alone decides nothing about the rest of the piece, so
/// its two halves are enclosed and bracketed too (4 units per straddling piece). Measured
/// (81 §39), one level finds every witness two or three levels find on the tilted walls, at
/// a third of their cost on edges whose angle is the one asked all along.
const PROBE: u8 = 1;

/// The width, relative to the whole edge, below which a piece whose middle holds is split no
/// further once the claim is undecided somewhere (row `PF8521`). Splitting on can only find a
/// witness; beside a pole, whose normal falls off with the distance to it, the middles hold
/// where no enclosure does, and each piece there would be split to the floor of the
/// arithmetic.
const SETTLED: f64 = 1.0 / 4096.0;

/// Runs the claim over `pieces`, depth first and left to right: a piece whose enclosure
/// decides is done; otherwise its middle is bracketed, and a failing bracket ends the proof
/// with a witness, and a holding one splits the piece in two. A straddling one marks the place
/// undecided (no piece holding it can decide) and starts a probe: the piece is still split,
/// its halves searched for a witness elsewhere, to [`PROBE`] levels below the straddle; past
/// that a probed piece is dropped, the answer being undecided already. A piece too short to
/// split is undecided at its middle: one whose halves `resolved` says are the same to the
/// arithmetic (as [`Edge::resolves`]) is too short. Without that floor a stretch where the
/// enclosures cannot decide (a cone's apex, where the normal field has no direction within
/// the point's rounding) is split down to adjacent floats, one piece per float, and the
/// proof never ends (PF2390). Each enclosure and each bracket charges one unit to
/// `budget`.
///
/// At the first piece narrower than [`SETTLED`] the edge's two ends are read, two units: one
/// with no reading at all (a pole) is in no piece that could decide, so the claim is undecided
/// there, and such pieces are split no further.
///
/// The ranking among undecided places is by the bracket's upper end, then by parameter, so
/// the same edge gives the same place.
pub(crate) fn prove(
    pieces: &[(f64, f64)],
    budget: &mut Budget,
    stop: &Stop,
    mut on_piece: impl FnMut(f64, f64) -> OnPiece,
    mut at_point: impl FnMut(f64) -> AtPoint,
    resolved: impl Fn(f64, f64) -> bool,
) -> Result<Proof, BodyqError> {
    // Each piece with its probe depth: `None` outside a probe, `Some(k)` k levels below a
    // straddling middle.
    let mut stack: Vec<(f64, f64, Option<u8>)> = pieces
        .iter()
        .rev()
        .map(|&(lo, hi)| (lo, hi, None))
        .collect();
    let mut hull: Option<Ivl> = None;
    let mut open: Option<(f64, Ivl)> = None;
    let note = |t: f64, b: Ivl, open: &mut Option<(f64, Ivl)>| {
        if open.is_none_or(|(_, w)| b.hi > w.hi) {
            *open = Some((t, b));
        }
    };
    let ends = pieces
        .first()
        .zip(pieces.last())
        .map(|(&(lo, _), &(_, hi))| [lo, hi]);
    let narrow = ends.map_or(0.0, |[lo, hi]| SETTLED * (hi - lo));
    let mut ends_unread = ends;
    while let Some((lo, hi, probe)) = stack.pop() {
        stop.check()?;
        budget.charge(1)?;
        if let OnPiece::Holds(r) = on_piece(lo, hi) {
            hull = Some(hull.map_or(r, |h| h.hull(r)));
            continue;
        }
        let settled = hi - lo < narrow;
        if settled && let Some(ends) = ends_unread.take() {
            for t in ends {
                budget.charge(1)?;
                if let AtPoint::Open(b) = at_point(t)
                    && b.hi == f64::INFINITY
                {
                    note(t, b, &mut open);
                }
            }
        }
        let m = 0.5 * (lo + hi);
        budget.charge(1)?;
        let verdict = at_point(m);
        let floor = resolved(lo, hi);
        let splits = !(floor || settled && open.is_some());
        // The halves' probe depth, or `None` where they are not searched: a straddle starts
        // (or deepens) a probe, a hold keeps the piece's own, past the depth a probe stops.
        let below = match (&verdict, probe) {
            (AtPoint::Open(_), None) => Some(Some(1)),
            (_, Some(k)) if k < PROBE => Some(Some(k + 1)),
            (_, Some(_)) => None,
            (_, None) => Some(None),
        };
        match verdict {
            AtPoint::Fails(b) => return Ok(Proof::Fails(m, b)),
            AtPoint::Open(b) => note(m, b, &mut open),
            AtPoint::Holds if floor && probe.is_none() => note(m, Ivl::whole(), &mut open),
            AtPoint::Holds => {}
        }
        if let (true, Some(depth)) = (splits, below) {
            stack.push((m, hi, depth));
            stack.push((lo, m, depth));
        }
    }
    Ok(match (open, hull) {
        (Some((t, b)), _) => Proof::Open(t, b),
        (None, Some(h)) => Proof::Holds(h),
        // no piece, nothing proved
        (None, None) => Proof::Open(0.0, Ivl::whole()),
    })
}

// ---- the claims ------------------------------------------------------------------------------

/// What is claimed of the edge at every parameter, by order of contact.
#[derive(Clone, Copy, Debug)]
pub(crate) enum Claim {
    /// The feet are closer than `sqrt` of the bound: `|gap|^2 < gap2`.
    Gap(Ivl),
    /// The normals are closer than an angle: the thresholds on `D` and `S` ([`thresholds`]).
    Angle(Ivl, Ivl),
    /// Section value `k` (0 curvature, 1 its rate, 2 its acceleration) jumps by less than
    /// the bound.
    Bend(usize, f64),
}

impl Claim {
    /// The quantities the claim reads at the curve's point `p` with derivative `dp`.
    fn measure<T: Num>(self, f: &[Field; 2], p: Vec3<T>, dp: Vec3<T>) -> Option<[T; 2]> {
        let zero = T::num(0.0);
        match self {
            Self::Gap(_) => Some([gap2(f, p)?, zero]),
            Self::Angle(..) => {
                let (d, s) = chord(normals(f, p)?);
                Some([d, s])
            }
            Self::Bend(k, _) => Some([*jumps(f, p, dp)?.get(k)?, zero]),
        }
    }

    /// What the quantities' ranges say: holds, fails (certified), or open.
    fn judge(self, [a, b]: [Ivl; 2]) -> AtPoint {
        let bracket = self.bracket([a, b]);
        match self {
            Self::Gap(t) if a.hi < t.lo => AtPoint::Holds,
            Self::Gap(t) if a.lo > t.hi => AtPoint::Fails(bracket),
            Self::Angle(td, ts) if a.hi < td.lo || b.lo > ts.hi => AtPoint::Holds,
            Self::Angle(td, ts) if a.lo > td.hi || b.hi < ts.lo => AtPoint::Fails(bracket),
            Self::Bend(_, t) if a.mag() < t => AtPoint::Holds,
            Self::Bend(_, t) if a.mig() > t => AtPoint::Fails(bracket),
            _ => AtPoint::Open(bracket),
        }
    }

    /// The measured drop as a bracket: the gap's length, the angle, or the jump's size.
    fn bracket(self, [a, b]: [Ivl; 2]) -> Ivl {
        match self {
            Self::Gap(_) => {
                let lo = a.lo.max(0.0).sqrt();
                let hi = a.hi.max(0.0).sqrt();
                Ivl::outward_ulp(lo, hi)
            }
            Self::Angle(..) => angle_of(a, b),
            Self::Bend(..) => Ivl::new(a.mig(), a.mag()),
        }
    }

    /// The claim's verdict at `t`.
    pub(crate) fn at(self, edge: &Edge<'_>, f: &[Field; 2], t: f64) -> AtPoint {
        let (p, dp) = edge.point(t);
        match self.measure(f, p, dp) {
            Some(q) => self.judge(q),
            None => AtPoint::Open(Ivl::whole()),
        }
    }

    /// The drop's bracket at `t` (whole where it has none).
    pub(crate) fn drop_at(self, edge: &Edge<'_>, f: &[Field; 2], t: f64) -> Ivl {
        let (p, dp) = edge.point(t);
        self.measure(f, p, dp)
            .map_or(Ivl::whole(), |q| self.bracket(q))
    }

    /// The claim's verdict over the piece `[lo, hi]`, from its Taylor models.
    pub(crate) fn over(self, edge: &Edge<'_>, f: &[Field; 2], lo: f64, hi: f64) -> OnPiece {
        let Some((p, dp)) = edge.piece(lo, hi) else {
            return OnPiece::Open;
        };
        let Some([a, b]) = self.measure(f, p, dp) else {
            return OnPiece::Open;
        };
        let q = [a.range(), b.range()];
        match self.judge(q) {
            AtPoint::Holds => OnPiece::Holds(self.bracket(q)),
            _ => OnPiece::Open,
        }
    }

    /// The claim on a circle about whose axis both fields turn ([`Field::turns_about`]):
    /// every rotation about that line maps the faces and the circle to themselves, so the
    /// measured quantities are the same at every point of it, and one point decides the whole
    /// edge. They are bracketed at angle 0 (where the circle's point is its origin plus its
    /// radius along its x, with no trigonometric rounding) and at the edge's middle, and the
    /// two brackets of the one value are intersected. An open verdict stays open: the pieces
    /// would read the same value. `None` where the edge is not such a circle.
    pub(crate) fn turned(
        self,
        edge: &Edge<'_>,
        f: &[Field; 2],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Proof>, BodyqError> {
        let Curve::Circle(c) = edge.curve else {
            return Ok(None);
        };
        let frame = c.frame();
        let o = frame.origin() - scx_num::vector3d::Point3::ORIGIN;
        let (x, y, z) = (*frame.x(), *frame.y(), *frame.z());
        if !orthonormal(x, y, z) || !f.iter().all(|g| g.turns_about(o, z)) {
            return Ok(None);
        }
        stop.check()?;
        budget.charge(2)?;
        let m = 0.5 * (edge.lo + edge.hi);
        let read = |t: f64| {
            let (p, dp) = edge.point(t);
            self.measure(f, p, dp)
        };
        let q = match (read(0.0), read(m)) {
            (Some([a0, b0]), Some([a1, b1])) => [meet(a0, a1), meet(b0, b1)],
            (Some(q), None) | (None, Some(q)) => q,
            (None, None) => return Ok(Some(Proof::Open(m, Ivl::whole()))),
        };
        Ok(Some(match self.judge(q) {
            AtPoint::Holds => Proof::Holds(self.bracket(q)),
            AtPoint::Fails(b) => Proof::Fails(m, b),
            AtPoint::Open(b) => Proof::Open(m, b),
        }))
    }

    /// Runs the claim along the whole edge ([`prove`]).
    pub(crate) fn along(
        self,
        edge: &Edge<'_>,
        f: &[Field; 2],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Proof, BodyqError> {
        // perf: a circle shared with a torus is first bounded over the whole arc at once
        // ([`circle_angle`]); only a proved hold returns here, the same answer the pieces would
        // prove, and anything else goes on to them with one unit charged.
        if matches!(self, Self::Angle(..))
            && matches!(edge.curve, Curve::Circle(_))
            && f.iter().any(|g| matches!(g.shape, Shape::Torus { .. }))
        {
            stop.check()?;
            budget.charge(1)?;
            if let Some(q) = circle_angle(edge, f)
                && matches!(self.judge(q), AtPoint::Holds)
            {
                return Ok(Proof::Holds(self.bracket(q)));
            }
        }
        prove(
            &edge.pieces(),
            budget,
            stop,
            |lo, hi| self.over(edge, f, lo, hi),
            |t| self.at(edge, f, t),
            |lo, hi| edge.resolves(lo, hi),
        )
    }
}

/// Two brackets of one value, intersected (the second where they miss, which two
/// enclosures of one value cannot).
fn meet(a: Ivl, b: Ivl) -> Ivl {
    a.meet(b).unwrap_or(b)
}

/// What a claim reads of each side, least first: each reads all that the ones before it do.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub(crate) enum Ask {
    /// The foot alone (a net's point; a gap).
    Foot,
    /// The oriented unit normal too (an angle).
    Normal,
    /// The normal section's curvature across too (a bend).
    Bend,
}

/// What one side reads at a parameter or over a piece: its foot of the curve's point (a
/// field's foot, or a net's point at its pcurve's), its oriented unit normal there where
/// asked (a field's always: its foot is read through it) and, for a bend claim, its normal
/// section's curvature across the edge.
#[derive(Clone, Copy)]
struct Read<T> {
    foot: Vec3<T>,
    n: Option<Vec3<T>>,
    bend: Option<T>,
}

impl Field {
    /// What the field reads at the curve's point `p` with derivative `dp`: the bend across
    /// `w = n x T` where asked.
    fn read<T: Num>(&self, p: Vec3<T>, dp: Vec3<T>, ask: Ask) -> Option<Read<T>> {
        let ft = self.foot(p)?;
        let n = ft.n0 * T::num(self.sign);
        let foot = p - ft.n0 * ft.delta;
        let bend = if ask == Ask::Bend {
            let w = unit(n.cross(unit(dp)?))?;
            let [k, ..] = self.bends(foot, n, w)?;
            Some(k)
        } else {
            None
        };
        Some(Read {
            foot,
            n: Some(n),
            bend,
        })
    }
}

/// Asked for the units of a step before it is worked: a caller's budget and stop, or nothing.
pub(crate) type Pay<'a> = &'a mut dyn FnMut(usize) -> Result<(), BodyqError>;

/// The [`Pay`] of a caller's `budget` and `stop`: the stop is looked at, then the units charged.
pub(crate) fn metered(
    budget: &mut Budget,
    stop: &Stop,
) -> impl FnMut(usize) -> Result<(), BodyqError> {
    move |units| {
        stop.check()?;
        Ok(budget.charge(units as u64)?)
    }
}

impl<'a> Side<'a> {
    /// Face `fin.face`'s use of `edge` read through its NURBS form ([`NetUse`]): its
    /// pcurve on the face's net, its natural normal times `sign`. `Unsupported` for a face
    /// with no NURBS form or a use with no pcurve.
    pub(crate) fn net(
        body: &'a Brep,
        edge: EdgeId,
        fin: scx_brep::Fin,
        sign: f64,
    ) -> Result<Self, BodyqError> {
        Self::net_paid(body, edge, fin, sign, &mut |_| Ok(()))
    }

    /// [`Side::net`], `pay` asked before each step of what it walks: the face's uses up to the edge's,
    /// the lines of the face's form and the pieces of the pcurve.
    pub(crate) fn net_paid(
        body: &'a Brep,
        edge: EdgeId,
        fin: scx_brep::Fin,
        sign: f64,
        pay: Pay<'_>,
    ) -> Result<Self, BodyqError> {
        let nurbs = BodyqError::Unsupported(BodyqUnsupported::Nurbs {
            at: Entity::Face(fin.face),
        });
        let face = (body.face(fin.face)).ok_or(BodyqError::Refused(BodyqRefusal::NoEntity {
            entity: Entity::Face(fin.face),
        }))?;
        pay(Form::lines_most(face.surface()))?;
        let net = Form::of(face.surface()).ok_or(nurbs)?;
        if body.edge(edge).is_none() {
            return Err(BodyqError::Refused(BodyqRefusal::NoEntity {
                entity: Entity::Edge(edge),
            }));
        }
        let mut on = None;
        'loops: for l in face.loops() {
            pay(1)?;
            for u in l.uses() {
                pay(1)?;
                if u.edge().id() == edge && u.fin() == fin {
                    on = Some(u);
                    break 'loops;
                }
            }
        }
        let Some(UseGeom::Pcurve { curve, interval }) = on.map(scx_brep::Use::geom) else {
            return Err(nurbs);
        };
        let mut pay = |n| pay(n);
        Ok(Side::Net(NetUse::paid(
            net, curve, *interval, fin.sense, sign, &mut pay,
        )?))
    }
}

impl Side<'_> {
    /// The side's oriented normal over `[lo, hi]`, as a box: its model's ranges (the curve's
    /// point and derivative models `pd` there).
    pub(crate) fn normal_over(
        &self,
        pd: Option<&(Vec3<Tm>, Vec3<Tm>)>,
        lo: f64,
        hi: f64,
    ) -> Option<Vec3<Ivl>> {
        let n = self.read_over(pd, lo, hi, Ask::Normal)?.n?;
        Some(Vec3::new(n.x.range(), n.y.range(), n.z.range()))
    }

    /// The side's oriented unit normal over `[lo, hi]` as Taylor models (the curve's point
    /// and derivative models `pd` there); `None` where it cannot be had.
    pub(crate) fn normal_model(
        &self,
        pd: Option<&(Vec3<Tm>, Vec3<Tm>)>,
        lo: f64,
        hi: f64,
    ) -> Option<Vec3<Tm>> {
        self.read_over(pd, lo, hi, Ask::Normal)?.n
    }

    /// The side's oriented unit normal at `t`, enclosed (the curve's point `p` and
    /// derivative `dp` there); `None` where it cannot be had.
    pub(crate) fn normal_at(&self, p: Vec3<Ivl>, dp: Vec3<Ivl>, t: f64) -> Option<Vec3<Ivl>> {
        self.read_at(p, dp, t, Ask::Normal)?.n
    }

    /// The pcurve's knots as stored for a side read through its use, none for a field.
    fn stored_knots(&self) -> &[f64] {
        match self {
            Self::Field(_) => &[],
            Self::Net(n) => n.stored_knots(),
        }
    }

    /// What the side reads at `t`, the curve's point `p` and derivative `dp` there: what
    /// `ask` asks.
    fn read_at(&self, p: Vec3<Ivl>, dp: Vec3<Ivl>, t: f64, ask: Ask) -> Option<Read<Ivl>> {
        match self {
            Self::Field(f) => f.read(p, dp, ask),
            Self::Net(n) => {
                let r = n.read_at(t, ask)?;
                Some(Read {
                    foot: r.point(),
                    n: if ask >= Ask::Normal {
                        Some(n.normal(&r)?)
                    } else {
                        None
                    },
                    bend: if ask == Ask::Bend {
                        Some(n.bend(&r)?)
                    } else {
                        None
                    },
                })
            }
        }
    }

    /// What the side reads over `[lo, hi]`, the curve's point and derivative models `pd`
    /// there: what `ask` asks.
    fn read_over(
        &self,
        pd: Option<&(Vec3<Tm>, Vec3<Tm>)>,
        lo: f64,
        hi: f64,
        ask: Ask,
    ) -> Option<Read<Tm>> {
        match self {
            Self::Field(f) => {
                let (p, dp) = pd?;
                f.read(*p, *dp, ask)
            }
            Self::Net(n) => Self::read_of(n, &n.read_over(lo, hi, ask)?, ask),
        }
    }

    /// A net's piece across a knot line read on each cell the pcurve's box meets
    /// ([`NetUse::read_over_cells`]): reads that together cover the piece. `None` for a field,
    /// and for a net's piece with no such split.
    fn split_reads(&self, lo: f64, hi: f64, ask: Ask) -> Option<Vec<Read<Tm>>> {
        match self {
            Self::Field(_) => None,
            Self::Net(n) => n
                .read_over_cells(lo, hi, ask)?
                .iter()
                .map(|r| Self::read_of(n, r, ask))
                .collect(),
        }
    }

    /// What `ask` asks of a net's reading `r`.
    fn read_of(n: &NetUse<'_>, r: &Reading<Tm>, ask: Ask) -> Option<Read<Tm>> {
        Some(Read {
            foot: r.point(),
            n: if ask >= Ask::Normal {
                Some(n.normal(r)?)
            } else {
                None
            },
            bend: if ask == Ask::Bend {
                Some(n.bend(r)?)
            } else {
                None
            },
        })
    }

    /// The side's normal section across the edge at `t` (the curve's point `p` and
    /// derivative `dp` there), across `w = n x T` as [`jumps`] reads it: its curvature and
    /// that curvature's two arc-length rates, read at the point (a field's bracket's middle,
    /// a net's [`NetUse::rates_at`]). A sample (`Owed::SeamRatesSampled`); `None` where it
    /// cannot be had.
    fn rates_at(&self, p: Vec3<Ivl>, dp: Vec3<Ivl>, t: f64) -> Option<[f64; 3]> {
        match self {
            Self::Field(f) => {
                let ft = f.foot(p)?;
                let n = ft.n0 * Ivl::from(f.sign);
                let foot = p - ft.n0 * ft.delta;
                let w = unit(n.cross(unit(dp)?))?;
                Some(f.bends(foot, n, w)?.map(Ivl::mid))
            }
            Self::Net(n) => {
                let tangent =
                    crate::net_use::unit_f64(Vec3::new(dp.x.mid(), dp.y.mid(), dp.z.mid()))?;
                n.rates_at(t, tangent)
            }
        }
    }

    /// Whether the side is read from the edge curve's point (a field), so that a piece's
    /// read needs the curve's models.
    const fn reads_curve(&self) -> bool {
        matches!(self, Self::Field(_))
    }
}

impl Claim {
    /// Whether faces read through their uses can be judged on it: every claim but the bends'
    /// rates (the pin reads a net's curvature across, not its rates).
    pub(crate) const fn reads_uses(self) -> bool {
        !matches!(self, Self::Bend(k, _) if k > 0)
    }

    /// What the claim reads of each side: a gap the feet alone, an angle the normals, a bend
    /// the curvatures across.
    const fn ask(self) -> Ask {
        match self {
            Self::Gap(_) => Ask::Foot,
            Self::Angle(..) => Ask::Normal,
            Self::Bend(..) => Ask::Bend,
        }
    }

    /// The quantities the claim reads from the two sides' reads.
    fn measure_reads<T: Num>(self, [a, b]: [Read<T>; 2]) -> Option<[T; 2]> {
        let zero = T::num(0.0);
        match self {
            Self::Gap(_) => {
                let g = b.foot - a.foot;
                Some([g.dot(g), zero])
            }
            Self::Angle(..) => {
                let (d, s) = chord([a.n?, b.n?]);
                Some([d, s])
            }
            Self::Bend(0, _) => Some([a.bend? - b.bend?, zero]),
            Self::Bend(..) => None,
        }
    }

    /// The quantities at `t` for faces read through their uses.
    fn measure_uses_at(self, edge: &Edge<'_>, [a, b]: &[Side<'_>; 2], t: f64) -> Option<[Ivl; 2]> {
        let ask = self.ask();
        let (p, dp) = edge.point(t);
        let ra = a.read_at(p, dp, t, ask)?;
        let rb = b.read_at(p, dp, t, ask)?;
        self.measure_reads([ra, rb])
    }

    /// The jump in section value `k` past the curvature (1 its rate, 2 the rate's rate)
    /// across faces read through their uses at `t`, sampled at the point (the pin's
    /// `continuity::station`, `Owed::SeamRatesSampled`): `None` for any other claim, or where
    /// a side cannot be read there.
    pub(crate) fn rate_jump_at_uses(
        self,
        edge: &Edge<'_>,
        [a, b]: &[Side<'_>; 2],
        t: f64,
    ) -> Option<f64> {
        let Self::Bend(k @ 1.., _) = self else {
            return None;
        };
        let (p, dp) = edge.point(t);
        let ra = a.rates_at(p, dp, t)?;
        let rb = b.rates_at(p, dp, t)?;
        Some((ra.get(k)? - rb.get(k)?).abs())
    }

    /// The drop's bracket at `t` for faces read through their uses (whole where it has none).
    pub(crate) fn drop_at_uses(self, edge: &Edge<'_>, sides: &[Side<'_>; 2], t: f64) -> Ivl {
        self.measure_uses_at(edge, sides, t)
            .map_or(Ivl::whole(), |q| self.bracket(q))
    }

    /// [`Claim::along`] for faces read through their uses ([`Faces::Uses`]): `Unsupported` at
    /// the first such face for a claim they cannot be judged on ([`Claim::reads_uses`]). The
    /// pieces are cut at the pcurves' knots as well as the curve's.
    pub(crate) fn along_uses(
        self,
        edge: &Edge<'_>,
        sides: &[Side<'_>; 2],
        net: FaceId,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Proof, BodyqError> {
        if !self.reads_uses() {
            return Err(BodyqError::Unsupported(BodyqUnsupported::Nurbs {
                at: Entity::Face(net),
            }));
        }
        let ask = self.ask();
        let pieces = edge.pieces_with(sides, budget, stop)?;
        let [a, b] = sides;
        // the curve's models only where a side reads the curve's point (PF2648)
        let curve = a.reads_curve() || b.reads_curve();
        prove(
            &pieces,
            budget,
            stop,
            |lo, hi| {
                let pd = if curve { edge.piece(lo, hi) } else { None };
                let ra = a.read_over(pd.as_ref(), lo, hi, ask);
                let rb = b.read_over(pd.as_ref(), lo, hi, ask);
                if let Some([qa, qb]) = ra.zip(rb).and_then(|(ra, rb)| self.measure_reads([ra, rb]))
                {
                    let q = [qa.range(), qb.range()];
                    if let AtPoint::Holds = self.judge(q) {
                        return OnPiece::Holds(self.bracket(q));
                    }
                }
                // a net's piece across a knot line, where its one widened read leaves the claim
                // open: read on each cell's polynomial instead, each covering the parameters
                // whose pcurve point lies in its cell, so the claim holds on the piece where it
                // holds on every pair (a jump in the partials at the line, row PF2409)
                let (sa, sb) = (a.split_reads(lo, hi, ask), b.split_reads(lo, hi, ask));
                if sa.is_none() && sb.is_none() {
                    return OnPiece::Open;
                }
                let (Some(ras), Some(rbs)) = (
                    sa.or_else(|| ra.map(|r| vec![r])),
                    sb.or_else(|| rb.map(|r| vec![r])),
                ) else {
                    return OnPiece::Open;
                };
                let mut held: Option<Ivl> = None;
                for ra in &ras {
                    for rb in &rbs {
                        let Some([qa, qb]) = self.measure_reads([*ra, *rb]) else {
                            return OnPiece::Open;
                        };
                        let q = [qa.range(), qb.range()];
                        let AtPoint::Holds = self.judge(q) else {
                            return OnPiece::Open;
                        };
                        let r = self.bracket(q);
                        held = Some(held.map_or(r, |h| h.hull(r)));
                    }
                }
                held.map_or(OnPiece::Open, OnPiece::Holds)
            },
            |t| match self.measure_uses_at(edge, sides, t) {
                Some(q) => self.judge(q),
                None => AtPoint::Open(Ivl::whole()),
            },
            |lo, hi| edge.resolves(lo, hi),
        )
    }
}

/// `x` as a tolerance: finite and not negative.
pub(crate) fn tolerance(x: f64) -> Result<f64, BodyqError> {
    if x.is_finite() && x >= 0.0 {
        Ok(x)
    } else {
        Err(BodyqError::Refused(BodyqRefusal::Tolerance))
    }
}

/// `theta` as an angle claim: finite, not negative and below pi.
pub(crate) fn angle_claim(theta: f64) -> Result<Claim, BodyqError> {
    let theta = tolerance(theta)?;
    if theta >= core::f64::consts::PI {
        return Err(BodyqError::Refused(BodyqRefusal::Tolerance));
    }
    let (d, s) = thresholds(theta);
    Ok(Claim::Angle(d, s))
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    //! The section curvatures of single surfaces against their closed forms (the pin's
    //! in-module curvature tests).

    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_surface::{Cylinder, Sphere, Surface, Torus};

    use super::*;

    /// The bends of `s` at the point `p` of it, across `w`, as midpoints, with the bracket
    /// widths.
    fn bends_at(s: &Surface, p: [f64; 3], w: [f64; 3]) -> ([f64; 3], f64) {
        let (field, sign) = Field::of(s).unwrap();
        let p = Vec3::new(Ivl::from(p[0]), Ivl::from(p[1]), Ivl::from(p[2]));
        let ft = field.foot(p).unwrap();
        let n = ft.n0 * Ivl::from(sign);
        let foot = p - ft.n0 * ft.delta;
        let w = Vec3::new(Ivl::from(w[0]), Ivl::from(w[1]), Ivl::from(w[2]));
        let b = field.bends(foot, n, w).unwrap();
        let width = b.iter().map(|x| x.hi - x.lo).fold(0.0, f64::max);
        (b.map(Ivl::mid), width)
    }

    /// Where one inverse is steep the bracket still holds the angle: `2 asin(sqrt(x) / 2)` at
    /// `D = x`, `S = 4 - x`, and pi less that with the two swapped. For these `x` the arcsine
    /// is `sqrt(x)` to 1e-20, and `4 - x` is exact.
    #[test]
    fn an_angle_s_bracket_holds_it_beside_nothing_and_beside_a_half_turn() {
        use core::f64::consts::PI;
        for k in 1..400_u32 {
            let x = f64::from(k) / 2_251_799_813_685_248.0; // 2^51
            let (small, rest) = (x.sqrt(), 4.0 - x);
            // ranges with the angle at one end
            let to = angle_of(Ivl::new(0.0, rest), Ivl::new(x, 4.0));
            assert!(to.hi >= PI - small, "{k}: {to:?}");
            let from = angle_of(Ivl::new(x, 4.0), Ivl::new(0.0, rest));
            assert!(from.lo <= small, "{k}: {from:?}");
            // the angle alone
            let (x, rest) = (Ivl::from(x), Ivl::from(rest));
            for (b, want) in [(angle_of(rest, x), PI - small), (angle_of(x, rest), small)] {
                assert!(b.lo <= want && want <= b.hi, "{k}: {b:?} for {want}");
                assert!(b.hi - b.lo < 3e-14, "{k}: {b:?}");
            }
        }
        let (zero, four) = (Ivl::from(0.0), Ivl::from(4.0));
        assert!(angle_of(four, zero).hi > PI);
        assert!(angle_of(zero, four).lo <= 0.0);
    }

    fn close(got: f64, want: f64) {
        assert!((got - want).abs() < 1e-12, "{got} vs {want}");
    }

    #[test]
    fn a_sphere_bends_by_its_inverse_radius_both_ways() {
        let s = Surface::Sphere(
            Sphere::new(Frame::WORLD, Length::from_mm(2.0), Sense::Forward).unwrap(),
        );
        for w in [[0.0, 1.0, 0.0], [0.0, 0.0, 1.0]] {
            let (b, width) = bends_at(&s, [2.0, 0.0, 0.0], w);
            close(b[0], -0.5);
            close(b[1], 0.0);
            close(b[2], 0.0);
            assert!(width < 1e-12);
        }
    }

    #[test]
    fn a_cylinder_bends_round_and_not_along() {
        let c = Surface::Cylinder(
            Cylinder::new(Frame::WORLD, Length::from_mm(3.0), Sense::Forward).unwrap(),
        );
        let (round, _) = bends_at(&c, [3.0, 0.0, 1.0], [0.0, 1.0, 0.0]);
        close(round[0], -1.0 / 3.0);
        close(round[1], 0.0);
        close(round[2], 0.0);
        let (along, _) = bends_at(&c, [3.0, 0.0, 1.0], [0.0, 0.0, 1.0]);
        for x in along {
            close(x, 0.0);
        }
        // turned inside out, it bends the other way
        let inner = Surface::Cylinder(
            Cylinder::new(Frame::WORLD, Length::from_mm(3.0), Sense::Reversed).unwrap(),
        );
        let (round, _) = bends_at(&inner, [3.0, 0.0, 1.0], [0.0, 1.0, 0.0]);
        close(round[0], 1.0 / 3.0);
    }

    #[test]
    fn a_saddle_bends_both_ways() {
        // the torus's inner equator: round the tube one way, along the equator the other
        let t = Surface::Torus(
            Torus::new(
                Frame::WORLD,
                Length::from_mm(5.0),
                Length::from_mm(2.0),
                Sense::Forward,
            )
            .unwrap(),
        );
        let p = [3.0, 0.0, 0.0];
        let (tube, _) = bends_at(&t, p, [0.0, 0.0, 1.0]);
        close(tube[0], -0.5);
        let (equator, _) = bends_at(&t, p, [0.0, 1.0, 0.0]);
        close(equator[0], 1.0 / 3.0);
        // a circle's section has no rate of curvature
        close(equator[1], 0.0);
        close(tube[1], 0.0);
        close(tube[2], 0.0);
        close(equator[2], 0.0);
    }

    /// A frame at `o`, its z up and its x along the world's x.
    fn up(o: [f64; 3]) -> Frame {
        Frame::new(
            scx_num::vector3d::Point3::new(o[0], o[1], o[2]),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap()
    }

    /// The puck's side (a cylinder of radius 6 about z) and the circle of radius 6 at height
    /// 3 on it, where a round (a torus of tube 1 about the same axis, its tube circle of
    /// radius 5 at `tube` and height 3) meets it, the two fields oriented outward.
    fn rim(tube: [f64; 3]) -> (Curve, [Field; 2]) {
        let mm = Length::from_mm;
        let side = Surface::Cylinder(Cylinder::new(up([0.0; 3]), mm(6.0), Sense::Forward).unwrap());
        let round = Surface::Torus(Torus::new(up(tube), mm(5.0), mm(1.0), Sense::Forward).unwrap());
        let circle = Curve::Circle(
            scx_curve::Circle::new(up([0.0, 0.0, 3.0]), mm(6.0), Sense::Forward).unwrap(),
        );
        (
            circle,
            [
                Field::natural(&side).unwrap(),
                Field::natural(&round).unwrap(),
            ],
        )
    }

    fn decide(curve: &Curve, f: &[Field; 2]) -> (Option<Proof>, Proof) {
        let edge = Edge::across(curve, 0.0, core::f64::consts::TAU, Faces::Two(Box::new(*f)));
        let claim = angle_claim(1e-8).unwrap();
        let mut budget = Budget::unlimited();
        let stop = Stop::new();
        let turned = claim.turned(&edge, f, &mut budget, &stop).unwrap();
        let along = claim.along(&edge, f, &mut budget, &stop).unwrap();
        (turned, along)
    }

    /// A cubic along the x axis from 0 to 10 over unevenly spaced points and knots, every
    /// weight `w` (`None` polynomial).
    fn cubic_along_x(w: Option<f64>) -> Curve {
        let knots = scx_nurbs::KnotVector::new(
            3,
            vec![
                0.0, 0.0, 0.0, 0.0, 0.1, 0.25, 0.3, 0.55, 0.6, 0.8, 1.0, 1.0, 1.0, 1.0,
            ],
        )
        .unwrap();
        let xs = [0.0, 0.4, 1.5, 2.0, 4.5, 5.0, 7.5, 9.0, 9.7, 10.0];
        let points = xs.iter().map(|&x| [x, 0.0, 0.0]).collect::<Vec<_>>();
        let weights = w.map(|w| vec![w; points.len()]);
        Curve::Nurbs(std::sync::Arc::new(
            scx_nurbs::NurbsCurve::new(knots, points, weights).unwrap(),
        ))
    }

    #[test]
    fn an_edge_curve_whose_weights_are_all_one_number_is_read_as_a_polynomial() {
        // PF2897: a rational edge curve whose weights are all equal is its polynomial twin;
        // its models come from the twin, so the proof and its cost are the polynomial's (the
        // quotient's enclosure over a piece is far wider and halves the pieces many times).
        let mm = Length::from_mm;
        let flat = Surface::Plane(scx_surface::Plane::new(up([0.0; 3])));
        // a cylinder of radius 50 about a line along x, resting on the plane along the x axis,
        // its normal turned inward to meet the plane's: the faces are tangent along the edge
        let axis = Frame::new(
            scx_num::vector3d::Point3::new(0.0, 0.0, 50.0),
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
        )
        .unwrap();
        let side = Surface::Cylinder(Cylinder::new(axis, mm(50.0), Sense::Reversed).unwrap());
        let f = [
            Field::natural(&flat).unwrap(),
            Field::natural(&side).unwrap(),
        ];
        let claim = angle_claim(1e-8).unwrap();
        let run = |curve: &Curve| {
            let edge = Edge::across(curve, 0.0, 1.0, Faces::Two(Box::new(f)));
            let mut budget = Budget::unlimited();
            let proof = claim.along(&edge, &f, &mut budget, &Stop::new()).unwrap();
            (proof, budget.used())
        };
        let (plain, plain_cost) = run(&cubic_along_x(None));
        let (weighted, weighted_cost) = run(&cubic_along_x(Some(2.0)));
        let Proof::Holds(hull) = plain else {
            panic!("the tangent faces hold")
        };
        assert!(matches!(weighted, Proof::Holds(h) if h.lo == hull.lo && h.hi == hull.hi));
        assert_eq!(plain_cost, weighted_cost);
    }

    /// The polynomial an edge under one weight is read as is the stored curve, which is made of
    /// the rounded products of weight and point. At a weight of `2^-1060` they stand up to 3e-5
    /// off the control points, at 0.7 by the last bits. At its ends the curve is the product by
    /// the weight, so its models have to hold that there.
    #[test]
    fn a_model_of_an_edge_under_one_weight_holds_the_stored_curve() {
        let knots =
            || scx_nurbs::KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
        let points = [0.1, 3.3, 6.1, 9.7].map(|x| [x, 0.0, 0.0]).to_vec();
        let tiny = [1040, 1060].map(|k| scx_num::rational::scale_by_pow2(1.0, -k));
        for w in [1.0, 2.0, 0.7].into_iter().chain(tiny) {
            let curve =
                scx_nurbs::NurbsCurve::new(knots(), points.clone(), Some(vec![w; 4])).unwrap();
            let (h, by) =
                scx_nurbs::homogeneous_near_one(curve.weighted_points().unwrap(), &[w; 4]).unwrap();
            let [first, last] = [h[0][0], h[3][0]].map(|h| Ivl::from(h) / Ivl::from(by[0]));
            let curve = Curve::Nurbs(std::sync::Arc::new(curve));
            let edge = Edge::across(&curve, 0.0, 1.0, Faces::Same);
            assert!(edge.low_polynomial(0), "{w:e}");
            let (c, _) = edge.piece(0.0, 1.0).unwrap();
            for (s, end) in [(-1.0, first), (1.0, last)] {
                let model = c.x.at(s);
                let meet = model.lo <= end.hi && end.lo <= model.hi;
                assert!(meet, "{w:e} at {s}: {model:?}, the curve {end:?}");
            }
        }
    }

    #[test]
    fn almost_coaxial_circles_and_meridians_keep_their_angular_bound() {
        let mm = Length::from_mm;
        let (circle, fields) = rim([1e-14, 0., 3.]);
        let tight = angle_claim(1e-8).unwrap();
        let check = |c: &Curve, f: [Field; 2]| {
            let edge = Edge::across(c, 0., core::f64::consts::TAU, Faces::Two(Box::new(f)));
            let q = circle_angle(&edge, &f).unwrap();
            assert!(matches!(tight.judge(q), AtPoint::Holds));
            let mut work = Budget::unlimited();
            let proof = tight.along(&edge, &f, &mut work, &Stop::new()).unwrap();
            assert!(matches!(proof, Proof::Holds(b) if b.hi<1e-8));
            assert_eq!(work.used(), 1);
        };
        check(&circle, fields);
        let frame =
            Frame::new(scx_num::vector3d::Point3::new(5., 0., 3.), Vec3::Y, Vec3::X).unwrap();
        let side = Surface::Cylinder(Cylinder::new(frame, mm(1.), Sense::Forward).unwrap());
        for sense in [Sense::Forward, Sense::Reversed] {
            let meridian = Curve::Circle(scx_curve::Circle::new(frame, mm(1.), sense).unwrap());
            check(&meridian, [Field::natural(&side).unwrap(), fields[1]]);
        }
        // A displacement along the circle's x axis is invisible at
        // parameter zero. It must not be accepted over the whole turn.
        let (_, bad) = rim([1e-4, 0., 3.]);
        assert!(matches!(decide(&circle, &bad).1, Proof::Fails(..)));
        let mut reversed = fields;
        reversed[1].sign *= -1.;
        assert!(matches!(decide(&circle, &reversed).1, Proof::Fails(..)));
    }

    #[test]
    fn a_round_about_its_neighbours_axis_is_decided_at_one_point() {
        // The round and the side share the circle's axis exactly: one point decides, as the
        // pieces do.
        let (circle, f) = rim([0.0, 0.0, 3.0]);
        assert!(
            f.iter()
                .all(|g| g.turns_about(Vec3::new(0.0, 0.0, 3.0), Vec3::new(0.0, 0.0, 1.0)))
        );
        let (turned, along) = decide(&circle, &f);
        assert!(matches!(turned, Some(Proof::Holds(b)) if b.hi < 1e-8));
        assert!(matches!(along, Proof::Holds(_)));
        // A plane across the side at the circle's height meets it square: refuted at one
        // point, as along the pieces.
        let mm = Length::from_mm;
        let side = Surface::Cylinder(Cylinder::new(up([0.0; 3]), mm(6.0), Sense::Forward).unwrap());
        let top = Surface::Plane(scx_surface::Plane::new(up([0.0, 0.0, 3.0])));
        let f = [
            Field::natural(&side).unwrap(),
            Field::natural(&top).unwrap(),
        ];
        let (turned, along) = decide(&circle, &f);
        assert!(matches!(turned, Some(Proof::Fails(..))));
        assert!(matches!(along, Proof::Fails(..)));
    }

    #[test]
    fn a_round_off_the_axis_by_an_ulp_takes_the_pieces() {
        // The round's axis moved off the circle's by one ulp of its height's scale: no
        // symmetry, so no one-point route.
        let (circle, f) = rim([f64::EPSILON, 0.0, 3.0]);
        let (turned, _) = decide(&circle, &f);
        assert!(turned.is_none());
        // A circle whose frame is not exactly orthonormal (its x a turned unit vector, to
        // rounding) is not exactly round about its axis: not taken either.
        let tilted = Frame::new(
            scx_num::vector3d::Point3::new(0.0, 0.0, 3.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(0.6, 0.8, 0.0),
        )
        .unwrap();
        assert!(!orthonormal(*tilted.x(), *tilted.y(), *tilted.z()));
        let circle = Curve::Circle(
            scx_curve::Circle::new(tilted, Length::from_mm(6.0), Sense::Forward).unwrap(),
        );
        let (_, f) = rim([0.0, 0.0, 3.0]);
        let (turned, _) = decide(&circle, &f);
        assert!(turned.is_none());
    }

    /// A cone narrowing to its apex 15 over its base (radius 6, about z through `o`), the
    /// plane through its axis square to y, and the generator in that plane from the base
    /// to the apex, run so that it ends at the apex (PF2390's shape: an edge into the apex,
    /// where the cone's normal is lost within the point's rounding).
    fn into_apex() -> (Curve, [Field; 2], f64) {
        let o = [140.25, -20.5, 7.75];
        let mm = Length::from_mm;
        let cone = Surface::Cone(
            scx_surface::Cone::new(up(o), mm(6.0), fmath::atan(-0.4), Sense::Forward).unwrap(),
        );
        let plane = Surface::Plane(scx_surface::Plane::new(
            Frame::new(
                scx_num::vector3d::Point3::new(o[0], o[1], o[2]),
                Vec3::new(0.0, 1.0, 0.0),
                Vec3::new(1.0, 0.0, 0.0),
            )
            .unwrap(),
        ));
        let base = scx_num::vector3d::Point3::new(o[0] + 6.0, o[1], o[2]);
        let dir = Vec3::new(-6.0, 0.0, 15.0);
        let len = dir.length();
        let line = Curve::Line(scx_curve::Line::new(base, dir * (1.0 / len)).unwrap());
        (
            line,
            [
                Field::natural(&cone).unwrap(),
                Field::natural(&plane).unwrap(),
            ],
            len,
        )
    }

    #[test]
    fn an_edge_into_a_cones_apex_proves_its_gap_and_ends() {
        let (line, f, len) = into_apex();
        let edge = Edge::across(&line, 0.0, len, Faces::Two(Box::new(f)));
        let stop = Stop::new();
        // the gap holds to the apex, where the feet are within the apex's reach of the point
        let mut budget = Budget::new(10_000);
        let gap = Claim::Gap(Ivl::from(1e-10)).along(&edge, &f, &mut budget, &stop);
        let shown = match &gap {
            Ok(Proof::Holds(b)) => format!("holds {b:?}"),
            Ok(Proof::Fails(t, b)) => format!("fails {t} {b:?}"),
            Ok(Proof::Open(t, b)) => format!("open {t} {b:?}"),
            Err(e) => format!("{e:?}"),
        };
        assert!(matches!(gap, Ok(Proof::Holds(b)) if b.hi < 1e-5), "{shown}");
        assert!(budget.used() < 1_000, "{}", budget.used());
        // the faces meet square: refuted
        let mut budget = Budget::new(10_000);
        let angle = angle_claim(1e-3)
            .unwrap()
            .along(&edge, &f, &mut budget, &stop)
            .unwrap();
        assert!(
            matches!(angle, Proof::Fails(_, b) if (b.mid() - core::f64::consts::FRAC_PI_2).abs() < 1e-9)
        );
    }

    #[test]
    fn a_proof_that_never_decides_stops_at_the_points_rounding() {
        // every enclosure open and every middle holding: the pieces split only down to the
        // rounding of the curve's point, not to adjacent floats
        let (line, f, len) = into_apex();
        let edge = Edge::across(&line, len - 1e-9, len, Faces::Two(Box::new(f)));
        let mut budget = Budget::new(1_000_000);
        let proof = prove(
            &edge.pieces(),
            &mut budget,
            &Stop::new(),
            |_, _| OnPiece::Open,
            |_| AtPoint::Holds,
            |lo, hi| edge.resolves(lo, hi),
        )
        .unwrap();
        assert!(matches!(proof, Proof::Open(_, b) if b.hi == f64::INFINITY));
        // 1e-9 over coordinates of about 140 (rounding a few 1e-14): some 10^5 pieces at most
        assert!(budget.used() < 1_000_000, "{}", budget.used());
    }
}

#[cfg(test)]
#[path = "along_walk_tests.rs"]
mod walk_tests;
