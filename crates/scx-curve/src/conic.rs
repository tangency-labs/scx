// Derived from solidcore `solidcore/crates/solidcore/src/curve/ellipse/p1.rs` and
// `solidcore/crates/solidcore/src/curve/ellipse/p2.rs` at commit
// 03e16c9ee766de5b9b1ced845e5149d62ff493b8.
// Upstream record (verbatim from those files): Upstream: `source/SMLib/src/SmEllipse.cpp`,
// `source/SMLib/src/SmCircle.cpp`, `source/SMLib/inc/SmCircle.h`. Upstream:
// `source/SMLib/src/SmEllipse.cpp`, `source/SMLib/inc/SmEllipse.h`.
// Changes: the analytic circle and ellipse only, as plain data (63 X3, X4): a `Frame`, the
// radii as `Length` and a `Sense` replace `SmEllipse`'s placement, STEP domain, polar
// conversion table and NURB twin. The angle is in radians (63 X11) from the frame's x axis
// (the pin's STEP parameter in degrees, 63 D13), period `2 pi`, over every `t`: the pin's
// fold into `[0, 360]` and its domain clamp are gone (an arc is a restriction, CU5). A
// mirrored conic is `Sense::Reversed` (63 D14) where the pin flipped its y axis. The pin's
// circle rule (`create_canonical_circle` refuses a radius not above `SM_EFF_ZERO`) holds for
// both radii of an ellipse too, where `Ellipse::new` built any; non-finite data is refused.
// `evaluate_step` (three derivatives at most, `cos`/`sin` of the degree angle) becomes
// `point` and the fixed-order `jet::<D>` of any order, one scalar-generic evaluator
// (`point_over`, `jet_over`) on `fmath::sin_cos`. The point keeps the pin's sum order
// (`o + a cos x + b sin y`). The 2-D twins (`Circle2`, `Ellipse2`) are new, where the pin
// used a 3-D conic of dimension 2.

use scx_num::domain::ParamDomain;
use scx_num::fmath;
use scx_num::frame::{Frame, Frame2, Sense};
use scx_num::jet::{CurveJet, CurveJet2};
use scx_num::math::{Affine, EFF_ZERO, square_and_even};
use scx_num::trig::Trig;
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;

use crate::curve::Curve;
use crate::edit::ParamShift;
use crate::error::{CurveError, Degenerate, Part, SemiAxis};

/// The circle `centre + r (cos t x + sin t y)` in a [`Frame`], `t` the angle in radians
/// from x, period `2 pi`. [`Sense::Reversed`] runs it the other way about z
/// (`centre + r (cos t x - sin t y)`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Circle {
    frame: Frame,
    radius: Length,
    sense: Sense,
}

/// The ellipse `centre + a cos t x + b sin t y` in a [`Frame`], `a` along x and `b` along
/// y, `t` in radians, period `2 pi`. [`Sense::Reversed`] negates the `y` term.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Ellipse {
    frame: Frame,
    semi_x: Length,
    semi_y: Length,
    sense: Sense,
}

/// The circle `centre + r (cos t x + sin t y)` in the plane, in a [`Frame2`]
/// (counter-clockwise when [`Sense::Forward`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Circle2 {
    frame: Frame2,
    radius: Length,
    sense: Sense,
}

/// The ellipse `centre + a cos t x + b sin t y` in the plane, in a [`Frame2`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Ellipse2 {
    frame: Frame2,
    semi_x: Length,
    semi_y: Length,
    sense: Sense,
}

impl Circle {
    /// The circle of `radius` in `frame`, run in `sense` about its z.
    ///
    /// # Errors
    ///
    /// [`CurveError::NotFinite`] for an infinite or NaN radius; [`Degenerate::Radius`] for
    /// one not above [`EFF_ZERO`](scx_num::math::EFF_ZERO).
    pub fn new(frame: Frame, radius: Length, sense: Sense) -> crate::Result<Self> {
        radius_ok(radius)?;
        Ok(Self {
            frame,
            radius,
            sense,
        })
    }

    /// The centre and axes.
    #[must_use]
    pub const fn frame(&self) -> &Frame {
        &self.frame
    }

    /// The radius.
    #[must_use]
    pub const fn radius(&self) -> Length {
        self.radius
    }

    /// Which way it runs about its frame's z.
    #[must_use]
    pub const fn sense(&self) -> Sense {
        self.sense
    }

    /// A turn: period `2 pi` from `0`.
    #[must_use]
    pub const fn domain(&self) -> ParamDomain {
        ParamDomain::TURN
    }

    /// The point at angle `t`.
    #[must_use]
    pub fn point(&self, t: f64) -> Point3 {
        self.point_over(t)
    }

    /// The point and the first `D` derivatives at angle `t`. A circle is smooth, so `side`
    /// changes nothing.
    #[must_use]
    pub fn jet<const D: usize>(&self, t: f64, side: Approach) -> CurveJet<D> {
        let _ = side;
        self.jet_over(t)
    }

    /// The point at angle `t` in the scalar `T` (an enclosure in
    /// [`Ivl`](scx_num::interval::Ivl)).
    #[must_use]
    pub fn point_over<T: Trig>(&self, t: T) -> Point3<T> {
        let r = self.radius.mm();
        point3(&self.frame, r, r * self.sense.sign(), t)
    }

    /// [`Self::point`] at each of `ts`, into `out`, zipped (`Curve::eval_many` checks the
    /// lengths); each point has `point`'s bits.
    pub(crate) fn fill(&self, ts: &[f64], out: &mut [Point3]) {
        let r = self.radius.mm();
        points3(&self.frame, r, r * self.sense.sign(), ts, out);
    }

    /// The point and the first `D` derivatives at angle `t` in the scalar `T`.
    #[must_use]
    pub fn jet_over<T: Trig, const D: usize>(&self, t: T) -> CurveJet<D, T> {
        let r = self.radius.mm();
        jet3(&self.frame, r, r * self.sense.sign(), t)
    }

    /// [`Self::jet_over`] with the point moved by `-about`, the frame's origin taken less
    /// `about` before the radius terms are added ([`Curve::jet_about_over`]).
    pub(crate) fn jet_about_over<T: Trig, const D: usize>(
        &self,
        t: T,
        about: Point3,
    ) -> CurveJet<D, T> {
        let r = self.radius.mm();
        let o = less(self.frame.origin(), about);
        jet3_from(o, &self.frame, r, r * self.sense.sign(), t)
    }

    /// [`Self::jet_about_over`] in the axes `to` reads a vector in, the frame taken there first.
    pub(crate) fn jet_in_over<T: Trig, const D: usize>(
        &self,
        t: T,
        about: Point3,
        to: impl Fn(Vec3<T>) -> Vec3<T>,
    ) -> CurveJet<D, T> {
        let r = self.radius.mm();
        jet3_in(&self.frame, about, to, (r, r * self.sense.sign()), t)
    }

    /// The same circle run the other way, `C'(t) = C(-t)`: the sense reversed, the frame
    /// and radius kept. Exact: `C'(t)` has `C(-t)`'s bits (the sine is odd and the cosine
    /// even to the bit).
    #[must_use]
    pub fn reversed(&self) -> Self {
        Self {
            sense: self.sense.reversed(),
            ..*self
        }
    }

    /// The image under `a`, and the shift of its parameter: with `(c, s)` the result,
    /// `c.point(t + s.by())` is `a(self.point(t))` up to rounding.
    ///
    /// Where `a` is a similarity on the circle's plane (its images of the frame's x and y
    /// are square and of one length, to 16 roundings) the image is a circle on the image
    /// frame, its radius scaled, the shift zero. Otherwise it is an [`Ellipse`] on its
    /// principal axes, its angle shifted by the turn from the image of x to the major or
    /// minor axis nearest it (within an eighth of a turn). The sense is kept: the frame's z
    /// is the right-handed normal of the images of x and y, and a mirror leaves the image
    /// running the same way about it (research 63 §3.9).
    ///
    /// # Errors
    ///
    /// [`CurveError::NotFinite`] for a map that is not finite ([`Part::Map`]) or an image
    /// that overflows; a degenerate radius or semi-axis, or [`Degenerate::Plane`], where
    /// `a` flattens the circle.
    pub fn transformed(&self, a: &Affine) -> crate::Result<(Curve, ParamShift)> {
        let r = self.radius.mm();
        let im = image(&self.frame, r, r * self.sense.sign(), a, true)?;
        let shift = ParamShift::new(im.shift);
        Ok(if im.similar {
            let radius = Length::from_mm(kept(a, 0.5 * (im.a + im.b), r));
            (Self::new(im.frame, radius, im.sense)?.into(), shift)
        } else {
            let (a, b) = (Length::from_mm(im.a), Length::from_mm(im.b));
            (Ellipse::new(im.frame, a, b, im.sense)?.into(), shift)
        })
    }
}

impl Ellipse {
    /// The ellipse in `frame` with semi-axis `semi_x` along its x and `semi_y` along its y,
    /// run in `sense` about its z. Either may be the longer.
    ///
    /// # Errors
    ///
    /// [`CurveError::NotFinite`] for an infinite or NaN semi-axis; [`Degenerate::SemiAxis`]
    /// for one not above [`EFF_ZERO`](scx_num::math::EFF_ZERO).
    pub fn new(frame: Frame, semi_x: Length, semi_y: Length, sense: Sense) -> crate::Result<Self> {
        semi_axis_ok(SemiAxis::X, semi_x)?;
        semi_axis_ok(SemiAxis::Y, semi_y)?;
        Ok(Self {
            frame,
            semi_x,
            semi_y,
            sense,
        })
    }

    /// The centre and axes.
    #[must_use]
    pub const fn frame(&self) -> &Frame {
        &self.frame
    }

    /// The semi-axis along the frame's x.
    #[must_use]
    pub const fn semi_x(&self) -> Length {
        self.semi_x
    }

    /// The semi-axis along the frame's y.
    #[must_use]
    pub const fn semi_y(&self) -> Length {
        self.semi_y
    }

    /// Which way it runs about its frame's z.
    #[must_use]
    pub const fn sense(&self) -> Sense {
        self.sense
    }

    /// A turn: period `2 pi` from `0`.
    #[must_use]
    pub const fn domain(&self) -> ParamDomain {
        ParamDomain::TURN
    }

    /// The point at angle `t`.
    #[must_use]
    pub fn point(&self, t: f64) -> Point3 {
        self.point_over(t)
    }

    /// The point and the first `D` derivatives at angle `t`; `side` changes nothing.
    #[must_use]
    pub fn jet<const D: usize>(&self, t: f64, side: Approach) -> CurveJet<D> {
        let _ = side;
        self.jet_over(t)
    }

    /// The point at angle `t` in the scalar `T`.
    #[must_use]
    pub fn point_over<T: Trig>(&self, t: T) -> Point3<T> {
        point3(
            &self.frame,
            self.semi_x.mm(),
            self.semi_y.mm() * self.sense.sign(),
            t,
        )
    }

    /// [`Self::point`] at each of `ts`, into `out`, zipped (`Curve::eval_many` checks the
    /// lengths); each point has `point`'s bits.
    pub(crate) fn fill(&self, ts: &[f64], out: &mut [Point3]) {
        points3(
            &self.frame,
            self.semi_x.mm(),
            self.semi_y.mm() * self.sense.sign(),
            ts,
            out,
        );
    }

    /// The point and the first `D` derivatives at angle `t` in the scalar `T`.
    #[must_use]
    pub fn jet_over<T: Trig, const D: usize>(&self, t: T) -> CurveJet<D, T> {
        jet3(
            &self.frame,
            self.semi_x.mm(),
            self.semi_y.mm() * self.sense.sign(),
            t,
        )
    }

    /// [`Self::jet_over`] with the point moved by `-about`, as [`Circle::jet_about_over`].
    pub(crate) fn jet_about_over<T: Trig, const D: usize>(
        &self,
        t: T,
        about: Point3,
    ) -> CurveJet<D, T> {
        let o = less(self.frame.origin(), about);
        let (a, b) = (self.semi_x.mm(), self.semi_y.mm() * self.sense.sign());
        jet3_from(o, &self.frame, a, b, t)
    }

    /// [`Self::jet_about_over`] in the axes `to` reads a vector in, as [`Circle::jet_in_over`].
    pub(crate) fn jet_in_over<T: Trig, const D: usize>(
        &self,
        t: T,
        about: Point3,
        to: impl Fn(Vec3<T>) -> Vec3<T>,
    ) -> CurveJet<D, T> {
        let (a, b) = (self.semi_x.mm(), self.semi_y.mm() * self.sense.sign());
        jet3_in(&self.frame, about, to, (a, b), t)
    }

    /// The same ellipse run the other way, `C'(t) = C(-t)`: the sense reversed, the frame
    /// and semi-axes kept. Exact: `C'(t)` has `C(-t)`'s bits (the sine is odd and the cosine
    /// even to the bit).
    #[must_use]
    pub fn reversed(&self) -> Self {
        Self {
            sense: self.sense.reversed(),
            ..*self
        }
    }

    /// The image under `a`, and the shift of its parameter, as [`Circle::transformed`]: an
    /// ellipse always. Where the images of its axes are square (to 16 roundings) it keeps them
    /// and the shift is zero; otherwise it is placed on its principal axes.
    ///
    /// # Errors
    ///
    /// As [`Circle::transformed`].
    pub fn transformed(&self, a: &Affine) -> crate::Result<(Self, ParamShift)> {
        let b = self.semi_y.mm() * self.sense.sign();
        let im = image(&self.frame, self.semi_x.mm(), b, a, false)?;
        let (sx, sy) = if im.similar {
            (
                kept(a, im.a, self.semi_x.mm()),
                kept(a, im.b, self.semi_y.mm()),
            )
        } else {
            (im.a, im.b)
        };
        let (sx, sy) = (Length::from_mm(sx), Length::from_mm(sy));
        Ok((
            Self::new(im.frame, sx, sy, im.sense)?,
            ParamShift::new(im.shift),
        ))
    }
}

impl Circle2 {
    /// The circle of `radius` in `frame`, counter-clockwise when `sense` is forward.
    ///
    /// # Errors
    ///
    /// As [`Circle::new`].
    pub fn new(frame: Frame2, radius: Length, sense: Sense) -> crate::Result<Self> {
        radius_ok(radius)?;
        Ok(Self {
            frame,
            radius,
            sense,
        })
    }

    /// The centre and axes.
    #[must_use]
    pub const fn frame(&self) -> &Frame2 {
        &self.frame
    }

    /// The radius.
    #[must_use]
    pub const fn radius(&self) -> Length {
        self.radius
    }

    /// Counter-clockwise ([`Sense::Forward`]) or clockwise.
    #[must_use]
    pub const fn sense(&self) -> Sense {
        self.sense
    }

    /// A turn: period `2 pi` from `0`.
    #[must_use]
    pub const fn domain(&self) -> ParamDomain {
        ParamDomain::TURN
    }

    /// The point at angle `t`.
    #[must_use]
    pub fn point(&self, t: f64) -> Point2 {
        self.point_over(t)
    }

    /// The point and the first `D` derivatives at angle `t`; `side` changes nothing.
    #[must_use]
    pub fn jet<const D: usize>(&self, t: f64, side: Approach) -> CurveJet2<D> {
        let _ = side;
        self.jet_over(t)
    }

    /// The point at angle `t` in the scalar `T`.
    #[must_use]
    pub fn point_over<T: Trig>(&self, t: T) -> Point2<T> {
        let r = self.radius.mm();
        point2(&self.frame, r, r * self.sense.sign(), t)
    }

    /// [`Self::point`] at each of `ts`, into `out`, zipped (`Curve::eval_many` checks the
    /// lengths); each point has `point`'s bits.
    pub(crate) fn fill(&self, ts: &[f64], out: &mut [Point2]) {
        let r = self.radius.mm();
        points2(&self.frame, r, r * self.sense.sign(), ts, out);
    }

    /// The point and the first `D` derivatives at angle `t` in the scalar `T`.
    #[must_use]
    pub fn jet_over<T: Trig, const D: usize>(&self, t: T) -> CurveJet2<D, T> {
        let r = self.radius.mm();
        jet2(&self.frame, r, r * self.sense.sign(), t)
    }

    /// The same circle run the other way, `C'(t) = C(-t)`: the sense reversed, the frame
    /// and radius kept. Exact: `C'(t)` has `C(-t)`'s bits (the sine is odd and the cosine
    /// even to the bit).
    #[must_use]
    pub fn reversed(&self) -> Self {
        Self {
            sense: self.sense.reversed(),
            ..*self
        }
    }
}

impl Ellipse2 {
    /// The ellipse in `frame` with semi-axes `semi_x` and `semi_y`, counter-clockwise when
    /// `sense` is forward.
    ///
    /// # Errors
    ///
    /// As [`Ellipse::new`].
    pub fn new(frame: Frame2, semi_x: Length, semi_y: Length, sense: Sense) -> crate::Result<Self> {
        semi_axis_ok(SemiAxis::X, semi_x)?;
        semi_axis_ok(SemiAxis::Y, semi_y)?;
        Ok(Self {
            frame,
            semi_x,
            semi_y,
            sense,
        })
    }

    /// The centre and axes.
    #[must_use]
    pub const fn frame(&self) -> &Frame2 {
        &self.frame
    }

    /// The semi-axis along the frame's x.
    #[must_use]
    pub const fn semi_x(&self) -> Length {
        self.semi_x
    }

    /// The semi-axis along the frame's y.
    #[must_use]
    pub const fn semi_y(&self) -> Length {
        self.semi_y
    }

    /// Counter-clockwise ([`Sense::Forward`]) or clockwise.
    #[must_use]
    pub const fn sense(&self) -> Sense {
        self.sense
    }

    /// A turn: period `2 pi` from `0`.
    #[must_use]
    pub const fn domain(&self) -> ParamDomain {
        ParamDomain::TURN
    }

    /// The point at angle `t`.
    #[must_use]
    pub fn point(&self, t: f64) -> Point2 {
        self.point_over(t)
    }

    /// The point and the first `D` derivatives at angle `t`; `side` changes nothing.
    #[must_use]
    pub fn jet<const D: usize>(&self, t: f64, side: Approach) -> CurveJet2<D> {
        let _ = side;
        self.jet_over(t)
    }

    /// The point at angle `t` in the scalar `T`.
    #[must_use]
    pub fn point_over<T: Trig>(&self, t: T) -> Point2<T> {
        point2(
            &self.frame,
            self.semi_x.mm(),
            self.semi_y.mm() * self.sense.sign(),
            t,
        )
    }

    /// [`Self::point`] at each of `ts`, into `out`, zipped (`Curve::eval_many` checks the
    /// lengths); each point has `point`'s bits.
    pub(crate) fn fill(&self, ts: &[f64], out: &mut [Point2]) {
        points2(
            &self.frame,
            self.semi_x.mm(),
            self.semi_y.mm() * self.sense.sign(),
            ts,
            out,
        );
    }

    /// The point and the first `D` derivatives at angle `t` in the scalar `T`.
    #[must_use]
    pub fn jet_over<T: Trig, const D: usize>(&self, t: T) -> CurveJet2<D, T> {
        jet2(
            &self.frame,
            self.semi_x.mm(),
            self.semi_y.mm() * self.sense.sign(),
            t,
        )
    }

    /// The same ellipse run the other way, `C'(t) = C(-t)`: the sense reversed, the frame
    /// and semi-axes kept. Exact: `C'(t)` has `C(-t)`'s bits (the sine is odd and the cosine
    /// even to the bit).
    #[must_use]
    pub fn reversed(&self) -> Self {
        Self {
            sense: self.sense.reversed(),
            ..*self
        }
    }
}

// ---------------------------------------------------------------- the one evaluator

/// The coefficients of x and y in `C^(k)` of `(a cos t, b sin t)`: the derivatives turn
/// with period four.
fn coeffs<T: Trig>(k: usize, a: T, b: T, s: T, c: T) -> (T, T) {
    match k % 4 {
        0 => (a * c, b * s),
        1 => (-(a * s), b * c),
        2 => (-(a * c), -(b * s)),
        _ => (a * s, -(b * c)),
    }
}

/// `o + a cos t x + b sin t y`, summed in the pin's order.
fn point3<T: Trig>(f: &Frame, a: f64, b: f64, t: T) -> Point3<T> {
    let (s, c) = t.sin_cos();
    let (a, b) = (T::lift(a), T::lift(b));
    let (x, y) = (lift3::<T>(f.x().as_vec()), lift3::<T>(f.y().as_vec()));
    f.origin().map(T::lift) + x * (a * c) + y * (b * s)
}

fn jet3<T: Trig, const D: usize>(f: &Frame, a: f64, b: f64, t: T) -> CurveJet<D, T> {
    jet3_from(f.origin().map(T::lift), f, a, b, t)
}

/// [`jet3`] with the frame's origin given as `o` in `T`: the frame's origin less a point
/// near the curve (see [`Curve::jet_about_over`]).
fn jet3_from<T: Trig, const D: usize>(
    o: Point3<T>,
    f: &Frame,
    a: f64,
    b: f64,
    t: T,
) -> CurveJet<D, T> {
    let (x, y) = (lift3::<T>(f.x().as_vec()), lift3::<T>(f.y().as_vec()));
    jet3_on(o, (x, y), (a, b), t)
}

/// [`jet3`] about `about` in the axes `to` reads a vector in: over a box of `t` each coordinate
/// there is a sinusoid of its own, not a sum of three that each span the box.
fn jet3_in<T: Trig, const D: usize>(
    f: &Frame,
    about: Point3,
    to: impl Fn(Vec3<T>) -> Vec3<T>,
    semi: (f64, f64),
    t: T,
) -> CurveJet<D, T> {
    let o = to(less::<T>(f.origin(), about).to_vec()).to_point();
    let axes = (to(lift3(f.x().as_vec())), to(lift3(f.y().as_vec())));
    jet3_on(o, axes, semi, t)
}

/// [`jet3_from`] with the frame's axes given in `T` too: the whole frame read in other axes.
fn jet3_on<T: Trig, const D: usize>(
    o: Point3<T>,
    (x, y): (Vec3<T>, Vec3<T>),
    (a, b): (f64, f64),
    t: T,
) -> CurveJet<D, T> {
    let (s, c) = t.sin_cos();
    let (a, b) = (T::lift(a), T::lift(b));
    let (cx, cy) = coeffs(0, a, b, s, c);
    CurveJet {
        point: o + x * cx + y * cy,
        d: core::array::from_fn(|k| {
            let (cx, cy) = coeffs(k + 1, a, b, s, c);
            x * cx + y * cy
        }),
    }
}

fn point2<T: Trig>(f: &Frame2, a: f64, b: f64, t: T) -> Point2<T> {
    let (s, c) = t.sin_cos();
    let (a, b) = (T::lift(a), T::lift(b));
    let (x, y) = (lift2::<T>(f.x().as_vec()), lift2::<T>(f.y().as_vec()));
    f.origin().map(T::lift) + x * (a * c) + y * (b * s)
}

fn jet2<T: Trig, const D: usize>(f: &Frame2, a: f64, b: f64, t: T) -> CurveJet2<D, T> {
    let (s, c) = t.sin_cos();
    let (a, b) = (T::lift(a), T::lift(b));
    let (x, y) = (lift2::<T>(f.x().as_vec()), lift2::<T>(f.y().as_vec()));
    let (cx, cy) = coeffs(0, a, b, s, c);
    CurveJet2 {
        point: f.origin().map(T::lift) + x * cx + y * cy,
        d: core::array::from_fn(|k| {
            let (cx, cy) = coeffs(k + 1, a, b, s, c);
            x * cx + y * cy
        }),
    }
}

/// [`point3`] in `f64` at each of `ts`, into `out` (zipped: the caller checks the lengths),
/// with the frame's axes read once: the same operations in the same order, so each point has
/// [`point3`]'s bits. Reading `y` (a cross product, D12) once per batch is the saving.
fn points3(f: &Frame, a: f64, b: f64, ts: &[f64], out: &mut [Point3]) {
    let (o, x, y) = (f.origin(), f.x().as_vec(), f.y().as_vec());
    for (p, &t) in out.iter_mut().zip(ts) {
        let (s, c) = Trig::sin_cos(t);
        *p = o + x * (a * c) + y * (b * s);
    }
}

/// [`point2`] in `f64` at each of `ts`, into `out`, as [`points3`].
fn points2(f: &Frame2, a: f64, b: f64, ts: &[f64], out: &mut [Point2]) {
    let (o, x, y) = (f.origin(), f.x().as_vec(), f.y().as_vec());
    for (p, &t) in out.iter_mut().zip(ts) {
        let (s, c) = Trig::sin_cos(t);
        *p = o + x * (a * c) + y * (b * s);
    }
}

/// `o - about` per coordinate in `T`: one rounding of a difference (an enclosure in
/// [`Ivl`](scx_num::interval::Ivl)), of the two points' distance, not their size.
pub(crate) fn less<T: Trig>(o: Point3, about: Point3) -> Point3<T> {
    let l = T::lift;
    Point3::new(
        l(o.x) - l(about.x),
        l(o.y) - l(about.y),
        l(o.z) - l(about.z),
    )
}

fn lift3<T: Trig>(v: Vec3) -> Vec3<T> {
    v.map(T::lift)
}

fn lift2<T: Trig>(v: Vec2) -> Vec2<T> {
    v.map(T::lift)
}

// ---------------------------------------------------------------- the affine image

/// A size's image `now` under the similarity `m`, or the size `was` itself to the bit where the
/// map keeps sizes ([`Affine::keeps_sizes`]): a turn's rounded sines are no scale (PF7245).
pub(crate) fn kept(m: &Affine, now: f64, was: f64) -> f64 {
    if m.keeps_sizes() { was } else { now }
}

/// A conic's image under an affine map, placed: `frame.origin + a cos t x + b sin t y'`
/// with `y'` the frame's y times `sense`, at `t` the old angle plus `shift`.
struct Image {
    frame: Frame,
    a: f64,
    b: f64,
    sense: Sense,
    shift: f64,
    similar: bool,
}

/// The image of `o + a cos t x + b sin t y` (`b` signed by the sense) under `m`.
///
/// The image is `m(o) + U cos t + V sin t` with `U = a A x`, `V = b A y`. Under a
/// similarity on the plane (`A x` and `A y` square and of one length) `U` and `V` are
/// already square, so the frame takes `A x` and the shift is zero. Otherwise the principal
/// axes are at the angle `t0` with `tan 2 t0 = 2 U.V / (|U|^2 - |V|^2)`, taken in
/// `[-pi/4, pi/4]`. A `U.V` within 16 roundings of `|U| |V|` is taken as 0, so axes that stay
/// square give `t0 = 0` exactly and the parameter is kept. Then
/// `U cos t + V sin t = U' cos (t - t0) + V' sin (t - t0)` with `U' = U cos t0 + V sin t0`
/// and `V' = V cos t0 - U sin t0`, square. The frame's z is the right-handed normal of
/// `A x` and `A y` in both cases, and the sense the side of `V'` (or `V`) about it.
/// `circle` names a circle's causes for a circle's sizes under a similarity.
fn image(f: &Frame, a: f64, b: f64, m: &Affine, circle: bool) -> crate::Result<Image> {
    if !m.is_finite() {
        return Err(CurveError::NotFinite(Part::Map));
    }
    let origin = m.apply(f.origin());
    if !origin.is_finite() {
        return Err(CurveError::NotFinite(Part::Origin));
    }
    let ax = m.apply_vec(f.x().as_vec());
    let ay = m.apply_vec(f.y().as_vec());
    let similar = square_and_even(&[ax, ay]);
    let (x, y, t0) = if similar {
        (ax * a, ay * b, 0.0)
    } else {
        let (u, v) = (ax * a, ay * b);
        let (p, q, r) = (u.dot(u), v.dot(v), u.dot(v));
        let square = r.abs() <= 16.0 * f64::EPSILON * u.length() * v.length();
        let r = if square { 0.0 } else { r };
        let s = if p >= q { 1.0 } else { -1.0 };
        let t0 = 0.5 * fmath::atan2(2.0 * r * s, (p - q) * s);
        let (sn, cs) = Trig::sin_cos(t0);
        (u * cs + v * sn, v * cs - u * sn, t0)
    };
    let (len_x, len_y) = (x.length(), y.length());
    if circle && similar {
        radius_ok(Length::from_mm(len_x))?;
        radius_ok(Length::from_mm(len_y))?;
    } else {
        semi_axis_ok(SemiAxis::X, Length::from_mm(len_x))?;
        semi_axis_ok(SemiAxis::Y, Length::from_mm(len_y))?;
    }
    let frame =
        Frame::new(origin, ax.cross(ay), x).ok_or(CurveError::Degenerate(Degenerate::Plane))?;
    let sense = if y.dot(frame.y().as_vec()) < 0.0 {
        Sense::Reversed
    } else {
        Sense::Forward
    };
    Ok(Image {
        frame,
        a: len_x,
        b: len_y,
        sense,
        shift: -t0,
        similar,
    })
}

// ---------------------------------------------------------------- validation

/// The pin's circle rule (`RadiusNotPositive`: not above `SM_EFF_ZERO`).
fn radius_ok(r: Length) -> crate::Result<()> {
    let r = r.mm();
    if !r.is_finite() {
        return Err(CurveError::NotFinite(Part::Radius));
    }
    if r <= EFF_ZERO {
        return Err(CurveError::Degenerate(Degenerate::Radius { radius: r }));
    }
    Ok(())
}

/// The circle rule, for each semi-axis.
fn semi_axis_ok(axis: SemiAxis, len: Length) -> crate::Result<()> {
    let l = len.mm();
    if !l.is_finite() {
        return Err(CurveError::NotFinite(Part::SemiAxis(axis)));
    }
    if l <= EFF_ZERO {
        return Err(CurveError::Degenerate(Degenerate::SemiAxis {
            axis,
            length: l,
        }));
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::truth::{holds, near};
    use scx_base::hash::Rng;
    use scx_num::interval::Ivl;
    use scx_num::math::{HALF_PI, PI, TWO_PI};
    use scx_testkit::analytic;
    use scx_testkit::dd::Dd;
    use scx_testkit::sample;

    /// Under a map that stretches its plane by 1.5e154 one way and 1e154 the other, whose squares
    /// overflow, no conic is taken as turned and scaled: the sizes of its image are refused, and at
    /// 1e150 it is the ellipse those stretches give.
    #[test]
    fn a_map_whose_squares_overflow_makes_no_circle() {
        let c = core::f64::consts::FRAC_1_SQRT_2;
        let map = |k: f64| {
            Affine::from_axes(
                Vec3::new(1.5 * k * c, -k * c, 0.0),
                Vec3::new(1.5 * k * c, k * c, 0.0),
                Vec3::new(0.0, 0.0, k),
                Point3::ORIGIN,
            )
        };
        let f = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X + Vec3::Y).unwrap();
        let (one, s) = (Length::from_mm(1.0), Sense::Forward);
        let circle = Circle::new(f, one, s).unwrap();
        let Curve::Ellipse(e) = circle.transformed(&map(1e150)).unwrap().0 else {
            panic!("an ellipse");
        };
        assert!((e.semi_x().mm() / 1.5e150 - 1.0).abs() < 1e-14);
        assert!((e.semi_y().mm() / 1e150 - 1.0).abs() < 1e-14);
        let a = map(1e154);
        assert!(circle.transformed(&a).is_err());
        assert!(
            Ellipse::new(f, one, one, s)
                .unwrap()
                .transformed(&a)
                .is_err()
        );
        let hyperbola = crate::Hyperbola::new(f, one, one, s).unwrap();
        assert!(hyperbola.transformed(&a).is_err());
        let parabola = crate::Parabola::new(f, one, s).unwrap();
        assert!(parabola.transformed(&a).is_err());
    }

    /// A turn keeps every conic's sizes to the bit; a scale past the 16 roundings is applied.
    #[test]
    fn a_turn_keeps_every_size() {
        let f = Frame::new(
            Point3::new(2000.0, -3.0, 7.0),
            Vec3::new(1.0, 2.0, 3.0),
            Vec3::new(3.0, 0.0, -1.0),
        )
        .unwrap();
        let mm = Length::from_mm;
        let s = Sense::Forward;
        let circle = Circle::new(f, mm(3.7), s).unwrap();
        let ellipse = Ellipse::new(f, mm(3.7), mm(1.3), s).unwrap();
        let parabola = crate::Parabola::new(f, mm(3.7), s).unwrap();
        let hyperbola = crate::Hyperbola::new(f, mm(3.7), mm(1.3), s).unwrap();
        let sizes = |a: &Affine| {
            let Curve::Circle(c) = circle.transformed(a).unwrap().0 else {
                panic!("a similarity keeps the kind");
            };
            let e = ellipse.transformed(a).unwrap().0;
            let p = parabola.transformed(a).unwrap().0;
            let h = hyperbola.transformed(a).unwrap().0;
            [
                c.radius(),
                e.semi_x(),
                e.semi_y(),
                p.focal(),
                h.semi_x(),
                h.semi_y(),
            ]
            .map(Length::mm)
        };
        let o = Point3::new(0.0, 0.0, 0.0);
        for i in 0..400 {
            let t = f64::from(i);
            let axis = Vec3::new(
                fmath::sin(1.7 * t),
                fmath::cos(2.3 * t),
                fmath::sin(0.9 * t) + 0.2,
            );
            let a = Affine::rotation(o, axis, 0.063 * t + 0.1).unwrap();
            assert_eq!(sizes(&a), [3.7, 3.7, 1.3, 3.7, 3.7, 1.3], "turn {i}");
        }
        for by in [12.0 * f64::EPSILON, 16.0 * f64::EPSILON, 1e-12] {
            let grown = sizes(&Affine::uniform_scaling(o, 1.0 + by).unwrap());
            for (now, was) in grown.iter().zip([3.7, 3.7, 1.3, 3.7, 3.7, 1.3]) {
                assert!((now / was - 1.0 - by).abs() <= 2.0 * f64::EPSILON, "{by:e}");
            }
        }
    }

    /// A conic as the evaluator sees it: frame, `a`, signed `b`.
    struct Case {
        frame: Frame,
        a: f64,
        b: f64,
        ellipse: Ellipse,
    }

    fn frame(rng: &mut Rng, scale: f64) -> Frame {
        let f = sample::frame(rng, scale);
        Frame::new(Point3::from(f.origin), Vec3::from(f.z), Vec3::from(f.x)).unwrap()
    }

    fn cases(seed: u64) -> Vec<Case> {
        let mut rng = Rng::new(seed);
        let mut out = Vec::new();
        for (scale, size) in [(1.0, 1.0), (1e3, 1e-3), (1e-3, 1e3), (0.0, 1.0)] {
            for i in 0..30 {
                let frame = frame(&mut rng, scale);
                let a = size * (0.25 + rng.next_f64());
                let b = if i % 3 == 0 {
                    a
                } else {
                    size * (0.25 + rng.next_f64())
                };
                let sense = if i % 2 == 0 {
                    Sense::Forward
                } else {
                    Sense::Reversed
                };
                let ellipse =
                    Ellipse::new(frame, Length::from_mm(a), Length::from_mm(b), sense).unwrap();
                out.push(Case {
                    frame,
                    a,
                    b: b * sense.sign(),
                    ellipse,
                });
            }
        }
        out
    }

    fn params(rng: &mut Rng) -> Vec<f64> {
        let mut t = vec![
            0.0,
            -0.0,
            HALF_PI,
            PI,
            -PI,
            TWO_PI,
            HALF_PI.next_up(),
            PI.next_down(),
            1e3,
            -1e5,
            1e-300,
        ];
        t.extend((0..16).map(|_| 4.0 * PI * rng.next_signed_unit()));
        t
    }

    fn truth(c: &Case) -> analytic::Ellipse {
        let f = &c.frame;
        analytic::Ellipse {
            frame: analytic::Frame {
                origin: f.origin().to_array(),
                x: f.x().as_vec().to_array(),
                y: f.y().as_vec().to_array(),
                z: f.z().as_vec().to_array(),
            },
            semi_x: c.a,
            semi_y: c.b,
        }
    }

    /// The size of each coordinate's terms: what its rounding errors scale with.
    fn scale(c: &Case, k: usize, i: usize) -> f64 {
        let o = if k == 0 {
            c.frame.origin().to_array()[i].abs()
        } else {
            0.0
        };
        o + (c.a * c.frame.x().as_vec().to_array()[i]).abs()
            + (c.b * c.frame.y().as_vec().to_array()[i]).abs()
    }

    #[test]
    fn points_and_jets_match_the_double_double_truth() {
        let mut rng = Rng::new(11);
        let mut n = 0;
        for c in cases(1) {
            let r = truth(&c);
            for t in params(&mut rng) {
                let j = c.ellipse.jet::<5>(t, Approach::Below);
                assert_eq!(j, c.ellipse.jet::<5>(t, Approach::Above));
                assert_eq!(j.point, c.ellipse.point(t));
                let want = r.derivs(t, 5);
                for i in 0..3 {
                    let p = j.point.to_array()[i];
                    assert!(near(p, want[0][i], scale(&c, 0, i), 6.0), "{t} {i} {p}");
                    for k in 0..5 {
                        let d = j.d[k].to_array()[i];
                        assert!(near(d, want[k + 1][i], scale(&c, k + 1, i), 6.0), "{t} {k}");
                    }
                }
                n += 1;
            }
        }
        assert!(n > 3000);
    }

    #[test]
    fn a_circle_is_the_ellipse_of_equal_radii() {
        let mut rng = Rng::new(12);
        for c in cases(2) {
            let r = Length::from_mm(c.a);
            let circle = Circle::new(c.frame, r, c.ellipse.sense()).unwrap();
            let e = Ellipse::new(c.frame, r, r, c.ellipse.sense()).unwrap();
            for t in params(&mut rng) {
                assert_eq!(
                    circle.jet::<3>(t, Approach::Below),
                    e.jet::<3>(t, Approach::Below)
                );
            }
            assert_eq!(circle.domain(), ParamDomain::TURN);
            assert_eq!(circle.radius(), r);
        }
    }

    #[test]
    fn reversed_runs_the_other_way() {
        let mut rng = Rng::new(13);
        let f = frame(&mut rng, 1.0);
        let r = Length::from_mm(2.0);
        let fwd = Circle::new(f, r, Sense::Forward).unwrap();
        let rev = Circle::new(f, r, Sense::Reversed).unwrap();
        for t in params(&mut rng) {
            let (p, q) = (rev.point(t), fwd.point(-t));
            assert!(p.distance(q) <= 1e-15, "{t}");
            // Counter-clockwise about z when forward: the tangent turns toward y at t = 0.
        }
        let d = fwd.jet::<1>(0.0, Approach::Above).d[0];
        assert!(d.dot(f.y().as_vec()) > 0.0);
        let d = rev.jet::<1>(0.0, Approach::Above).d[0];
        assert!(d.dot(f.y().as_vec()) < 0.0);
    }

    #[test]
    fn interval_evaluation_holds_the_truth() {
        let mut rng = Rng::new(14);
        for c in cases(3) {
            let r = truth(&c);
            for t in params(&mut rng) {
                let j = c.ellipse.jet_over::<Ivl, 3>(Ivl::from(t));
                let want = r.derivs(t, 3);
                for i in 0..3 {
                    assert!(holds(j.point.to_array()[i], want[0][i]), "{t}");
                    for k in 0..3 {
                        assert!(holds(j.d[k].to_array()[i], want[k + 1][i]), "{t} {k}");
                    }
                }
                // A wide angle interval, across critical points, holds every point over it.
                for w in [1e-6, 0.3, 2.0, 7.0] {
                    let ivl = Ivl::new(t, t + w);
                    let p = c.ellipse.point_over(ivl).to_array();
                    let span = Dd::new(ivl.hi) - Dd::new(t);
                    for s in 0..=16 {
                        let ts = Dd::new(t) + span * Dd::new(f64::from(s) / 16.0);
                        let want = r.derivs(ts, 0);
                        for i in 0..3 {
                            assert!(holds(p[i], want[0][i]), "{t} {w} {s}");
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn construction_refuses_sizes_the_pin_refused_or_built() {
        let f = Frame::WORLD;
        let mm = Length::from_mm;
        let one = mm(1.0);
        let name = |r: crate::Result<Circle>| r.unwrap_err().name();
        assert_eq!(
            name(Circle::new(f, mm(0.0), Sense::Forward)),
            "degenerate_radius"
        );
        assert_eq!(
            name(Circle::new(f, mm(1e-12), Sense::Forward)),
            "degenerate_radius"
        );
        assert_eq!(
            name(Circle::new(f, mm(-1.0), Sense::Forward)),
            "degenerate_radius"
        );
        assert!(Circle::new(f, mm(1e-12_f64.next_up()), Sense::Forward).is_ok());
        assert_eq!(
            Circle::new(f, mm(f64::NAN), Sense::Forward),
            Err(CurveError::NotFinite(Part::Radius))
        );
        assert_eq!(
            Circle::new(f, mm(f64::INFINITY), Sense::Forward),
            Err(CurveError::NotFinite(Part::Radius))
        );
        assert_eq!(
            Ellipse::new(f, one, mm(0.0), Sense::Forward),
            Err(CurveError::Degenerate(Degenerate::SemiAxis {
                axis: SemiAxis::Y,
                length: 0.0
            }))
        );
        assert_eq!(
            Ellipse::new(f, mm(f64::NAN), mm(0.0), Sense::Forward),
            Err(CurveError::NotFinite(Part::SemiAxis(SemiAxis::X)))
        );
        let f2 = Frame2::WORLD;
        assert!(Circle2::new(f2, mm(0.0), Sense::Forward).is_err());
        assert!(Ellipse2::new(f2, one, mm(f64::INFINITY), Sense::Forward).is_err());
        let e = Ellipse::new(f, mm(2.0), mm(3.0), Sense::Reversed).unwrap();
        assert_eq!(
            (e.semi_x(), e.semi_y(), e.sense()),
            (mm(2.0), mm(3.0), Sense::Reversed)
        );
        assert_eq!(e.frame(), &f);
        assert!(e.point(f64::NAN).x.is_nan());
        assert!(e.point(f64::INFINITY).x.is_nan());
    }

    fn want_x(r: &analytic::Ellipse, t: f64) -> Dd {
        r.derivs(t, 0)[0][0]
    }

    #[test]
    fn the_plane_conics_match_the_truth() {
        let mut rng = Rng::new(15);
        for i in 0..60 {
            let o = Point2::new(rng.next_signed_unit(), rng.next_signed_unit());
            let x = Vec2::new(rng.next_signed_unit(), rng.next_signed_unit());
            let Some(f2) = Frame2::new(o, x) else {
                continue;
            };
            let lift = |v: Vec2| [v.x, v.y, 0.0];
            let truth_frame = analytic::Frame {
                origin: [o.x, o.y, 0.0],
                x: lift(f2.x().as_vec()),
                y: lift(f2.y().as_vec()),
                z: [0.0, 0.0, 1.0],
            };
            let sense = if i % 2 == 0 {
                Sense::Forward
            } else {
                Sense::Reversed
            };
            let (a, b) = (Length::from_mm(0.5 + rng.next_f64()), Length::from_mm(0.25));
            let e2 = Ellipse2::new(f2, a, b, sense).unwrap();
            let c2 = Circle2::new(f2, a, sense).unwrap();
            let (sx, sy) = (a.mm(), b.mm() * sense.sign());
            let cases = [
                (
                    analytic::Ellipse {
                        frame: truth_frame,
                        semi_x: sx,
                        semi_y: sy,
                    },
                    sx,
                    sy,
                ),
                (
                    analytic::Ellipse {
                        frame: truth_frame,
                        semi_x: sx,
                        semi_y: sx * sense.sign(),
                    },
                    sx,
                    sx,
                ),
            ];
            for t in params(&mut rng) {
                let jets = [
                    e2.jet::<4>(t, Approach::Below),
                    c2.jet::<4>(t, Approach::Below),
                ];
                for (j, (r, sa, sb)) in jets.iter().zip(&cases) {
                    let want = r.derivs(t, 4);
                    let scale = |k: usize, i: usize| {
                        let oi = if k == 0 { [o.x, o.y][i].abs() } else { 0.0 };
                        oi + sa.abs() + sb.abs()
                    };
                    let p = j.point.to_array();
                    for i in 0..2 {
                        assert!(near(p[i], want[0][i], scale(0, i), 6.0), "{t}");
                        for k in 0..4 {
                            assert!(near(j.d[k].to_array()[i], want[k + 1][i], scale(1, i), 6.0));
                        }
                    }
                }
                let p = e2.point_over(Ivl::from(t));
                assert!(holds(p.x, want_x(&cases[0].0, t)));
                assert_eq!(e2.point(t), jets[0].point);
                assert_eq!(c2.point(t), jets[1].point);
            }
            assert_eq!((c2.radius(), c2.sense(), c2.frame()), (a, sense, &f2));
            assert_eq!(
                (e2.semi_x(), e2.semi_y(), e2.domain()),
                (a, b, ParamDomain::TURN)
            );
        }
    }
}
