// Written for solidcorex. Apache-2.0.
//! Edits by value (04, 11-27): `restrict`, `reversed` and `transformed` on each kind and on
//! [`Surface`], with the [`UvMap`] from the original's parameters to the edit's (research 63
//! §4.5, SU7). The surface version of `scx_curve`'s edits: the same rules, a reversal that
//! negates the parameter, a refusal where there is no exact answer, and the exact image
//! under an affine map with its parameter map.
//!
//! | solidcore at the pin | here |
//! |---|---|
//! | `Surface::reversed(Direction)` on the NURB: the knots reflected about `U[0] + U[m]` | `reversed(axis)`: `S'(-u, v) = S(u, v)` (or in `v`) for every kind but the sphere's latitude, which runs `1 - v`; exact for the analytic kinds |
//! | `Transform` of an analytic kind's NURB (any affine map; the kind is lost) | `transformed`: a plane under any affine map, a surface of revolution under a similarity, with the [`UvMap`]; any other map of a surface of revolution is [`SurfaceError::NotSimilar`] for now: its NURBS image needs an extent, and the signature for that is open (63 §4.9); a caller can write `to_nurbs(over)?.transformed(a)` |
//! | `Trim` of a NURB | [`Surface::restrict`]: a NURBS surface split at each end inside its domain; an analytic kind carries no extent, so it is itself |

use std::sync::Arc;

use scx_curve::arcs::Arcs;
use scx_curve::{AngleAxis, AngleLine2, Curve2, Line2};
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::math::{Affine, square_and_even, square_range};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::Vec3;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

use crate::{Cone, Cylinder, Plane, Result, Sphere, Surface, SurfaceError, Torus};

/// How an edited surface's parameters relate to the original's: the point at `uv` on the
/// original is at [`UvMap::apply`]`(uv)` on the edit, an affine map of the parameters.
///
/// It is the identity for a restriction and for a NURBS surface's transform; a reversal's
/// negates one parameter (the sphere's latitude maps to `1 - v`); a transform's scales
/// the directions measured in lengths (the plane's two, the cylinder's arc length and
/// height, the cone's height) by the map's scale, and for a plane under a map that is not a
/// similarity it is triangular (the image's frame takes the image of the x axis). A face's
/// pcurves move with it.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct UvMap {
    /// Rows: `u' = m[0][0] u + m[0][1] v + c[0]`, `v' = m[1][0] u + m[1][1] v + c[1]`.
    m: [[f64; 2]; 2],
    c: [f64; 2],
}

impl Default for UvMap {
    fn default() -> Self {
        Self::IDENTITY
    }
}

impl UvMap {
    /// No change.
    pub const IDENTITY: Self = Self::scaling(1.0, 1.0);

    /// `(su u, sv v)`.
    pub(crate) const fn scaling(su: f64, sv: f64) -> Self {
        Self {
            m: [[su, 0.0], [0.0, sv]],
            c: [0.0, 0.0],
        }
    }

    /// `(u + du, v + dv)`: the parameters moved, as re-placing a cone's frame along its axis
    /// moves `v` (`scx-offset`'s cone face).
    #[must_use]
    pub const fn shifting(du: f64, dv: f64) -> Self {
        Self {
            m: [[1.0, 0.0], [0.0, 1.0]],
            c: [du, dv],
        }
    }

    /// The parameter of `axis` negated.
    pub(crate) const fn negating(axis: ParamAxis) -> Self {
        match axis {
            ParamAxis::U => Self::scaling(-1.0, 1.0),
            ParamAxis::V => Self::scaling(1.0, -1.0),
        }
    }

    /// The linear part, by rows.
    #[must_use]
    pub const fn matrix(&self) -> [[f64; 2]; 2] {
        self.m
    }

    /// The constant part.
    #[must_use]
    pub const fn offset(&self) -> [f64; 2] {
        self.c
    }

    /// The edit's parameters of the point at `uv` on the original. A negation or a
    /// diagonal scale rounds at most once per coordinate (a negation not at all).
    #[must_use]
    pub fn apply(&self, uv: Point2) -> Point2 {
        let [[a, b], [c, d]] = self.m;
        let [e, f] = self.c;
        let row = |p: f64, q: f64, k: f64| {
            // Skip the zero terms, so a diagonal map is exact where its scale is and an
            // infinite parameter stays infinite rather than NaN.
            let mut s = 0.0;
            let mut any = false;
            for (w, x) in [(p, uv.x), (q, uv.y)] {
                if w != 0.0 {
                    s = if any { s + w * x } else { w * x };
                    any = true;
                }
            }
            if k == 0.0 { s } else { s + k }
        };
        Point2::new(row(a, b, e), row(c, d, f))
    }

    /// The image of the pcurve `curve` under this map, where it keeps its kind and parameter: any
    /// pcurve under the identity, a line under any map, and an angle line under a scaling of its
    /// height alone or of its angle with the angle's period (a cylinder's `u`), as `scx_brep`'s
    /// transform maps them. `None` for any other.
    #[must_use]
    pub fn carried(&self, curve: &Curve2) -> Option<Curve2> {
        if *self == UvMap::IDENTITY {
            return Some(curve.clone());
        }
        let [[p, q], [r, s]] = self.m;
        match curve {
            Curve2::Line(l) => {
                let d = l.direction();
                Line2::new(
                    self.apply(l.origin()),
                    Vec2::new(p * d.x + q * d.y, r * d.x + s * d.y),
                )
                .ok()
                .map(Curve2::Line)
            }
            Curve2::AngleLine(l) if q == 0.0 && r == 0.0 && self.c == [0.0, 0.0] => {
                let (scale, other) = match l.axis() {
                    AngleAxis::U => (p, s),
                    AngleAxis::V => (s, p),
                };
                let arcs = l.arcs();
                let arcs = if scale == 1.0 {
                    arcs
                } else if arcs.is_turn() {
                    Arcs::try_turn(scale * arcs.length()).ok()?
                } else {
                    return None;
                };
                AngleLine2::new(
                    arcs,
                    l.axis(),
                    l.start(),
                    l.sense(),
                    other * l.other(),
                    other * l.rate(),
                )
                .ok()
                .map(Curve2::AngleLine)
            }
            _ => None,
        }
    }
}

// ---------------------------------------------------------------- similarity

/// The roundings within which a map is taken as a similarity, as `scx_curve`'s conics
/// take it (16 roundings; research 63 §3.9).
const SIMILAR: f64 = 16.0 * f64::EPSILON;

/// Whether the vectors are pairwise square and of one length, to [`SIMILAR`].
pub(crate) fn similar(vs: &[Vec3]) -> bool {
    square_and_even(vs)
}

/// How much `a` stretches the unit vector `v`: `|A v| / |v|`, so a stored axis a rounding
/// off unit length still gives an exact stretch under an exact map (a power-of-two scale, a
/// mirror, a quarter turn about a world axis: the lengths are summed in any order), at any size
/// ([`square_range`]).
fn stretch(image: Vec3, v: Vec3) -> f64 {
    let by = square_range(&[image]);
    (image * by).length_any_order() / v.length_any_order() / by
}

/// The scale of the similarity `a` from the stretches of its axes: their mean, or 1 for a map
/// that keeps sizes ([`Affine::keeps_sizes`]). A turn's rounded sines stretch an axis by a
/// rounding or two, and a radius scaled by that would no longer be the source's (PF7245).
pub(crate) fn scale_of(a: &Affine, stretches: &[f64]) -> f64 {
    if a.keeps_sizes() {
        1.0
    } else {
        stretches.iter().sum::<f64>() / stretches.len() as f64
    }
}

/// How much the map `a` scales every length: `None` where it is not finite or not a
/// similarity.
pub(crate) fn length_scale(a: &Affine) -> Option<f64> {
    let axes = [Vec3::X, Vec3::Y, Vec3::Z].map(|v| a.apply_vec(v));
    if !a.is_finite() || !similar(&axes) {
        return None;
    }
    let k = shared_scale(a);
    (k.is_finite() && k > 0.0).then_some(k)
}

/// The one scale of a map already taken as a similarity, in the world's axes or in a surface's
/// own: the scale it states ([`stated_scale`]), else the mean stretch of the world's axes. It is
/// read from the map alone, so every surface it moves is scaled by the same number and equal
/// radii stay equal to the bit.
///
/// The mean over a surface's own axes is the same but for rounding: the squares of a map's
/// stretches add up to one sum over any three square directions (its Frobenius norm, squared),
/// so two such means differ by no more than the square of the misfit [`similar`] allows, far
/// below a rounding.
fn shared_scale(a: &Affine) -> f64 {
    let axes = [Vec3::X, Vec3::Y, Vec3::Z].map(|v| a.apply_vec(v));
    stated_scale(&axes).unwrap_or_else(|| {
        // the lengths are roots of squares, taken where those fit; no map out of that range keeps sizes
        let by = square_range(&axes);
        scale_of(a, &axes.map(|v| (v * by).length_any_order())) / by
    })
}

/// The scale a map states: the one length its axes' `images` have along the axes, signed or
/// not, nothing rounded in it (the mean of three lengths alike may be a rounding off each).
/// `None` for any other map.
fn stated_scale(images: &[Vec3; 3]) -> Option<f64> {
    let along = |v: &Vec3| {
        let mut parts = [v.x, v.y, v.z].into_iter().filter(|&c| c != 0.0);
        parts
            .next()
            .filter(|_| parts.next().is_none())
            .map(f64::abs)
    };
    let [a, b, c] = images.each_ref().map(along);
    a.filter(|_| a == b && b == c)
}

/// How far [`length_scale`] may stand from how much the map takes any one length by, relative:
/// the squared lengths of the axes' images agree to [`SIMILAR`] of their sum and their products
/// are within it, so the squares of the map's stretches lie within six of it either way, the
/// stretches within three, and the mean's own roundings add less than one more.
const SCALE_ROUNDINGS: f64 = 4.0 * SIMILAR;

/// The least and the greatest [`length_scale`] may be: the scale itself, twice, where the map
/// states it or keeps sizes ([`Affine::keeps_sizes`]).
pub(crate) fn length_scale_bounds(a: &Affine) -> Option<[f64; 2]> {
    let k = length_scale(a)?;
    let axes = [Vec3::X, Vec3::Y, Vec3::Z].map(|v| a.apply_vec(v));
    if a.keeps_sizes() || stated_scale(&axes).is_some() {
        return Some([k, k]);
    }
    Some([1.0 - SCALE_ROUNDINGS, 1.0 + SCALE_ROUNDINGS].map(|s| k * s))
}

/// The image frame, its sense and scale under a similarity: the frame through
/// [`Frame::transformed`], the scale the map's own ([`shared_scale`]), whatever the frame.
fn similarity(frame: &Frame, a: &Affine) -> Result<(Frame, Sense, f64)> {
    if !a.is_finite() {
        return Err(SurfaceError::MapNotFinite);
    }
    let units = [frame.x().as_vec(), frame.y().as_vec(), frame.z().as_vec()];
    let axes = units.map(|v| a.apply_vec(v));
    if !a.apply(frame.origin()).is_finite() || axes.iter().any(|v| !v.is_finite()) {
        return Err(SurfaceError::MapNotFinite);
    }
    let (image, sense) = frame.transformed(a).ok_or(SurfaceError::MapFlattens)?;
    if !similar(&axes) {
        return Err(SurfaceError::NotSimilar);
    }
    let k = shared_scale(a);
    if !k.is_finite() {
        return Err(SurfaceError::MapNotFinite);
    }
    Ok((image, sense, k))
}

/// `sense` composed with the map's.
fn compose(sense: Sense, map: Sense) -> Sense {
    match map {
        Sense::Forward => sense,
        Sense::Reversed => sense.reversed(),
    }
}

fn length(mm: f64) -> Length {
    Length::from_mm(mm)
}

// ---------------------------------------------------------------- the kinds

impl Plane {
    /// The same plane run the other way along `axis`, `S'(-u, v) = S(u, v)` (or in `v`):
    /// the frame turned half a turn about its other axis, so the normal flips. Exact: `S'`
    /// at the negated parameter has `S`'s bits.
    #[must_use]
    pub fn reversed(&self, axis: ParamAxis) -> (Self, UvMap) {
        let frame = match axis {
            ParamAxis::U => self.frame().half_turn_about_y(),
            ParamAxis::V => self.frame().half_turn_about_x(),
        };
        (Self::new(frame), UvMap::negating(axis))
    }

    /// The image under any affine map `a`, and its [`UvMap`]: the plane through the image
    /// of the origin, on the frame whose x is the direction of the image `A x` of the frame's x
    /// and whose z is the direction of `A x × A y` ([`Frame::transformed`], which takes `± A z`
    /// scaled back where that is square to the image plane, so an exact map and its inverse
    /// give the plane back to the bit). Then `A y = (A y · x') x' + (A y · y') y'`, so the map
    /// is triangular, `u' = sx u + (A y · x') v`, `v' = (A y · y') v`, with `sx = |A x| / |x|`
    /// the stretch of x. Where `A x` and `A y` are square and of one length to 16 roundings (a
    /// similarity on the plane) it is the scale by the mean stretch of x and y in both
    /// directions.
    ///
    /// # Errors
    ///
    /// [`SurfaceError::MapNotFinite`] for a map or an image that is not finite,
    /// [`SurfaceError::MapFlattens`] where `A x` and `A y` are parallel.
    pub fn transformed(&self, a: &Affine) -> Result<(Self, UvMap)> {
        let f = self.frame();
        if !a.is_finite() {
            return Err(SurfaceError::MapNotFinite);
        }
        let origin = a.apply(f.origin());
        let ax = a.apply_vec(f.x().as_vec());
        let ay = a.apply_vec(f.y().as_vec());
        if !origin.is_finite() || !ax.is_finite() || !ay.is_finite() {
            return Err(SurfaceError::MapNotFinite);
        }
        // Through `Frame::transformed` where it has a frame (exact under an exact map, SU7's
        // open question in 63 §6.12); a map that takes z into the plane still has an image.
        let frame = match f.transformed(a) {
            Some((frame, _)) => frame,
            None => Frame::new(origin, ax.cross(ay), ax).ok_or(SurfaceError::MapFlattens)?,
        };
        let (sx, sy) = (stretch(ax, f.x().as_vec()), stretch(ay, f.y().as_vec()));
        let map = if similar(&[ax, ay]) {
            let k = scale_of(a, &[sx, sy]);
            UvMap::scaling(k, k)
        } else {
            // `x'` is `A x / sx`, so `u'` gains `sx u`.
            UvMap {
                m: [
                    [sx, ay.dot(frame.x().as_vec())],
                    [0.0, ay.dot(frame.y().as_vec())],
                ],
                c: [0.0, 0.0],
            }
        };
        let [[p, q], [_, s]] = map.m;
        if !(p.is_finite() && q.is_finite() && s.is_finite()) {
            return Err(SurfaceError::MapNotFinite);
        }
        Ok((Self::new(frame), map))
    }
}

/// A turn direction's reversal for a surface of revolution: the frame turned half a turn
/// about its x axis (y and z negated) and the sense reversed, so `Z` (the frame's z times
/// the sense) is kept and `D(-u) = cos phi X + sin phi Y` on the new frame is the old
/// `D(u)` to the bit (the quarter arcs' sine is odd and cosine even, 63 D13).
fn turned(frame: &Frame, sense: Sense) -> (Frame, Sense) {
    (frame.half_turn_about_x(), sense.reversed())
}

impl Cylinder {
    /// The same cylinder run the other way along `axis`, `S'(-u, v) = S(u, v)` (or in `v`):
    /// along u the frame turned half a turn about its x axis with the sense reversed (the
    /// axis kept), along v the sense reversed. Exact: `S'` at the negated parameter has `S`'s
    /// bits.
    #[must_use]
    pub fn reversed(&self, axis: ParamAxis) -> (Self, UvMap) {
        let (frame, sense) = match axis {
            ParamAxis::U => turned(self.frame(), self.sense()),
            ParamAxis::V => (*self.frame(), self.sense().reversed()),
        };
        (self.placed(frame, sense), UvMap::negating(axis))
    }

    /// The image under a similarity `a`, and its [`UvMap`]: the cylinder on the image frame
    /// ([`Frame::transformed`], the sense times the map's) with the radius scaled by the
    /// map's scale `k`; `u` (arc length) and `v` (height) are scaled by `k`.
    ///
    /// # Errors
    ///
    /// [`SurfaceError::NotSimilar`] for a map that is not a similarity to 16 roundings,
    /// [`SurfaceError::MapNotFinite`], [`SurfaceError::MapFlattens`], and the radius's
    /// cause where the scaled radius overflows.
    pub fn transformed(&self, a: &Affine) -> Result<(Self, UvMap)> {
        let (frame, sense, k) = similarity(self.frame(), a)?;
        let c = Self::new(
            frame,
            length(k * self.radius().mm()),
            compose(self.sense(), sense),
        )?;
        Ok((c, UvMap::scaling(k, k)))
    }
}

impl Cone {
    /// The same cone run the other way along `axis`, `S'(-u, v) = S(u, v)` (or in `v`):
    /// along u as [`Cylinder::reversed`], along v the sense and the half-angle negated, so
    /// the radius `r + k v` at `-v` is the radius at `v` and the apex moves to `-v` with it.
    /// Exact.
    #[must_use]
    pub fn reversed(&self, axis: ParamAxis) -> (Self, UvMap) {
        let cone = match axis {
            ParamAxis::U => {
                let (frame, sense) = turned(self.frame(), self.sense());
                self.placed(frame, sense)
            }
            ParamAxis::V => self.axis_reversed(),
        };
        (cone, UvMap::negating(axis))
    }

    /// The image under a similarity `a`, and its [`UvMap`]: the cone on the image frame
    /// with the radius scaled by the map's scale `k` and the half-angle kept; `v` (height)
    /// is scaled by `k`, `u` (a turn over `[0, 1]`) kept.
    ///
    /// # Errors
    ///
    /// As [`Cylinder::transformed`].
    pub fn transformed(&self, a: &Affine) -> Result<(Self, UvMap)> {
        let (frame, sense, k) = similarity(self.frame(), a)?;
        let r = length(k * self.radius().mm());
        let c = Self::new(frame, r, self.half_angle(), compose(self.sense(), sense))?;
        Ok((c, UvMap::scaling(1.0, k)))
    }
}

impl Sphere {
    /// The same sphere run the other way along `axis`. Along u, `S'(-u, v) = S(u, v)` as
    /// [`Cylinder::reversed`], exact. Along v the latitude's domain is `[0, 1]` from the
    /// south pole (63 D13), and `-v` would leave it: the sense is reversed (the poles swap)
    /// and `S'(u, 1 - v) = S(u, v)`, a reflection about the domain's middle, which rounds
    /// `1 - v` once.
    #[must_use]
    pub fn reversed(&self, axis: ParamAxis) -> (Self, UvMap) {
        match axis {
            ParamAxis::U => {
                let (frame, sense) = turned(self.frame(), self.sense());
                (self.placed(frame, sense), UvMap::negating(axis))
            }
            ParamAxis::V => (
                self.placed(*self.frame(), self.sense().reversed()),
                UvMap {
                    m: [[1.0, 0.0], [0.0, -1.0]],
                    c: [0.0, 1.0],
                },
            ),
        }
    }

    /// The image under a similarity `a`, and its [`UvMap`] (the identity: both directions
    /// are angles over `[0, 1]`): the sphere on the image frame, the radius scaled.
    ///
    /// # Errors
    ///
    /// As [`Cylinder::transformed`].
    pub fn transformed(&self, a: &Affine) -> Result<(Self, UvMap)> {
        let (frame, sense, k) = similarity(self.frame(), a)?;
        let s = Self::new(
            frame,
            length(k * self.radius().mm()),
            compose(self.sense(), sense),
        )?;
        Ok((s, UvMap::IDENTITY))
    }
}

impl Torus {
    /// The same torus run the other way along `axis`, `S'(-u, v) = S(u, v)` (or in `v`):
    /// along u as [`Cylinder::reversed`], along v the sense reversed (the tube's sine is
    /// odd). Exact.
    #[must_use]
    pub fn reversed(&self, axis: ParamAxis) -> (Self, UvMap) {
        let (frame, sense) = match axis {
            ParamAxis::U => turned(self.frame(), self.sense()),
            ParamAxis::V => (*self.frame(), self.sense().reversed()),
        };
        (self.placed(frame, sense), UvMap::negating(axis))
    }

    /// The image under a similarity `a`, and its [`UvMap`] (the identity): the torus on
    /// the image frame, both radii scaled.
    ///
    /// # Errors
    ///
    /// As [`Cylinder::transformed`].
    pub fn transformed(&self, a: &Affine) -> Result<(Self, UvMap)> {
        let (frame, sense, k) = similarity(self.frame(), a)?;
        let sense = compose(self.sense(), sense);
        // A horn torus stays a horn torus: equal radii scale to equal radii.
        let t = if self.pole().is_some() {
            Self::horn(frame, length(k * self.major().mm()), sense)?
        } else {
            Self::new(
                frame,
                length(k * self.major().mm()),
                length(k * self.minor().mm()),
                sense,
            )?
        };
        Ok((t, UvMap::IDENTITY))
    }
}

// ---------------------------------------------------------------- the enum

/// Checks `e` along `axis` against a direction of the domain: inside its ends (a periodic
/// or endless direction has none), and not a single value.
fn check_interval(axis: ParamAxis, e: Extent1d, d: ParamDomain) -> Result<()> {
    let (min, max) = (e.min(), e.max());
    if min == max {
        return Err(SurfaceError::EmptyExtent { axis, at: min });
    }
    let inside = match d {
        ParamDomain::Bounded(b) => b.min() <= min && max <= b.max(),
        ParamDomain::AtLeast { from, .. } => from <= min,
        ParamDomain::AtMost { to, .. } => max <= to,
        _ => true,
    };
    if inside {
        Ok(())
    } else {
        Err(SurfaceError::OutsideDomain { axis, min, max })
    }
}

/// The NURBS surface over `e`, already checked inside its domain: SU3's restriction
/// (split at each end inside the domain), the same `Arc` where `e` is the domain.
fn restrict_nurbs(n: &Arc<NurbsSurface<3>>, e: Extent2d) -> Result<Arc<NurbsSurface<3>>> {
    if e.are_same(&n.domain()) {
        return Ok(Arc::clone(n));
    }
    crate::to_nurbs::restrict(n, &e).map(Arc::new)
}

impl Surface {
    /// The surface over `e`, on the same parameters.
    ///
    /// An analytic kind carries no extent (a face holds its loops), so it comes back
    /// unchanged; a NURBS surface is split at each end of `e` inside its domain (`e` equal to
    /// the domain gives the same `Arc`). Either way `e` is checked first, against the kind's
    /// domain where it ends: refused, not clamped.
    ///
    /// # Errors
    ///
    /// [`SurfaceError::EmptyExtent`] for an `e` that is a single value in a direction,
    /// [`SurfaceError::OutsideDomain`] for one that reaches past an end of the domain (a
    /// sphere's pole, a cone's apex, a NURBS surface's knots), and the split's own cause
    /// ([`SurfaceError::Nurbs`]).
    pub fn restrict(&self, e: Extent2d) -> Result<Self> {
        let d = self.domain();
        check_interval(ParamAxis::U, e.x_interval(), d.u)?;
        check_interval(ParamAxis::V, e.y_interval(), d.v)?;
        Ok(match self {
            Self::Nurbs(n) => Self::Nurbs(restrict_nurbs(n, e)?),
            _ => self.clone(),
        })
    }

    /// The same surface run the other way along `axis`, and the [`UvMap`] from the
    /// original's parameters to the result's: the negation of that parameter
    /// (`S'(-u, v) = S(u, v)`) for every kind, as `scx_curve`'s `Curve::reversed` is
    /// `C(-t)`, except the sphere's latitude, which maps to `1 - v`
    /// ([`Sphere::reversed`]). The normal flips. Total; an analytic kind is exact (the
    /// sphere's latitude to one rounding of `1 - v`), and a NURBS surface's knots are
    /// negated exactly ([`NurbsSurface::reversed`]).
    #[must_use]
    pub fn reversed(&self, axis: ParamAxis) -> (Self, UvMap) {
        match self {
            Self::Plane(k) => wrap(k.reversed(axis)),
            Self::Cylinder(k) => wrap(k.reversed(axis)),
            Self::Cone(k) => wrap(k.reversed(axis)),
            Self::Sphere(k) => wrap(k.reversed(axis)),
            Self::Torus(k) => wrap(k.reversed(axis)),
            Self::Nurbs(n) => (
                Self::Nurbs(Arc::new(n.reversed(axis))),
                UvMap::negating(axis),
            ),
            Self::Procedural(p) => wrap(p.reversed(axis)),
        }
    }

    /// The image under `a`, and the [`UvMap`] from the original's parameters to the
    /// image's: with `(s, m)` the result, `s.point(m.apply(uv))` is `a(self.point(uv))` up
    /// to rounding.
    ///
    /// A plane maps to a plane under any affine map ([`Plane::transformed`]); a cylinder,
    /// cone, sphere or torus to the same kind under a similarity; a NURBS surface to a NURBS
    /// surface, its control points mapped ([`NurbsSurface::transformed`]), with the
    /// identity map; a procedural extrusion under any affine map and a revolution under a
    /// similarity, its definition mapped and its net built again
    /// ([`Procedural::transformed`](crate::Procedural::transformed)). These are exact images.
    ///
    /// # Errors
    ///
    /// [`SurfaceError::NotSimilar`] (`Unsupported`) for a surface of revolution under a map
    /// that is not a similarity: its exact image is a NURBS surface over an extent the kind
    /// does not carry (for now `self.to_nurbs(over)?` and then the NURBS surface's own
    /// transform; 63 §4.9). [`SurfaceError::MapNotFinite`],
    /// [`SurfaceError::MapFlattens`], an image size's cause, and a NURBS surface's own cause
    /// ([`SurfaceError::Nurbs`]).
    pub fn transformed(&self, a: &Affine) -> Result<(Self, UvMap)> {
        match self {
            Self::Plane(k) => k.transformed(a).map(wrap),
            Self::Cylinder(k) => k.transformed(a).map(wrap),
            Self::Cone(k) => k.transformed(a).map(wrap),
            Self::Sphere(k) => k.transformed(a).map(wrap),
            Self::Torus(k) => k.transformed(a).map(wrap),
            Self::Nurbs(n) => Ok((n.transformed(a)?.into(), UvMap::IDENTITY)),
            Self::Procedural(p) => p.transformed(a).map(wrap),
        }
    }
}

fn wrap<K: Into<Surface>>((k, m): (K, UvMap)) -> (Surface, UvMap) {
    (k.into(), m)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::surface::tests::{analytic, nurbs};
    use scx_num::domain::Clamp;
    use scx_num::error::ErrorKind;
    use scx_num::fmath;
    use scx_num::hash::Rng;
    use scx_num::vector3d::Point3;
    use scx_nurbs::Approach;

    const AXES: [ParamAxis; 2] = [ParamAxis::U, ParamAxis::V];
    const ABOVE: [Approach; 2] = [Approach::Above, Approach::Above];

    /// Random parameters inside the working range of each direction (none on a break).
    fn params(rng: &mut Rng, s: &Surface) -> Vec<Point2> {
        let w = s.domain().working(Clamp::Sample, Clamp::Sample);
        (0..24)
            .map(|_| {
                let (u, v) = (rng.next_f64(), rng.next_f64());
                Point2::new(
                    w.x_min() + u * (w.x_max() - w.x_min()),
                    w.y_min() + v * (w.y_max() - w.y_min()),
                )
            })
            .collect()
    }

    fn bits(p: Point3) -> [u64; 3] {
        [p.x.to_bits(), p.y.to_bits(), p.z.to_bits()]
    }

    /// The size a point's rounding is measured against.
    fn scale(p: Point3) -> f64 {
        p.x.abs().max(p.y.abs()).max(p.z.abs()).max(1.0)
    }

    fn near(a: Point3, b: Point3, tol: f64) -> bool {
        (a - b).length() <= tol * scale(b)
    }

    fn surfaces() -> Vec<Surface> {
        let mut rng = Rng::new(0x5e7_0001);
        let mut out = analytic(&mut rng);
        out.extend(nurbs(&mut rng));
        out
    }

    #[test]
    fn reversal_negates_the_parameter_bit_for_bit() {
        let mut rng = Rng::new(0x5e7_0002);
        let mut checked = 0;
        for s in surfaces() {
            for axis in AXES {
                let (r, m) = s.reversed(axis);
                let sphere_v = matches!(s, Surface::Sphere(_)) && axis == ParamAxis::V;
                if sphere_v {
                    assert_eq!(m.matrix(), [[1.0, 0.0], [0.0, -1.0]]);
                    assert_eq!(m.offset(), [0.0, 1.0]);
                } else {
                    assert_eq!(m, UvMap::negating(axis), "{s:?}");
                }
                assert_eq!(r.reversed(axis).0, s, "reversed twice");
                for uv in params(&mut rng, &s) {
                    let back = m.apply(uv);
                    let (got, want) = (r.point(back), s.point(uv));
                    if matches!(s, Surface::Nurbs(_)) {
                        // The basis sums run in the other order.
                        assert!(near(got, want, 1e-12), "{s:?} at {uv:?}");
                    } else if sphere_v {
                        assert!(near(got, want, 8.0 * f64::EPSILON), "{s:?} at {uv:?}");
                    } else {
                        assert_eq!(bits(got), bits(want), "{s:?} along {axis} at {uv:?}");
                    }
                    let side = match axis {
                        ParamAxis::U => [Approach::Below, Approach::Above],
                        ParamAxis::V => [Approach::Above, Approach::Below],
                    };
                    let (nr, ns) = (r.normal(back, side), s.normal(uv, ABOVE));
                    if let (Some(nr), Some(ns)) = (nr, ns) {
                        assert!((*nr + *ns).length() <= 1e-9, "{s:?} normal at {uv:?}");
                    }
                    checked += 1;
                }
            }
        }
        assert!(checked > 10_000, "{checked}");
    }

    /// At an arc's end the reversed surface's jet from one side is the original's from the
    /// other, the odd derivatives along the axis negated.
    #[test]
    fn reversal_swaps_the_side_at_a_break() {
        for s in surfaces()
            .into_iter()
            .filter(|s| !matches!(s, Surface::Nurbs(_)))
        {
            for axis in [ParamAxis::U] {
                let (r, m) = s.reversed(axis);
                let uv = Point2::new(0.25, 0.375);
                let uv = match s {
                    Surface::Cylinder(c) => {
                        Point2::new(0.25 * core::f64::consts::TAU * c.radius().mm(), 0.375)
                    }
                    _ => uv,
                };
                let got = r.jet::<2>(m.apply(uv), [Approach::Above, Approach::Above]);
                let want = s.jet::<2>(uv, [Approach::Below, Approach::Above]);
                let tol = 1e-12 * scale(s.point(uv));
                for (i, j, sign) in [
                    (0, 0, 1.0),
                    (1, 0, -1.0),
                    (0, 1, 1.0),
                    (2, 0, 1.0),
                    (1, 1, -1.0),
                ] {
                    let (g, w) = (got.get(i, j).unwrap(), want.get(i, j).unwrap());
                    assert!(
                        (g - w * sign).length() <= tol * 8.0,
                        "{s:?} d{i}{j}: {g:?} {w:?}"
                    );
                }
            }
        }
    }

    #[test]
    fn reversed_cone_keeps_its_slope_to_the_bit() {
        for s in surfaces() {
            if let Surface::Cone(c) = s {
                let (r, _) = c.reversed(ParamAxis::V);
                assert_eq!(r.half_angle(), -c.half_angle());
                assert_eq!(r.radius(), c.radius());
                assert_eq!(r.pole().v, -c.pole().v);
            }
        }
    }

    /// Rotations, uniform scales, mirrors and their products.
    fn similarities(rng: &mut Rng) -> Vec<Affine> {
        let mut out = Vec::new();
        for i in 0..12 {
            let p = Point3::new(rng.next_signed_unit(), rng.next_signed_unit(), 3.0);
            let axis = Vec3::new(rng.next_signed_unit(), rng.next_signed_unit(), 0.5);
            let rot = Affine::rotation(p, axis, 6.0 * rng.next_signed_unit()).unwrap();
            let k = [1.0, 0.5, 7.25, 1e-3][i % 4];
            let scale = Affine::uniform_scaling(Point3::new(1.0, -2.0, 0.5), k).unwrap();
            let mirror = Affine::reflection(p, Vec3::new(0.3, -1.0, 0.2)).unwrap();
            out.push(rot);
            out.push(scale * rot);
            out.push(mirror * scale * rot);
        }
        out
    }

    fn shear() -> Affine {
        Affine::from_axes(
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.7, 2.0, 0.0),
            Vec3::new(0.1, -0.3, 0.5),
            Point3::new(1.0, 2.0, 3.0),
        )
    }

    #[test]
    fn one_similarity_keeps_equal_radii_in_different_frames() {
        let (s, c) = fmath::sin_cos(-0.74);
        let x = Vec3::new(c, s, 0.);
        let y = Vec3::new(-s, c, 0.) * 0.8 + Vec3::Z * 0.6;
        let z = x.cross(y);
        let axes = [Vec3::X, Vec3::Y, Vec3::Z];
        for factor in [0.25, 4., 7.3] {
            let map = Affine::from_axes(x * factor, y * factor, z * factor, Point3::ORIGIN);
            let mut radius = None;
            for axis in axes {
                for hint in [
                    Vec3::X,
                    Vec3::Y,
                    Vec3::Z,
                    Vec3::X + Vec3::Z,
                    Vec3::Y + Vec3::Z,
                    Vec3::X - Vec3::Z,
                    Vec3::Y - Vec3::Z,
                ] {
                    let Some(frame) = Frame::new(Point3::ORIGIN, axis, hint) else {
                        continue;
                    };
                    let cylinder =
                        Cylinder::new(frame, Length::from_mm(2.), Sense::Forward).unwrap();
                    let (placed, _) = cylinder.transformed(&map).unwrap();
                    let size = placed.radius().mm();
                    assert!((size - 2. * factor).abs() < 1e-13);
                    assert_eq!(*radius.get_or_insert(size), size);
                }
            }
        }
    }

    /// A map just outside a similarity in the world's axes and inside in others (its stretches
    /// along x and y differ by 24 roundings, so along their diagonals they are alike): the
    /// surfaces that take it take one scale too, and it is their own axes' mean stretch.
    #[test]
    fn a_similarity_in_a_surfaces_own_axes_only_keeps_equal_radii() {
        let (x, y) = (Vec3::X, Vec3::Y);
        let frames: Vec<Frame> = [
            (Vec3::Z, x + y),
            (Vec3::Z, x - y),
            (Vec3::Z, y - x),
            (-Vec3::Z, x + y),
            (x + y, Vec3::Z),
            (x - y, Vec3::Z),
            (x + y, x - y),
            (y - x, x + y),
        ]
        .into_iter()
        .map(|(z, x)| Frame::new(Point3::ORIGIN, z, x).unwrap())
        .collect();
        let half = 12.0 * f64::EPSILON;
        let turn = Affine::rotation(Point3::ORIGIN, Vec3::new(0.3, -0.5, 0.8), 0.74).unwrap();
        let mirror = Affine::reflection(Point3::ORIGIN, Vec3::new(0.2, 0.9, -0.4)).unwrap();
        for factor in [1e-3, 0.3, 1.0, 7.3, 12.1, 1e6] {
            let uneven = Affine::from_axes(
                x * (factor * (1.0 + half)),
                y * (factor * (1.0 - half)),
                Vec3::Z * factor,
                Point3::ORIGIN,
            );
            for map in [turn * uneven, mirror * uneven] {
                assert!(length_scale(&map).is_none(), "{factor}");
                let mut sizes = std::collections::BTreeSet::new();
                for f in &frames {
                    let (c, _) = Cylinder::new(*f, length(2.0), Sense::Forward)
                        .unwrap()
                        .transformed(&map)
                        .unwrap();
                    let (s, _) = Sphere::new(*f, length(2.0), Sense::Forward)
                        .unwrap()
                        .transformed(&map)
                        .unwrap();
                    let (k, _) = Cone::new(*f, length(2.0), 0.5, Sense::Forward)
                        .unwrap()
                        .transformed(&map)
                        .unwrap();
                    let (t, _) = Torus::new(*f, length(5.0), length(2.0), Sense::Forward)
                        .unwrap()
                        .transformed(&map)
                        .unwrap();
                    assert_eq!(k.half_angle(), 0.5);
                    for r in [c.radius(), s.radius(), k.radius(), t.minor()] {
                        let off = r.mm() / (2.0 * factor) - 1.0;
                        assert!(off.abs() <= 8.0 * f64::EPSILON, "{factor}: {off:e}");
                        sizes.insert(r.mm().to_bits());
                    }
                }
                assert_eq!(sizes.len(), 1, "{factor}");
            }
        }
    }

    /// Where the squares of a map's entries overflow or vanish, a map that is no similarity is
    /// still refused, and one that is keeps its scale (t2 1348P: a unit cylinder came out round, of
    /// radius 1.18e154, under a map that stretches it by 1.5e154 one way and 1e154 the other).
    #[test]
    fn a_similarity_is_told_from_other_maps_at_any_size() {
        let c = core::f64::consts::FRAC_1_SQRT_2;
        let uneven = |k: f64| {
            Affine::from_axes(
                Vec3::new(1.5 * k * c, -k * c, 0.0),
                Vec3::new(1.5 * k * c, k * c, 0.0),
                Vec3::new(0.0, 0.0, k),
                Point3::ORIGIN,
            )
        };
        let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X + Vec3::Y).unwrap();
        let kinds: [Surface; 4] = [
            Cylinder::new(frame, length(1.0), Sense::Forward)
                .unwrap()
                .into(),
            Cone::new(frame, length(1.0), 0.5, Sense::Forward)
                .unwrap()
                .into(),
            Sphere::new(frame, length(1.0), Sense::Forward)
                .unwrap()
                .into(),
            Torus::new(frame, length(3.0), length(1.0), Sense::Forward)
                .unwrap()
                .into(),
        ];
        for s in &kinds {
            for k in [1e-100, 1.0, 1e100, 1e154] {
                assert_eq!(
                    s.transformed(&uneven(k)).unwrap_err(),
                    SurfaceError::NotSimilar
                );
            }
        }
        // a uniform scale as large, whose squares' sum overflows, is one
        let big = Affine::uniform_scaling(Point3::ORIGIN, 1e154).unwrap();
        let Surface::Cylinder(placed) = kinds[0].transformed(&big).unwrap().0 else {
            panic!("a cylinder");
        };
        assert_eq!(placed.radius().mm(), 1e154);
        // the map's own scale has no frame's test before it, so it is asked past both ends
        let turn = Affine::rotation(Point3::ORIGIN, Vec3::new(0.3, -0.5, 0.8), 0.74).unwrap();
        for k in [
            1e-300, 1e-170, 1e-162, 1e-155, 1e-3, 1e6, 1e153, 1e154, 1e160, 1e300,
        ] {
            assert_eq!(length_scale(&uneven(k)), None, "{k:e}");
            assert_eq!(length_scale_bounds(&uneven(k)), None, "{k:e}");
            let pair = Affine::from_axes(
                Vec3::X * k,
                Vec3::Y * (3.0 * k),
                Vec3::Z * k,
                Point3::ORIGIN,
            );
            assert_eq!(length_scale(&pair), None, "{k:e}");
            let even = turn * Affine::uniform_scaling(Point3::ORIGIN, k).unwrap();
            let got = length_scale(&even).unwrap();
            assert!(
                (got / k - 1.0).abs() <= 8.0 * f64::EPSILON,
                "{k:e}: {got:e}"
            );
        }
    }

    #[test]
    fn transformed_maps_every_point() {
        let mut rng = Rng::new(0x5e7_0003);
        let maps = similarities(&mut rng);
        let mut checked = 0;
        for s in surfaces() {
            let mut all = maps.clone();
            if matches!(s, Surface::Plane(_) | Surface::Nurbs(_)) {
                all.push(shear());
            }
            for a in &all {
                let (t, m) = s.transformed(a).unwrap();
                assert_eq!(
                    core::mem::discriminant(&t),
                    core::mem::discriminant(&s),
                    "the kind is kept"
                );
                for uv in params(&mut rng, &s) {
                    let want = a.apply(s.point(uv));
                    let got = t.point(m.apply(uv));
                    assert!(near(got, want, 1e-12), "{s:?} under {a:?} at {uv:?}");
                    checked += 1;
                }
            }
        }
        assert!(checked > 10_000, "{checked}");
    }

    /// Turn after turn about the world's origin, 2000 mm from the surface: the sizes and the uv
    /// stay the first ones to the bit, and a point carried along stays on the surface within
    /// what `scx_brep`'s transform adds for each turn (seven times the 16 roundings of its
    /// distance from the origin, and the rounding of the products).
    #[test]
    fn turns_in_a_row_keep_the_sizes() {
        let far = Affine::translation(Vec3::new(2000.0, 0.0, 0.0));
        let o = Point3::new(0.0, 0.0, 0.0);
        let sizes = |s: &Surface| match s {
            Surface::Cylinder(c) => vec![c.radius().mm()],
            Surface::Cone(c) => vec![c.radius().mm(), c.half_angle()],
            Surface::Sphere(c) => vec![c.radius().mm()],
            Surface::Torus(c) => vec![c.major().mm(), c.minor().mm()],
            _ => vec![],
        };
        let mut rng = Rng::new(0x5e7_0245);
        for s in analytic(&mut rng) {
            let (first, _) = s.transformed(&far).unwrap();
            let mut now = first.clone();
            let uvs = params(&mut rng, &s);
            let mut at: Vec<_> = uvs.iter().map(|&uv| first.point(uv)).collect();
            let mut allowed = vec![0.0; at.len()];
            for i in 0..100 {
                let t = f64::from(i);
                let axis = Vec3::new(
                    fmath::sin(1.7 * t),
                    fmath::cos(2.3 * t),
                    fmath::sin(0.9 * t) + 0.2,
                );
                let a = Affine::rotation(o, axis, 0.063 * t + 0.1).unwrap();
                let (next, m) = now.transformed(&a).unwrap();
                assert_eq!(sizes(&next), sizes(&first), "turn {i}");
                for (k, &uv) in uvs.iter().enumerate() {
                    assert_eq!(m.apply(uv), uv, "turn {i}");
                    let reach = (at[k] - o).length() + 2.0 * (next.point(uv) - o).length();
                    at[k] = a.apply(at[k]);
                    allowed[k] += 2.0 * (7.0 * SIMILAR + 8.0 * f64::EPSILON) * reach;
                    let off = (next.point(uv) - at[k]).length();
                    assert!(off <= allowed[k], "turn {i}: {off:e} past {:e}", allowed[k]);
                }
                now = next;
            }
        }
    }

    /// Maps whose matrices are exact (a power-of-two scale, mirrors in the coordinate planes,
    /// a quarter turn about a coordinate axis, all through the origin) and their inverses:
    /// there and back gives every analytic surface and every `UvMap` back to the bit, for
    /// frames on no world axis.
    #[test]
    fn exact_maps_return_every_surface_to_the_bit() {
        let o = Point3::new(0.0, 0.0, 0.0);
        let quarter = Affine::from_axes(Vec3::Y, -Vec3::X, Vec3::Z, o);
        let maps = [
            Affine::uniform_scaling(o, 4.0).unwrap(),
            Affine::uniform_scaling(o, 0.125).unwrap(),
            Affine::reflection(o, Vec3::Y).unwrap(),
            Affine::reflection(o, Vec3::Z).unwrap(),
            quarter,
            Affine::from_axes(Vec3::X, -Vec3::Z, Vec3::Y, o),
            Affine::uniform_scaling(o, 2.0).unwrap() * Affine::reflection(o, Vec3::X).unwrap(),
        ];
        let mut rng = Rng::new(0x5e7_0005);
        let mut checked = 0;
        for s in analytic(&mut rng) {
            for a in &maps {
                let back = a.inverse().unwrap();
                let (t, m) = s.transformed(a).unwrap();
                let (r, n) = t.transformed(&back).unwrap();
                assert_eq!(r, s, "{s:?} under {a:?} and back");
                for uv in params(&mut rng, &s) {
                    assert_eq!(n.apply(m.apply(uv)), uv, "{s:?} uv {uv:?}");
                }
                checked += 1;
            }
        }
        assert!(checked > 1_000, "{checked}");
    }

    #[test]
    fn transformed_uv_maps_against_closed_forms() {
        let f = Frame::new(Point3::new(1.0, 2.0, 3.0), Vec3::Z, Vec3::X).unwrap();
        let k = Affine::uniform_scaling(Point3::new(0.0, 0.0, 0.0), 2.0).unwrap();
        let cyl = Cylinder::new(f, length(1.5), Sense::Forward).unwrap();
        let (c, m) = cyl.transformed(&k).unwrap();
        assert_eq!((c.radius(), m), (length(3.0), UvMap::scaling(2.0, 2.0)));
        assert_eq!(c.frame().origin(), Point3::new(2.0, 4.0, 6.0));
        let cone = Cone::new(f, length(1.5), 0.5, Sense::Forward).unwrap();
        let (c, m) = cone.transformed(&k).unwrap();
        assert_eq!((c.half_angle(), m), (0.5, UvMap::scaling(1.0, 2.0)));
        let sphere = Sphere::new(f, length(1.5), Sense::Forward).unwrap();
        assert_eq!(sphere.transformed(&k).unwrap().1, UvMap::IDENTITY);
        // A mirror keeps the frame right-handed and reverses the sense (63 D14).
        let mirror = Affine::reflection(Point3::new(0.0, 0.0, 0.0), Vec3::Z).unwrap();
        let (c, m) = cyl.transformed(&mirror).unwrap();
        assert_eq!((c.sense(), m), (Sense::Reversed, UvMap::IDENTITY));
        // The plane's triangular map: u' = u + 0.7 v, v' = 2 v.
        let (p, m) = Plane::new(f).transformed(&shear()).unwrap();
        assert_eq!(m.matrix(), [[1.0, 0.7], [0.0, 2.0]]);
        assert_eq!(p.frame().x(), f.x());
        assert_eq!(m.apply(Point2::new(1.0, 1.0)), Point2::new(1.7, 2.0));
    }

    #[test]
    fn a_horn_torus_transforms_to_a_horn_torus() {
        let f = Frame::new(Point3::new(1.0, 2.0, 3.0), Vec3::Z, Vec3::X).unwrap();
        let horn = Torus::horn(f, length(1.3), Sense::Forward).unwrap();
        let maps = [
            Affine::translation(Vec3::new(1e6, -2.0, 3.0)),
            Affine::from_axes(
                Vec3::new(0.3, 0.0, 0.0),
                Vec3::new(0.0, 0.3, 0.0),
                Vec3::new(0.0, 0.0, 0.3),
                Point3::new(0.0, 0.0, 0.0),
            ),
            Affine::from_axes(Vec3::X, Vec3::Y, -Vec3::Z, Point3::new(0.0, 0.0, 0.0)),
        ];
        for a in maps {
            let (t, _) = horn.transformed(&a).unwrap();
            assert!(t.pole().is_some());
            assert_eq!(t.major().mm(), t.minor().mm());
        }
        let (t, _) = horn.transformed(&maps[1]).unwrap();
        assert!((t.major().mm() - 0.39).abs() < 1e-12);
    }

    #[test]
    fn transforms_without_an_exact_image_are_refused() {
        let f = Frame::new(Point3::new(1.0, 2.0, 3.0), Vec3::Z, Vec3::X).unwrap();
        let kinds: [Surface; 4] = [
            Cylinder::new(f, length(1.5), Sense::Forward)
                .unwrap()
                .into(),
            Cone::new(f, length(1.5), 0.5, Sense::Forward)
                .unwrap()
                .into(),
            Sphere::new(f, length(1.5), Sense::Forward).unwrap().into(),
            Torus::new(f, length(1.5), length(0.5), Sense::Reversed)
                .unwrap()
                .into(),
        ];
        let near_similar = Affine::from_axes(
            Vec3::new(1.0 + 1e-12, 0.0, 0.0),
            Vec3::Y,
            Vec3::Z,
            Point3::new(0.0, 0.0, 0.0),
        );
        let nan = Affine::translation(Vec3::new(f64::NAN, 0.0, 0.0));
        let flat = Affine::from_axes(Vec3::X, Vec3::X, Vec3::Z, Point3::new(0.0, 0.0, 0.0));
        for s in &kinds {
            for a in [shear(), near_similar] {
                let e = s.transformed(&a).unwrap_err();
                assert_eq!(
                    (e, e.kind()),
                    (SurfaceError::NotSimilar, ErrorKind::Unsupported)
                );
            }
            assert_eq!(s.transformed(&nan).unwrap_err(), SurfaceError::MapNotFinite);
            assert_eq!(s.transformed(&flat).unwrap_err(), SurfaceError::MapFlattens);
        }
        let plane = Surface::from(Plane::new(f));
        assert_eq!(
            plane.transformed(&nan).unwrap_err(),
            SurfaceError::MapNotFinite
        );
        assert_eq!(
            plane.transformed(&flat).unwrap_err(),
            SurfaceError::MapFlattens
        );
        let huge = Affine::uniform_scaling(Point3::new(0.0, 0.0, 0.0), 1e308).unwrap();
        let big = Sphere::new(f, length(1e300), Sense::Forward).unwrap();
        assert_eq!(
            big.transformed(&huge).unwrap_err().kind(),
            ErrorKind::Refused
        );
        // Within 16 roundings a map is a similarity, and the scale is the mean.
        let eps = Affine::from_axes(
            Vec3::new(1.0 + 4.0 * f64::EPSILON, 0.0, 0.0),
            Vec3::Y,
            Vec3::Z,
            Point3::new(0.0, 0.0, 0.0),
        );
        assert!(kinds.iter().all(|s| s.transformed(&eps).is_ok()));
    }

    /// A plane's map holds the length of the image of x, the root of a sum of squares: where
    /// the squares leave the normal numbers it would take every parameter to 0, or to infinity.
    #[test]
    fn a_plane_keeps_its_parameters_at_every_scale() {
        let f = Frame::new(
            Point3::new(1.0, 2.0, 3.0),
            Vec3::new(0.3, -0.4, 1.2),
            Vec3::X,
        )
        .unwrap();
        let s = Plane::new(f);
        let turn = Affine::rotation(Point3::ORIGIN, Vec3::new(1.0, 2.0, -0.5), 0.9).unwrap();
        for by in [turn, shear()] {
            for k in [
                1e-200, 1e-170, 1e-160, 1e-150, 1e-7, 1.0, 1e150, 1e160, 1e200,
            ] {
                let axes = [by.x_axis(), by.y_axis(), by.z_axis()].map(|v| v * k);
                let a = Affine::from_axes(axes[0], axes[1], axes[2], Point3::ORIGIN);
                let (t, m) = s.transformed(&a).unwrap();
                let uv = Point2::new(0.4, 0.3);
                let gap = (t.point(m.apply(uv)) - a.apply(s.point(uv))) / k;
                assert!(gap.length() <= 1e-14, "{k:e}: {gap:?}");
            }
        }
    }

    #[test]
    fn restrict_splits_a_nurbs_surface_and_checks_the_extent() {
        let mut rng = Rng::new(0x5e7_0004);
        let mut checked = 0;
        for s in surfaces() {
            let d = s.domain().working(Clamp::Sample, Clamp::Sample);
            let (u0, u1, v0, v1) = (d.x_min(), d.x_max(), d.y_min(), d.y_max());
            let sub = Extent2d::from_bounds(
                u0 + 0.2 * (u1 - u0),
                v0 + 0.1 * (v1 - v0),
                u0 + 0.7 * (u1 - u0),
                v1,
            )
            .unwrap();
            let r = s.restrict(sub).unwrap();
            match (&s, &r) {
                (Surface::Nurbs(a), Surface::Nurbs(b)) => {
                    assert!(b.domain().are_same(&sub));
                    for uv in params(&mut rng, &r) {
                        assert!(near(r.point(uv), s.point(uv), 1e-12));
                        checked += 1;
                    }
                    let whole = s.restrict(a.domain()).unwrap();
                    let Surface::Nurbs(w) = whole else {
                        unreachable!()
                    };
                    assert!(Arc::ptr_eq(&w, a));
                    let past = Extent2d::from_bounds(u0 - 0.5, v0, u1, v1).unwrap();
                    let e = s.restrict(past).unwrap_err();
                    assert_eq!(e.name(), "extent_outside_domain");
                }
                _ => assert_eq!(r, s),
            }
            let flat = Extent2d::from_bounds(u0, 0.5 * (v0 + v1), u1, 0.5 * (v0 + v1)).unwrap();
            let e = s.restrict(flat).unwrap_err();
            assert!(
                matches!(
                    e,
                    SurfaceError::EmptyExtent {
                        axis: ParamAxis::V,
                        ..
                    }
                ),
                "{e:?}"
            );
            assert_eq!(e.kind(), ErrorKind::Refused);
        }
        assert!(checked > 500, "{checked}");
        // Past a sphere's pole, or a cone's apex: refused, not clamped.
        let f = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        let sphere = Surface::from(Sphere::new(f, length(1.0), Sense::Forward).unwrap());
        let e = sphere.restrict(Extent2d::from_bounds(0.0, -0.1, 1.0, 0.5).unwrap());
        assert_eq!(
            e.unwrap_err(),
            SurfaceError::OutsideDomain {
                axis: ParamAxis::V,
                min: -0.1,
                max: 0.5
            }
        );
        let cone = Surface::from(Cone::new(f, length(1.0), 0.5, Sense::Forward).unwrap());
        assert!(
            cone.restrict(Extent2d::from_bounds(0.0, -5.0, 1.0, 0.0).unwrap())
                .is_err()
        );
        assert!(
            cone.restrict(Extent2d::from_bounds(0.0, -1.0, 1.0, 9.0).unwrap())
                .is_ok()
        );
    }

    #[test]
    fn uv_map_apply_is_exact_where_it_can_be() {
        let n = UvMap::negating(ParamAxis::U);
        assert_eq!(
            n.apply(Point2::new(0.3, f64::INFINITY)),
            Point2::new(-0.3, f64::INFINITY)
        );
        assert_eq!(
            UvMap::IDENTITY.apply(Point2::new(0.1, -7.0)),
            Point2::new(0.1, -7.0)
        );
        assert_eq!(UvMap::default(), UvMap::IDENTITY);
    }
    /// SU3's `to_nurbs` composes with the reversal: the image of a reversed kind over the
    /// mapped extent is the reversal of the kind's image. Exact (knots, control points,
    /// weights) wherever the reversal negates; the sphere's latitude, `1 - v`, is the NURBS
    /// reversal shifted by 1, to rounding.
    #[test]
    fn to_nurbs_of_a_reversal_is_the_reversal_of_to_nurbs() {
        let mut rng = Rng::new(0x5e7_0009);
        let (mut checked, mut exact, mut total) = (0, 0, 0);
        for s in analytic(&mut rng) {
            for axis in AXES {
                let (r, m) = s.reversed(axis);
                let sphere_v = matches!(s, Surface::Sphere(_)) && axis == ParamAxis::V;
                let p = params(&mut rng, &s);
                let (a, b) = (p[0], p[1]);
                let Some(e) =
                    Extent2d::from_bounds(a.x.min(b.x), a.y.min(b.y), a.x.max(b.x), a.y.max(b.y))
                else {
                    continue;
                };
                let (lo, hi) = (m.apply(e.min()), m.apply(e.max()));
                let mapped = Extent2d::from_bounds(
                    lo.x.min(hi.x),
                    lo.y.min(hi.y),
                    lo.x.max(hi.x),
                    lo.y.max(hi.y),
                )
                .unwrap();
                let got = r.to_nurbs(&mapped).unwrap();
                let want = s.to_nurbs(&e).unwrap().reversed(axis);
                for ax in AXES {
                    let (g, w) = (got.knot_vector(ax).knots(), want.knot_vector(ax).knots());
                    assert_eq!(g.len(), w.len(), "{s:?} {axis} knots {ax}");
                    for (g, w) in g.iter().zip(w) {
                        if sphere_v && ax == ParamAxis::V {
                            // The NURBS reversal negates; the sphere's maps to `1 - v`.
                            assert!((g - (w + 1.0)).abs() <= 2.0 * f64::EPSILON, "{s:?} {g} {w}");
                        } else {
                            assert_eq!(g.to_bits(), w.to_bits(), "{s:?} {axis} knots {ax}");
                        }
                    }
                }
                let (gp, wp) = (got.points().points(), want.points().points());
                assert_eq!(gp.len(), wp.len());
                for (g, w) in gp.iter().zip(wp) {
                    let (g, w) = (Point3::from(*g), Point3::from(*w));
                    total += 1;
                    if bits(g) == bits(w) {
                        exact += 1;
                    } else {
                        assert!(near(g, w, 8.0 * f64::EPSILON), "{s:?} {axis}: {g:?} {w:?}");
                        assert!(sphere_v, "{s:?} along {axis}: {g:?} {w:?} not exact");
                    }
                }
                let gw = got.weights().map(|w| w.points().to_vec());
                let ww = want.weights().map(|w| w.points().to_vec());
                if sphere_v {
                    for (g, w) in gw.unwrap().iter().zip(ww.unwrap().iter()) {
                        assert!((g - w).abs() <= 4.0 * f64::EPSILON * w.abs());
                    }
                } else {
                    assert_eq!(gw, ww, "{s:?} along {axis}: weights");
                }
                for _ in 0..8 {
                    let (t, w) = (rng.next_f64(), rng.next_f64());
                    let uv = [
                        mapped.x_min() + t * (mapped.x_max() - mapped.x_min()),
                        mapped.y_min() + w * (mapped.y_max() - mapped.y_min()),
                    ];
                    let at = Point3::from(got.point(uv, ABOVE).unwrap());
                    let shift = if sphere_v { 1.0 } else { 0.0 };
                    let bt = Point3::from(want.point([uv[0], uv[1] - shift], ABOVE).unwrap());
                    assert!(near(at, bt, 8.0 * f64::EPSILON), "{s:?} {axis} at {uv:?}");
                    assert!(near(at, r.point(Point2::new(uv[0], uv[1])), 1e-14), "{s:?}");
                    checked += 1;
                }
            }
        }
        assert!(exact * 2 > total, "{exact} of {total}");
        assert!(total > 1_000, "{total}");
        assert!(checked > 1_000, "{checked}");
    }

    /// A dense net, rational or not, of degrees 3 and 2 on uneven knots with a double knot
    /// each way.
    #[allow(clippy::cast_precision_loss)]
    fn dense(rng: &mut Rng, rational: bool) -> NurbsSurface<3> {
        use scx_nurbs::KnotVector;
        use scx_nurbs_surface::Net;
        let ku = vec![
            0.0, 0.0, 0.0, 0.0, 0.7, 1.1, 1.1, 2.3, 2.9, 3.6, 4.0, 4.0, 4.0, 4.0,
        ];
        let kv = vec![-1.0, -1.0, -1.0, -0.4, 0.25, 0.25, 0.9, 1.5, 2.0, 2.0, 2.0];
        let u = KnotVector::new(3, ku).unwrap();
        let v = KnotVector::new(2, kv).unwrap();
        let (nu, nv) = (u.point_count(), v.point_count());
        let points = (0..nu * nv)
            .map(|k| {
                let (i, j) = ((k / nv) as f64, (k % nv) as f64);
                [
                    i + 0.3 * rng.next_signed_unit(),
                    j + 0.3 * rng.next_signed_unit(),
                    rng.next_signed_unit(),
                ]
            })
            .collect();
        let weights = rational.then(|| {
            Net::new(nu, nv, (0..nu * nv).map(|_| 0.5 + rng.next_f64()).collect()).unwrap()
        });
        NurbsSurface::new(u, v, Net::new(nu, nv, points).unwrap(), weights).unwrap()
    }

    #[test]
    fn restricting_a_net_is_splitting_the_whole_net_bit_for_bit() {
        let mut rng = Rng::new(0x5e7_000a);
        let net_bits = |n: &NurbsSurface<3>| {
            let k = |a| -> Vec<u64> { n.knots(a).iter().map(|x| x.to_bits()).collect() };
            let p: Vec<u64> = n
                .points()
                .points()
                .iter()
                .flatten()
                .map(|x| x.to_bits())
                .collect();
            let w: Option<Vec<u64>> = n
                .weights()
                .map(|w| w.points().iter().map(|x| x.to_bits()).collect());
            (k(ParamAxis::U), k(ParamAxis::V), p, w)
        };
        let boxes = [
            (0.2, 0.5, -0.9, -0.5),
            (1.1, 2.3, 0.25, 0.9),
            (0.0, 1.4, 0.3, 2.0),
            (2.5, 4.0, -1.0, 0.1),
            (0.9, 3.0, -0.2, 1.7),
            (3.7, 3.9, 1.9, 2.0),
        ];
        let mut checked = 0;
        for rational in [false, true] {
            let n = dense(&mut rng, rational);
            for (u0, u1, v0, v1) in boxes {
                let over = Extent2d::from_bounds(u0, v0, u1, v1).unwrap();
                let got = crate::to_nurbs::restrict(&n, &over).unwrap();
                // The whole net split at each end inside the domain, u then v.
                let mut want = n.clone();
                for (axis, lo, hi) in [(ParamAxis::U, u0, u1), (ParamAxis::V, v0, v1)] {
                    let (a, b) = want.knot_vector(axis).ends();
                    if lo > a {
                        want = want.split(axis, lo).unwrap().1;
                    }
                    if hi < b {
                        want = want.split(axis, hi).unwrap().0;
                    }
                }
                assert_eq!(net_bits(&got), net_bits(&want), "{over:?}");
                checked += 1;
            }
        }
        assert_eq!(checked, 12);
    }
}
