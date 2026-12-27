// Written for solidcorex. Apache-2.0.
//! The offset of an analytic surface, in closed form (research 80 `OF2a`; the pin's
//! `create_offset_surface` of the plane, cone, sphere and torus, `surface/plane/p2.rs`,
//! `cone/p2.rs`, `sphere.rs`, `torus.rs`).
//!
//! The offset by `d` is the surface of the points `p + d n(p)`, `n` the unit normal along
//! `S_u x S_v` (the kind's own, so a [`Sense::Reverse`] kind offsets the other way), with
//! `d` signed: positive goes along the normal. It is a surface of the same kind, and every
//! offset comes with the [`UvMap`] of the edits (as `reversed` and `transformed` do): the
//! offset's point at `map.apply(uv)` is the source's point at `uv` moved by `d n(uv)`. The map
//! is the identity for every kind but the cylinder, whose `u` is arc length: the angle is
//! kept, so `u` scales by `r' / r`. A pcurve of the source is a pcurve of the offset under it.
//! Each size is one sum, so the result is exact to that rounding: no fit, no sample, no
//! allocation.
//!
//! | kind | the offset by `d`, `s` the sense's sign |
//! |---|---|
//! | plane | the frame moved `d` along its z |
//! | cylinder | the radius `r + s d` |
//! | sphere | the radius `r + s d` |
//! | cone | the radius at `v = 0` is `r + s d cos(h)` and the frame moves `-d sin(h)` along its z (`h` the half-angle, signed); the slope is the same |
//! | torus | the minor radius `m + s d`, the major radius and the frame the same |
//!
//! The cone's formulas read the nappe the surface's domain holds (`rho = r + k v >= 0`).
//!
//! **Where the offset is not a surface of the kind** ([`OffsetError`]):
//! - a cylinder's or sphere's radius, or a torus's minor radius, reaching zero or less
//!   ([`Collapse::Radius`], [`Collapse::Tube`]): the surface has collapsed onto its axis or
//!   centre or core circle, or passed through it. Each names the radius the offset would
//!   have and the signed distance `at` at which it first reaches zero, so a caller with a
//!   tolerance reads whether it is within it. The pin's `approx_tol_3d` is that caller's
//!   test, not this one's: a radius under a tolerance but above zero is still a surface.
//! - a cone whose radius at `v = 0` would be negative ([`Collapse::Apex`]): the offset's apex
//!   lies on the other side of the circle `v = 0`, which the cone kind (radius at least zero
//!   there) cannot place with the same uv. The cone with its apex exactly on the circle is
//!   built (radius zero). The pin truncates such a cone at its new apex; here a caller that
//!   wants the truncation places the result at the apex itself, since only it knows the
//!   face's extent. For any offset of a cone, the part of the domain with `rho + s d cos(h)
//!   <= 0` has no image (the points pass through the new apex); the result's
//!   [`Cone::pole`] says where the new nappe starts.
//! - a torus whose minor radius would reach its major radius: exactly equal is the horn
//!   torus ([`Torus::horn`]); more is a spindle torus, which is no kind here
//!   ([`OffsetError::Spindle`], Unsupported, as [`SurfaceError::SelfIntersecting`] is).
//!
//! **A procedural revolution** offsets to the revolution of its offset meridian
//! ([`offset_revolved`], research 74 §104 `CO22`): the normal of a revolution lies in its
//! meridian plane, so the offset of `rot(u) g(v)` is exactly `rot(u) h(v)` with `h` the
//! meridian `g` moved `d` along its own normal in that plane. One curve is fitted, not a net;
//! the result is again a procedural revolution, on the same uv, whole whatever `over` is.
//!
//! **Every other kind** (NURBS, other procedural) has no closed form: [`Surface::offset`] makes its
//! offset the procedural [`Definition::Offset`] (research 77 `PK2`, 80 `OF2`) in the same uv,
//! its net fitted within an aim over a box the caller names, after the fold check over that
//! box. An offset of such an offset folds into one offset of the base by the sum where the
//! inner offset is proved regular over the box. Its normal is then the base's: with `S` the
//! shape operator, `O_u x O_v = det(I - d S) (B_u x B_v)`, and the check proves
//! `det(I - d S) = (1 - k1 d)(1 - k2 d)` above zero; so moving it again by `e` is moving the
//! base by `d + e`.

use core::fmt;

use std::sync::Arc;

use scx_num::Proofs;
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;

use crate::UvMap;
use crate::procedural::{
    Coarser, Definition, FaceRegion, Fold, Offset, Procedural, ProceduralError, Revolution,
    RevolvedError, ScrewedError, WholeBox, revolution_offset,
};
use crate::{Cone, Cylinder, Plane, Sphere, Surface, Torus};

/// What collapsed.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum Collapse {
    /// A cylinder's or sphere's radius reached zero or less.
    Radius,
    /// A torus's minor radius reached zero or less: the tube is its core circle or past it.
    Tube,
    /// A cone's radius at `v = 0` would be negative: its apex passes the circle.
    Apex,
}

impl fmt::Display for Collapse {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::Radius => "radius",
            Self::Tube => "tube radius",
            Self::Apex => "cone radius at its start",
        })
    }
}

/// Why a surface has no offset by a distance.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum OffsetError {
    /// The distance is not finite.
    NotFinite {
        /// The value.
        value: f64,
    },
    /// The offset would have a size of zero or less (research 80 `OF2a`: see the module).
    Collapses {
        /// What collapsed.
        part: Collapse,
        /// The size the offset would have: the radius, the minor radius, or a cone's radius
        /// at `v = 0` (zero or below).
        radius: f64,
        /// The signed distance at which that size is zero: an offset of this distance or
        /// beyond (further the same way) collapses, and one short of it does not.
        at: f64,
    },
    /// The torus's minor radius would exceed its major: a spindle torus, no kind here.
    Spindle {
        /// The major radius, unchanged.
        major: f64,
        /// The minor radius the offset would have.
        minor: f64,
    },
    /// A size or the frame's origin overflowed.
    Overflow,
    /// A NURBS or procedural surface's offset definition could not be made
    /// ([`Offset::new`]): a fold over the box, the fit's refusals, the budget or the stop. A
    /// context frame: the cause through [`std::error::Error::source`].
    Definition(ProceduralError),
    /// A procedural revolution's offset meridian could not be made ([`offset_revolved`]): a
    /// fold, a parallel through the axis, a generator it does not read, the fit, the budget
    /// or the stop. A context frame: the cause through [`std::error::Error::source`].
    Revolved(RevolvedError),
    /// A screw sweep's offset could not be made ([`crate::offset_screwed`]): a focal fold, its
    /// regularity not proved, the generator's fit, the budget or the stop. A context frame:
    /// the cause through [`std::error::Error::source`].
    Screwed(ScrewedError),
}

impl OffsetError {
    /// The cause's kind: [`ErrorKind::Refused`] where the offset is no surface of the kind
    /// (a non-finite distance, a collapse, an overflow), [`ErrorKind::Unsupported`] for the
    /// spindle, and the definition's own kind for [`OffsetError::Definition`].
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::NotFinite { .. } | Self::Collapses { .. } | Self::Overflow => ErrorKind::Refused,
            Self::Spindle { .. } => ErrorKind::Unsupported,
            Self::Definition(e) => e.kind(),
            Self::Revolved(e) => e.kind(),
            Self::Screwed(e) => e.kind(),
        }
    }

    /// The cause's stable name (62 D6).
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::NotFinite { .. } => "offset_not_finite",
            Self::Collapses { .. } => "offset_collapses",
            Self::Spindle { .. } => "offset_spindle_torus",
            Self::Overflow => "offset_overflow",
            Self::Definition(_) => "offset_definition",
            Self::Revolved(_) => "offset_revolved",
            Self::Screwed(_) => "offset_screwed",
        }
    }
}

impl fmt::Display for OffsetError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NotFinite { value } => write!(f, "offset distance {value} is not finite"),
            Self::Collapses { part, radius, at } => write!(
                f,
                "the offset's {part} would be {radius} (zero at a distance of {at})"
            ),
            Self::Spindle { major, minor } => write!(
                f,
                "the offset's minor radius {minor} exceeds the major radius {major}: a spindle \
                 torus"
            ),
            Self::Overflow => f.write_str("an offset size overflowed"),
            Self::Definition(_) => f.write_str("the offset's definition could not be made"),
            Self::Revolved(_) => f.write_str("the revolution's offset meridian could not be made"),
            Self::Screwed(_) => f.write_str("the screw sweep's offset could not be made"),
        }
    }
}

impl std::error::Error for OffsetError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Definition(e) => Some(e),
            Self::Revolved(e) => Some(e),
            Self::Screwed(e) => Some(e),
            _ => None,
        }
    }
}

/// The finite distance in mm.
fn finite(d: Length) -> Result<f64, OffsetError> {
    let d = d.mm();
    if d.is_finite() {
        Ok(d)
    } else {
        Err(OffsetError::NotFinite { value: d })
    }
}

/// `r + s d` for a radius that must stay above zero, or the collapse of `part`.
fn moved_radius(part: Collapse, r: f64, sign: f64, d: f64) -> Result<f64, OffsetError> {
    let moved = r + sign * d;
    if !moved.is_finite() {
        return Err(OffsetError::Overflow);
    }
    if moved <= 0.0 {
        return Err(OffsetError::Collapses {
            part,
            radius: moved,
            at: -sign * r,
        });
    }
    Ok(moved)
}

/// The frame with its axes kept to the bit and its origin moved along its z by `by`.
fn slid(frame: &Frame, by: f64) -> Result<Frame, OffsetError> {
    let o = frame.origin() + *frame.z() * by;
    Frame::from_axes(o, *frame.x(), *frame.z()).map_err(|_| OffsetError::Overflow)
}

/// The sizes only fail on overflow once they are checked.
fn built<T>(made: Result<T, crate::SurfaceError>) -> Result<T, OffsetError> {
    made.map_err(|_| OffsetError::Overflow)
}

impl Plane {
    /// The plane moved `d` along its normal, the frame's z (the pin's `create_offset_surface`
    /// of a plane), and the identity [`UvMap`].
    ///
    /// # Errors
    ///
    /// [`OffsetError::NotFinite`] for `d`; [`OffsetError::Overflow`] where the origin does.
    pub fn offset(&self, d: Length) -> Result<(Self, UvMap), OffsetError> {
        Ok((Self::new(slid(self.frame(), finite(d)?)?), UvMap::IDENTITY))
    }
}

impl Cylinder {
    /// The cylinder of radius `r + s d`, `s` the sense's sign (the normal points out for
    /// [`Sense::Forward`](scx_num::frame::Sense::Forward)), with the [`UvMap`] that scales `u`
    /// (arc length) by `r' / r`, the angle kept.
    ///
    /// # Errors
    ///
    /// [`OffsetError::NotFinite`]; [`OffsetError::Collapses`] of [`Collapse::Radius`] where
    /// the radius reaches zero or less; [`OffsetError::Overflow`].
    pub fn offset(&self, d: Length) -> Result<(Self, UvMap), OffsetError> {
        let d = finite(d)?;
        let r = moved_radius(Collapse::Radius, self.radius().mm(), self.sense().sign(), d)?;
        let cylinder = built(Self::new(*self.frame(), Length::from_mm(r), self.sense()))?;
        Ok((cylinder, UvMap::scaling(r / self.radius().mm(), 1.0)))
    }
}

impl Sphere {
    /// The sphere of radius `r + s d`, as [`Cylinder::offset`], with the identity [`UvMap`]
    /// (its `u` and `v` are fractions of a turn).
    ///
    /// # Errors
    ///
    /// As [`Cylinder::offset`].
    pub fn offset(&self, d: Length) -> Result<(Self, UvMap), OffsetError> {
        let d = finite(d)?;
        let r = moved_radius(Collapse::Radius, self.radius().mm(), self.sense().sign(), d)?;
        let sphere = built(Self::new(*self.frame(), Length::from_mm(r), self.sense()))?;
        Ok((sphere, UvMap::IDENTITY))
    }
}

impl Cone {
    /// The cone with the same slope whose point at `(u, v)` is this one's moved `d` along the
    /// normal: radius `r + s d cos(h)` at `v = 0` and the frame moved `-d sin(h)` along its z
    /// (module docs). `v` is the height along z and `u` a turn: the identity [`UvMap`].
    ///
    /// # Errors
    ///
    /// [`OffsetError::NotFinite`]; [`OffsetError::Collapses`] of [`Collapse::Apex`] where the
    /// radius at `v = 0` would be negative (zero is built); [`OffsetError::Overflow`].
    pub fn offset(&self, d: Length) -> Result<(Self, UvMap), OffsetError> {
        let d = finite(d)?;
        let h = self.half_angle();
        let (sin, cos) = fmath::sin_cos(h);
        let s = self.sense().sign();
        let r = self.radius().mm() + s * cos * d;
        if !r.is_finite() {
            return Err(OffsetError::Overflow);
        }
        if r < 0.0 {
            return Err(OffsetError::Collapses {
                part: Collapse::Apex,
                radius: r,
                at: -s * self.radius().mm() / cos,
            });
        }
        let frame = slid(self.frame(), -d * sin)?;
        let cone = built(Self::new(frame, Length::from_mm(r), h, self.sense()))?;
        Ok((cone, UvMap::IDENTITY))
    }
}

impl Torus {
    /// The torus of minor radius `m + s d` about the same circle and frame: a ring torus
    /// below the major radius, the horn torus at it exactly; the identity [`UvMap`].
    ///
    /// # Errors
    ///
    /// [`OffsetError::NotFinite`]; [`OffsetError::Collapses`] of [`Collapse::Tube`] where the
    /// minor radius reaches zero or less; [`OffsetError::Spindle`] above the major radius;
    /// [`OffsetError::Overflow`].
    pub fn offset(&self, d: Length) -> Result<(Self, UvMap), OffsetError> {
        let d = finite(d)?;
        let major = self.major().mm();
        let minor = moved_radius(Collapse::Tube, self.minor().mm(), self.sense().sign(), d)?;
        if minor > major {
            return Err(OffsetError::Spindle { major, minor });
        }
        let torus = if minor == major {
            built(Self::horn(
                *self.frame(),
                Length::from_mm(major),
                self.sense(),
            ))?
        } else {
            built(Self::new(
                *self.frame(),
                Length::from_mm(major),
                Length::from_mm(minor),
                self.sense(),
            ))?
        };
        Ok((torus, UvMap::IDENTITY))
    }
}

impl Surface {
    /// The procedural offset this surface is, where moving it again by `h` is moving its
    /// base by its distance plus `h` over `over` ([`Surface::offset`]'s fold; a sheet's
    /// sweep along its normal reads its base the same way): not transformed or reversed,
    /// its box holding `over`, and that box proved free of folds. `None` otherwise.
    #[must_use]
    pub fn unmoved_offset(&self, over: Extent2d) -> Option<&Offset> {
        folded(self, [over, over])
    }

    /// The surface of the points `p + d n(p)`, `n` the unit normal along `S_u x S_v`, and the
    /// [`UvMap`] from the source's parameters to its own (module docs).
    ///
    /// A plane, cylinder, cone, sphere or torus offsets in closed form: O(1), no allocation,
    /// and `over`, `aim`, the budget and the stop are not read. A procedural revolution
    /// offsets to the revolution of its offset meridian fitted within `aim`, over its whole
    /// domain ([`offset_revolved`]; `over` is not read). Any other NURBS or procedural
    /// surface offsets to [`Definition::Offset`] (research 77 `PK2`) in the same uv, so the map
    /// is the identity: its net fitted within `aim` over `over`, a box of the source's uv,
    /// after the fold check over the same box. A distance of zero is the surface itself. An
    /// offset of an offset that is neither transformed nor reversed, whose fold check proved
    /// its box clear and whose box holds `over`, is the offset of its base by the sum (module
    /// docs), so the chain does not grow.
    ///
    /// # Errors
    ///
    /// [`OffsetError::NotFinite`] for `d`; the analytic kind's ([`Plane::offset`],
    /// [`Cylinder::offset`], [`Cone::offset`], [`Sphere::offset`], [`Torus::offset`]);
    /// [`OffsetError::Overflow`] where the summed distance does; and
    /// [`OffsetError::Definition`] with [`Offset::new`]'s refusal (a fold over the box, the
    /// fit's refusals, a chain past its nesting limit, the budget and the stop);
    /// [`OffsetError::Revolved`] with a procedural revolution's refusal.
    pub fn offset(
        &self,
        d: Length,
        over: Extent2d,
        aim: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(Self, UvMap), OffsetError> {
        match self {
            Self::Plane(s) => s.offset(d).map(|(k, m)| (Self::Plane(k), m)),
            Self::Cylinder(s) => s.offset(d).map(|(k, m)| (Self::Cylinder(k), m)),
            Self::Cone(s) => s.offset(d).map(|(k, m)| (Self::Cone(k), m)),
            Self::Sphere(s) => s.offset(d).map(|(k, m)| (Self::Sphere(k), m)),
            Self::Torus(s) => s.offset(d).map(|(k, m)| (Self::Torus(k), m)),
            Self::Procedural(p) => match p.definition() {
                Definition::Revolution(r) => revolved(self, r, d, aim, budget, stop),
                _ => defined(
                    self,
                    d,
                    ([over, over], &WholeBox),
                    (aim, Coarser::none(aim), Proofs::Prove),
                    budget,
                    stop,
                ),
            },
            Self::Nurbs(_) => defined(
                self,
                d,
                ([over, over], &WholeBox),
                (aim, Coarser::none(aim), Proofs::Prove),
                budget,
                stop,
            ),
        }
    }

    /// [`Surface::offset`] with a NURBS or procedural (not revolution) surface's net fitted
    /// over `over` and its fold check run over `regular` only ([`Offset::regular_on`]: a
    /// face's own box, `over` that box grown by its extension margin; row `PF1908`), and
    /// there over the face's own part of it, `region` (the pin's `TrimmedFace`, #20961). Every
    /// other kind as [`Surface::offset`], `regular` and `region` not read. An offset of an
    /// offset is folded into its base's where its box holds `over` and its fold check's
    /// holds `regular`, proved over the whole of it.
    ///
    /// Under [`Proofs::Defer`] a fitted net is the pin's sampled fit ([`Offset::regular_on`],
    /// row PF2827); every other kind is the same under both. A net is fitted within `aim`
    /// whatever its fit costs: [`Surface::offset_regular_within`] with the aim its ceiling.
    ///
    /// # Errors
    ///
    /// As [`Surface::offset`], the fold over `regular`; [`Offset::regular_on`]'s where
    /// `regular` misses `over`.
    pub fn offset_regular_on(
        &self,
        d: Length,
        over_regular: [Extent2d; 2],
        region: &dyn FaceRegion,
        (aim, proofs): (f64, Proofs),
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(Self, UvMap), OffsetError> {
        self.offset_regular_within(
            d,
            over_regular,
            region,
            (aim, Coarser::none(aim), proofs),
            budget,
            stop,
        )
    }

    /// [`Surface::offset_regular_on`] for an operation that allows a coarser fit: a net whose
    /// fit at `aim` is given up is fitted again as `coarser` says
    /// ([`Offset::regular_within`], the pin's retry; [`Coarser::none`] keeps the aim).
    ///
    /// # Errors
    ///
    /// As [`Surface::offset_regular_on`].
    pub fn offset_regular_within(
        &self,
        d: Length,
        [over, regular]: [Extent2d; 2],
        region: &dyn FaceRegion,
        (aim, coarser, proofs): (f64, Coarser, Proofs),
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(Self, UvMap), OffsetError> {
        match self {
            Self::Nurbs(_) => defined(
                self,
                d,
                ([over, regular], region),
                (aim, coarser, proofs),
                budget,
                stop,
            ),
            Self::Procedural(p) if !matches!(p.definition(), Definition::Revolution(_)) => defined(
                self,
                d,
                ([over, regular], region),
                (aim, coarser, proofs),
                budget,
                stop,
            ),
            _ => self.offset(d, over, aim, budget, stop),
        }
    }

    /// Whether [`Surface::offset`] offsets this surface as a revolution: the revolution of its
    /// offset meridian, not a fitted net. Decided by kind (a procedural revolution), so a
    /// caller can name the route before asking.
    #[must_use]
    pub fn offsets_as_revolution(&self) -> bool {
        matches!(self, Self::Procedural(p) if matches!(p.definition(), Definition::Revolution(_)))
    }
}

/// [`Surface::offset`] of a procedural revolution: the revolution of its offset meridian
/// ([`offset_revolved`]). Out of line for the same reason as [`defined`].
#[inline(never)]
fn revolved(
    s: &Surface,
    r: &Revolution,
    d: Length,
    aim: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Surface, UvMap), OffsetError> {
    let dd = finite(d)?;
    if dd == 0.0 {
        return Ok((s.clone(), UvMap::IDENTITY));
    }
    // `Surface::offset` holds no operation's context: proved (row PF2826 defers through
    // `offset_revolved` only where a caller notes the deferral).
    let made = revolution_offset(r, dd, (aim, None), Proofs::Prove, budget, stop)
        .map_err(OffsetError::Revolved)?;
    Ok((made.surface, UvMap::IDENTITY))
}

/// [`Surface::offset`] of a NURBS or procedural surface: [`Definition::Offset`], folded. Kept
/// out of line so the analytic arms stay as cheap as each kind's own `offset`.
#[inline(never)]
fn defined(
    s: &Surface,
    d: Length,
    ([over, regular], region): ([Extent2d; 2], &dyn FaceRegion),
    aim: (f64, Coarser, Proofs),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Surface, UvMap), OffsetError> {
    let dd = finite(d)?;
    if dd == 0.0 {
        return Ok((s.clone(), UvMap::IDENTITY));
    }
    let (base, total) = match folded(s, [over, regular]) {
        Some(o) => (o.base(), o.distance().mm() + dd),
        None => (s, dd),
    };
    if !total.is_finite() {
        return Err(OffsetError::Overflow);
    }
    if total == 0.0 {
        return Ok((base.clone(), UvMap::IDENTITY));
    }
    let made = Offset::regular_within(
        base.clone(),
        Length::from_mm(total),
        over,
        (regular, region),
        aim,
        budget,
        stop,
    )
    .and_then(Procedural::new)
    .map_err(OffsetError::Definition)?;
    Ok((Surface::Procedural(Arc::new(made)), UvMap::IDENTITY))
}

/// The offset `s` is, where moving it again is moving its base by the sum over `over`: not
/// transformed or reversed, its box holding `over`, and its fold check's box, proved free of
/// folds over the whole of it (not only a face's part, [`Offset::on_region`]), holding
/// `regular`.
fn folded(s: &Surface, [over, regular]: [Extent2d; 2]) -> Option<&Offset> {
    let Surface::Procedural(p) = s else {
        return None;
    };
    let Definition::Offset(o) = p.definition() else {
        return None;
    };
    let clear = o.proof().fold() == Fold::Clear;
    let within = |inner: Extent2d, outer: Extent2d| {
        let (a, b, c, e) = (outer.min(), outer.max(), inner.min(), inner.max());
        a.x <= c.x && a.y <= c.y && e.x <= b.x && e.y <= b.y
    };
    let holds = within(over, o.over()) && within(regular, o.regular());
    (clear
        && holds
        && !o.on_region()
        && *o.place() == Affine::IDENTITY
        && o.flip() == [false, false])
    .then_some(o)
}
