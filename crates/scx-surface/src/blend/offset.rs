// Written for solidcorex. Apache-2.0.
//! A blend's offset as a blend (research 80 row OF1): the round of the offset supports.
//!
//! The round's normal agrees with support `0`'s at its foot ([`super::exact`]), so offsetting
//! the round by `d` along it moves support `i` by `sigma_i d` along its own normal, with
//! `sigma_i = s_0 s_i`, and leaves the ball's centre where it was: the centre is `S_i + s_i r
//! N_i = S_i' + s_i r' N_i` for the offset supports `S_i' = S_i + sigma_i d N_i` exactly when
//! `r' = r - s_0 d`. So a circular round of constant radius offsets to the circular round of
//! radius `r - s_0 d` on the supports' offsets ([`crate::Surface::offset`]), with the same
//! sides and spine: every station's centre stays and its feet move along the
//! normals. That is the identity for every such round, an exact class or not, and on every
//! support kind: an analytic support's offset is its closed form, a NURBS or procedural
//! support's the procedural [`Definition::Offset`](crate::Definition::Offset) in the same uv,
//! whose definition is the exact offset (its net fitted over the support's own box, the
//! knots' domain or the procedural surface's, within the caller's aim).
//!
//! A chord is the identity only across a wedge (both supports' sections lines, in either of
//! the exact classes): there the chord's distance `l` from the apex is proportional to the
//! radius, the offset supports' apex moves `s_0 d / sin(a/2)` along the bisector and the
//! chord `s_0 d`, so the offset chord is the chord of radius `r l' / l`, `l' = l + s_0 d (1 -
//! 1 / sin(a/2))`. A chord width scales the same way, and so does a circular round's chord
//! width across a wedge (by `r' / r`, its radius fixed by the width there).
//!
//! Every other blend has no blend for its offset ([`OffsetBlendError::NoIdentity`]): a Gⁿ or
//! conic section, whose offset is not that section of the offset supports; and a chord or
//! chord width off a wedge, where the radius the offset needs varies along the round; and two
//! offsets (an unequal chamfer), which no ball's offset carries.

use core::fmt;
use std::sync::Arc;

use scx_curve::{Curve2, Line2};
use scx_num::budget::{Budget, Stop};
use scx_num::domain::Clamp;
use scx_num::error::ErrorKind;
use scx_num::units::Length;
use scx_num::vector2d::Vec2;

use super::exact::{Analysis, analyse};
use super::{Blend, Section, Size, Support};
use crate::{OffsetError, UvMap};

impl Blend {
    /// The blend whose round is this one's offset by `d` along the round's normal (module
    /// docs; the normal is support `0`'s at its foot), its supports the supports' offsets.
    /// `aim`, the budget and the stop are read only for a NURBS or procedural support, whose
    /// offset's net is fitted within `aim` over its own box ([`crate::Surface::offset`]); a
    /// blend on analytic supports offsets in closed form.
    ///
    /// # Errors
    ///
    /// - [`OffsetBlendError::NotFinite`] for `d` not finite;
    /// - [`OffsetBlendError::NoIdentity`] where the offset is no blend of this section and
    ///   size on the offset supports;
    /// - [`OffsetBlendError::Collapses`] where the offset's radius is zero or less (the round
    ///   has collapsed onto its spine or passed it);
    /// - [`OffsetBlendError::Support`] where a support's offset collapses, or its definition
    ///   cannot be made ([`crate::Surface::offset`]: a fold, the fit, the budget, the
    ///   stop);
    /// - [`OffsetBlendError::RailNotMapped`] where a support's offset moves its parameters
    ///   (a cylinder's arc length) and its rail is not a line, which this does not map.
    pub fn offset(
        &self,
        d: Length,
        aim: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, OffsetBlendError> {
        let dd = d.mm();
        if !dd.is_finite() {
            return Err(OffsetBlendError::NotFinite { value: dd });
        }
        match self.section {
            Section::Circle | Section::Chord => {}
            section => {
                return Err(OffsetBlendError::NoIdentity {
                    cause: NoIdentityCause::Section(section),
                });
            }
        }
        let s0 = self.supports[0].side().sign();
        let size = match (self.section, self.size.clone()) {
            (Section::Circle, Size::Constant(r)) => {
                let r1 = r.mm() - s0 * dd;
                if r1 <= 0.0 {
                    return Err(OffsetBlendError::Collapses {
                        radius: r1,
                        at: s0 * r.mm(),
                    });
                }
                Size::Constant(Length::from_mm(r1))
            }
            // two offsets are not one ball's, and a law's offset is no law of one: the
            // offset is `Definition::Offset`'s (PK2)
            (
                _,
                size @ (Size::Offsets(_)
                | Size::Setbacks(_)
                | Size::Chords(_)
                | Size::Angled { .. }
                | Size::Law(_)),
            ) => {
                return Err(OffsetBlendError::NoIdentity {
                    cause: NoIdentityCause::Size(size),
                });
            }
            (section, size) => {
                let a = analyse(self)
                    .filter(|a| a.wedge().is_some())
                    .ok_or_else(|| no_identity(section, size.clone()))?;
                Self::scaled(&size, &a, section, s0, dd)?
            }
        };
        let mut moved = |i: usize, s: &Support| -> Result<Support, OffsetBlendError> {
            let sigma = s0 * s.side().sign();
            let surface = s.surface();
            // The support's own box: its knots' domain or a procedural surface's (bounded or
            // periodic); an analytic kind does not read it.
            let over = surface.domain().working(Clamp::Sample, Clamp::Sample);
            let (surface, map) = surface
                .offset(Length::from_mm(sigma * dd), over, aim, budget, stop)
                .map_err(|cause| OffsetBlendError::Support { support: i, cause })?;
            let rail =
                mapped(s.rail(), &map).ok_or(OffsetBlendError::RailNotMapped { support: i })?;
            Ok(Support::new(Arc::new(surface), s.side(), rail))
        };
        let [a, b] = &self.supports;
        let supports = [moved(0, a)?, moved(1, b)?];
        // The size is above zero; it is finite unless it overflowed.
        let value = size.length().mm();
        Self::new(supports, self.spine.clone(), size, self.section)
            .map_err(|_| OffsetBlendError::NotFinite { value })
    }

    /// The offset's size across a wedge (module docs).
    fn scaled(
        size: &Size,
        a: &Analysis,
        section: Section,
        s0: f64,
        d: f64,
    ) -> Result<Size, OffsetBlendError> {
        let r = a.radius;
        // The radius's rate per unit of `d`, and the factor the size scales by.
        let (rate, factor) = if section == Section::Circle {
            (-s0, (r - s0 * d) / r)
        } else {
            let apex = a
                .wedge()
                .ok_or_else(|| no_identity(section, size.clone()))?;
            let (mid, _) = a
                .chord()
                .ok_or_else(|| no_identity(section, size.clone()))?;
            let b = (a.centre - apex)
                .normalized()
                .ok_or_else(|| no_identity(section, size.clone()))?;
            let l = (mid - apex).dot(*b);
            let reach = (a.centre - apex).length() / r;
            if l <= 0.0 {
                return Err(no_identity(section, size.clone()));
            }
            let dl = s0 * (1.0 - reach);
            ((dl / l) * r, (l + d * dl) / l)
        };
        let r1 = r * factor;
        if r1 <= 0.0 {
            return Err(OffsetBlendError::Collapses {
                radius: r1,
                at: if rate == 0.0 {
                    f64::INFINITY
                } else {
                    -r / rate
                },
            });
        }
        Ok(match *size {
            Size::ChordWidth(w) => Size::ChordWidth(Length::from_mm(w.mm() * factor)),
            _ => Size::Constant(Length::from_mm(r1)),
        })
    }
}

fn no_identity(section: Section, size: Size) -> OffsetBlendError {
    OffsetBlendError::NoIdentity {
        cause: match section {
            Section::Chord => NoIdentityCause::Section(section),
            _ => NoIdentityCause::Size(size),
        },
    }
}

/// `rail` on the offset under `map`: itself for the identity, a line mapped exactly by a
/// diagonal map, else `None`.
fn mapped(rail: &Curve2, map: &UvMap) -> Option<Curve2> {
    if *map == UvMap::IDENTITY {
        return Some(rail.clone());
    }
    let Curve2::Line(l) = rail else {
        return None;
    };
    let [[a, b], [c, e]] = map.matrix();
    let v = l.direction();
    let dir = Vec2::new(a * v.x + b * v.y, c * v.x + e * v.y);
    Line2::new(map.apply(l.origin()), dir)
        .ok()
        .map(Curve2::Line)
}

/// Why a blend's offset has no identity as a blend ([`OffsetBlendError::NoIdentity`]).
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum NoIdentityCause {
    /// The section: a Gⁿ or conic one, or a chord off a wedge.
    Section(Section),
    /// The size: a circular round's chord width off a wedge.
    Size(Size),
}

impl fmt::Display for NoIdentityCause {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Section(section) => write!(f, "a {section} section's offset is not that section"),
            Self::Size(_) => f.write_str("the size's offset is not a size of that blend"),
        }
    }
}

/// Why a blend has no blend for its offset by a distance ([`Blend::offset`]).
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum OffsetBlendError {
    /// The distance is not finite.
    NotFinite {
        /// The value.
        value: f64,
    },
    /// The offset is no blend of this section and size on the offset supports.
    NoIdentity {
        /// What stands in the way.
        cause: NoIdentityCause,
    },
    /// The offset's radius would be zero or less.
    Collapses {
        /// The radius the offset would have.
        radius: f64,
        /// The signed distance at which the radius is zero: an offset of this distance or
        /// beyond collapses, and one short of it does not.
        at: f64,
    },
    /// A support's offset fails.
    Support {
        /// Which support, `0` or `1`.
        support: usize,
        /// Why.
        cause: OffsetError,
    },
    /// A support's offset moves its parameters and its rail is not a line.
    RailNotMapped {
        /// Which support, `0` or `1`.
        support: usize,
    },
}

impl OffsetBlendError {
    /// The cause's kind: [`ErrorKind::Unsupported`] where no identity holds or a rail is not
    /// mapped, the support's own kind for a support's failure, else [`ErrorKind::Refused`].
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::NotFinite { .. } | Self::Collapses { .. } => ErrorKind::Refused,
            Self::NoIdentity { .. } | Self::RailNotMapped { .. } => ErrorKind::Unsupported,
            Self::Support { cause, .. } => cause.kind(),
        }
    }

    /// The cause's stable name (62 D6).
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::NotFinite { .. } => "blend_offset_not_finite",
            Self::NoIdentity { .. } => "blend_offset_no_identity",
            Self::Collapses { .. } => "blend_offset_collapses",
            Self::Support { .. } => "blend_offset_support",
            Self::RailNotMapped { .. } => "blend_offset_rail_not_mapped",
        }
    }
}

impl fmt::Display for OffsetBlendError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NotFinite { value } => write!(f, "offset distance {value} is not finite"),
            Self::NoIdentity { cause } => {
                write!(
                    f,
                    "the blend's offset is no blend on the offset supports ({cause})"
                )
            }
            Self::Collapses { radius, at } => write!(
                f,
                "the offset blend's radius would be {radius} (zero at a distance of {at})"
            ),
            Self::Support { support, cause } => {
                write!(f, "support {support} has no offset: {cause}")
            }
            Self::RailNotMapped { support } => write!(
                f,
                "support {support}'s offset moves its parameters and its rail is not a line"
            ),
        }
    }
}

impl std::error::Error for OffsetBlendError {}
