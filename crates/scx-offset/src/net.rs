// Written for solidcorex. Apache-2.0.
//! The net that stands in for an offset surface where a form has no offset kind (research 80
//! row OF7, the pin's `certified_offset_net`): an export to a format with no offset surface,
//! a shell's or thicken's face put on a B-spline.
//!
//! A [`Definition::Offset`] already carries its net and the certified bound of that net's gap
//! from the definition ([`Offset::net`], [`Offset::bound`]), so the front is a read where that
//! bound meets the caller's tolerance, and a refit of the same offset at the tolerance
//! where it does not.

use std::sync::Arc;

use core::fmt;

use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::extent2d::Extent2d;
use scx_num::units::Length;
use scx_surface::{Definition, Offset, OffsetProof, ProceduralError, Surface};

/// An offset surface's stand-in net.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub struct OffsetNet {
    /// The net, a [`Surface::Nurbs`] on the offset's own parameters: at every `uv` of
    /// [`OffsetNet::over`] it is within [`OffsetNet::bound`] of the offset surface's point.
    pub net: Surface,
    /// The certified bound of the net's gap from the offset surface at the same `uv`, mm:
    /// at most the tolerance asked.
    pub bound: f64,
    /// The box of the offset's parameters the net covers.
    pub over: Extent2d,
}

/// Why an offset surface has no net within a tolerance ([`certified_offset_net`]).
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum OffsetNetError {
    /// The tolerance is not finite and above zero.
    NotTolerance {
        /// The value.
        tolerance: f64,
    },
    /// The offset is placed or run backwards in a direction (its surface was transformed or
    /// reversed), and its net is looser than the tolerance: the refit of a moved offset is
    /// not built (Unsupported).
    Placed,
    /// The offset's net, as recorded or refitted, has no certificate that the offset is free
    /// of folds over its box, or its bound is past the tolerance.
    NotCertified {
        /// What was proved.
        proof: OffsetProof,
        /// The bound the net has, mm.
        bound: f64,
    },
    /// The refit refused ([`Offset::new`]): a fold, a pole, the budget, the stop.
    Refit(ProceduralError),
}

impl OffsetNetError {
    /// The cause's kind.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::NotTolerance { .. } => ErrorKind::Refused,
            Self::Placed => ErrorKind::Unsupported,
            Self::NotCertified { .. } => ErrorKind::Exhausted,
            Self::Refit(e) => e.kind(),
        }
    }

    /// The cause's stable name (62 D6).
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::NotTolerance { .. } => "offset_net_not_tolerance",
            Self::Placed => "offset_net_placed",
            Self::NotCertified { .. } => "offset_net_not_certified",
            Self::Refit(_) => "offset_net_refit",
        }
    }
}

impl fmt::Display for OffsetNetError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NotTolerance { tolerance } => {
                write!(f, "the tolerance {tolerance} is not finite and above zero")
            }
            Self::Placed => f.write_str("a placed or reversed offset is not refitted"),
            Self::NotCertified { bound, .. } => {
                write!(
                    f,
                    "no net is fitted within the tolerance (reported error bound {bound})"
                )
            }
            Self::Refit(_) => f.write_str("the offset could not be refitted"),
        }
    }
}

impl std::error::Error for OffsetNetError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Refit(e) => Some(e),
            _ => None,
        }
    }
}

/// The B-spline net that stands in for `surface`, an offset ([`Definition::Offset`]), within
/// `tolerance` of it at every parameter of the offset's box, with the certified bound of that
/// gap. `Ok(None)` for a surface that is not an offset.
///
/// The offset's own net is used where its bound is within `tolerance` and its fold check
/// is certified: a read, no work. Otherwise the same offset (its base, distance and box) is
/// built again at `tolerance` ([`Offset::new`]), charging `budget`. A closed-form offset (a
/// plane, cylinder, cone, sphere or torus) is not an [`Definition::Offset`] and has no net
/// here: it is its own exact form. The bound is from the offset as defined: a base with a pole read
/// by estimate alone defines one that owes it, which [`Surface::rests_on`] says of `surface`.
///
/// # Errors
///
/// [`OffsetNetError::NotTolerance`]; [`OffsetNetError::Placed`] where a transformed or
/// reversed offset's net is looser than `tolerance`; [`OffsetNetError::Refit`] with
/// [`Offset::new`]'s refusal; [`OffsetNetError::NotCertified`] where the refit is not
/// certified within `tolerance`.
pub fn certified_offset_net(
    surface: &Surface,
    tolerance: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<OffsetNet>, OffsetNetError> {
    let Surface::Procedural(p) = surface else {
        return Ok(None);
    };
    let Definition::Offset(o) = p.definition() else {
        return Ok(None);
    };
    if !(tolerance.is_finite() && tolerance > 0.0) {
        return Err(OffsetNetError::NotTolerance { tolerance });
    }
    if o.proof().is_certified() && o.bound() <= tolerance {
        return Ok(Some(net_of(o, o.bound())));
    }
    if *o.place() != scx_num::math::Affine::IDENTITY || o.flip() != [false, false] {
        return Err(OffsetNetError::Placed);
    }
    let again = Offset::new(
        o.base().clone(),
        Length::from_mm(o.distance().mm()),
        o.over(),
        tolerance,
        budget,
        stop,
    )
    .map_err(OffsetNetError::Refit)?;
    if again.proof().is_certified() && again.bound() <= tolerance {
        Ok(Some(net_of(&again, again.bound())))
    } else {
        Err(OffsetNetError::NotCertified {
            proof: again.proof(),
            bound: again.bound(),
        })
    }
}

fn net_of(o: &Offset, bound: f64) -> OffsetNet {
    OffsetNet {
        net: Surface::Nurbs(Arc::clone(o.shared_net())),
        bound,
        over: o.over(),
    }
}
