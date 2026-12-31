// Written for solidcorex. Apache-2.0.
//! solidcorex layer 4: surface-surface intersection (research 63 §5, research 73).
//!
//! - [`analytic`]: the closed forms. [`analytic::intersect`] takes any pair of
//!   [`Surface`](scx_surface::Surface)s over their extents and answers
//!   [`Closed::Solved`](scx_surface::Closed) with the exact curves, or
//!   [`Closed::General`](scx_surface::Closed) when the pair has no closed form here and the
//!   general intersector must answer. [`analytic::section_by_plane`] is the plane section of
//!   every analytic kind (63 SS5).
//! - [`general`]: the general intersector (research 73, step 5), for the pairs the closed
//!   forms answer `General` for. [`general::intersect`] answers [`general::Traced`]
//!   (branches, nodes, touches) or a typed [`SsiError`].
//! - [`intersect`]: both in order, closed forms first.
//! - [`views`]: the curves seen in two views, where their extrusions meet (row `IN4`).
//!
//! A solved answer is final, an empty one included: there is no grid search behind it
//! (04, research 68).
//!
//! # Uv curves
//!
//! A closed-form answer carries the 3D curves only. The uv curve of a section piece on
//! either surface is `scx_surface::pcurve_of(&piece.curve, surface, piece.span, tol)` (63
//! D10, §4.11: the curve's own parameter, an angle-direction uv kind where the surface's uv
//! is an angle), called by whoever needs it; nothing here builds one. A traced branch
//! carries its pcurves (73 §4.7b).

#![cfg_attr(not(test), deny(clippy::let_underscore_must_use))]

pub mod analytic;
mod error;
pub mod general;
mod one_place;
pub mod two_point;
pub mod views;

pub use error::{Refusal, SingularKind, SsiError};

use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::units::{Accuracy, Length, Resolution, coincident};
use scx_num::vector3d::Point3;
use scx_surface::{Closed, Surface};

pub(crate) use one_place::one_place;

/// Where two surfaces meet within their extents: by a closed form, or traced by the
/// general method.
#[derive(Clone, Debug, PartialEq)]
pub enum Answer {
    /// The closed forms answered ([`analytic::intersect`]): exact curves and points.
    Closed(analytic::Intersection),
    /// The general method answered ([`general::intersect`]).
    Traced(general::Traced),
}

/// Where `a` over `ae` meets `b` over `be` (73 §4.11): [`analytic::intersect`] first, and
/// [`general::intersect`] when it answers `General`. The arguments are theirs.
///
/// `stop` is looked at once before the closed forms, which charge nothing to `budget` and do not poll
/// it: what they take is bounded for one pair, not over many, so a caller of many looks between them.
/// The general method charges and polls as its docs say.
///
/// # Errors
///
/// [`SsiError::Stopped`] where `stop` is set; [`general::intersect`]'s, for a pair with no closed form; [`SsiError::Unresolved`] also where it
/// finds nothing for a wall and a plane along it that the closed form leaves open and does not prove
/// apart: the general method cuts a contact to the extents exactly, and one within the tolerance
/// of a side is lost there with no word (row PF6749).
pub fn intersect(
    a: &Surface,
    ae: &Extent2d,
    b: &Surface,
    be: &Extent2d,
    acc: [Accuracy; 2],
    res: Resolution,
    within: Length,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Answer, SsiError> {
    stop.check()?;
    if let Closed::Solved(i) = analytic::intersect(a, ae, b, be, acc, res) {
        return Ok(Answer::Closed(i));
    }
    let t = general::intersect(a, ae, b, be, acc, res, within, budget, stop)?;
    if let Some(&[p, q]) = left_open([a, b], [ae, be], acc, res, &t).first() {
        return Err(SsiError::Unresolved {
            at: p + (q - p) * 0.5,
            size: coincident(res, acc[0], acc[1]),
        });
    }
    Ok(Answer::Traced(t))
}

/// The rulings of a wall over which a pair may meet though the general method found nothing (`t`
/// holds nothing): those the closed form left open, a net that is an extrusion coming to a plane
/// along it within the coincidence. The general method cuts a contact to the extents exactly, and
/// one within the tolerance of a side is lost there with no word (row PF6749). Empty where `t`
/// holds anything, or the pair is no such pair or proved apart.
// perf: read only where nothing was found, for a net that is an extrusion and a plane along it.
fn left_open(
    pair: [&Surface; 2],
    extents: [&Extent2d; 2],
    acc: [Accuracy; 2],
    res: Resolution,
    t: &general::Traced,
) -> Vec<[Point3; 2]> {
    let nothing = t.branches.is_empty()
        && t.nodes.is_empty()
        && t.touches.is_empty()
        && t.coincident.is_empty()
        && t.strips.is_empty();
    if nothing {
        analytic::may_meet(pair, extents, coincident(res, acc[0], acc[1]))
    } else {
        Vec::new()
    }
}
