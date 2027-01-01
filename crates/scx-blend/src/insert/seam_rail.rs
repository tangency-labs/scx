// Written for solidcorex. Apache-2.0.
//! A new rail as a seam of its support reads it: what is known of how far the rail stands from its
//! pcurve on the support. Both readers of a seam ([`super::seam_exit`], [`super::seam_foot`]) take
//! it from here, so that neither takes a gap nobody measured for one proved to be nothing.

use super::FaceRail;
use crate::geom::BlendFace;
use scx_brep::seam::{Bound, Met, OnWall, SeamPiece, Unread};
use scx_num::budget::{Budget, Stop};

/// Rail `r` of `f` on its support, with what its bound says of its gap there. No end of it is a
/// vertex of the seam yet.
pub(super) fn on_wall<'r>(f: &BlendFace, r: &'r FaceRail) -> OnWall<'r> {
    OnWall {
        curve: r.curve(),
        pcurve: r.on_support(),
        over: r.over(),
        gap: stated(r, f.sampled().is_some(), f.exact().is_some()),
        held: [None; 2],
    }
}

/// What the bound of `r` says, on a face that is `sampled` or an `exact` round. A closed form's 0 on a
/// net is no measure ([`FaceRail::bound`]): the curve may stand off it by up to the approximation
/// tolerance, and the insert measures it only once the edges are made.
fn stated(r: &FaceRail, sampled: bool, exact: bool) -> Bound {
    match r.bound() {
        None => Bound::Unknown,
        Some(b) if sampled => Bound::Sampled(b),
        Some(b) if b == 0.0 && r.closed_form() && !exact => Bound::Unknown,
        Some(b) => Bound::Proved(b),
    }
}

/// `rail` read against `piece` once more, with its gap measured by proof and written into it. `None`
/// where no gap is proved.
///
/// # Errors
///
/// [`Unread`] where the budget ran out, or it was asked to stop.
pub(super) fn measured(
    piece: &SeamPiece,
    rail: &mut OnWall<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Met>, Unread> {
    let Some(gap) = piece.gap_of(rail, budget, stop)? else {
        return Ok(None);
    };
    rail.gap = Bound::Proved(gap);
    piece.meets(rail, budget, stop).map(Some)
}

#[cfg(test)]
#[path = "seam_rail/tests.rs"]
pub(super) mod tests;
