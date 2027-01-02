// Written for solidcorex. Apache-2.0.
//! The largest move a refusal names where a wall ends before the moved face
//! ([`GapCause::WallEnds`]), checked by making it.
//!
//! Where the wall's own curve ends is read from the curve before anything is moved, and that says nothing of the rest of
//! the body. So the move that is named is made first, and a thousandth or a few less where it isn't made; none is named
//! where none of these is.

use scx_brep::op::{Cx, Done};
use scx_brep::{Brep, FaceId};
use scx_num::units::Length;
use scx_surface::Surface;

use super::Motion;
use crate::{GapCause, LocalError, LocalRefusal, ReplaceRefusal};

/// How much less than the curve reaches is tried, in thousandths of a millimetre.
const LESS: [u32; 4] = [0, 1, 4, 16];

/// The moved face and the largest move that `e` names, where it says that a wall ends.
const fn named(e: &mut LocalError) -> Option<(FaceId, &mut Option<u32>)> {
    let LocalError::Refused(LocalRefusal::Replace(ReplaceRefusal::GapDoesNotClose {
        cause: GapCause::WallEnds { moved, most, .. },
        ..
    })) = e
    else {
        return None;
    };
    Some((*moved, most))
}

/// Checks the largest move that `e` names, the error of an operation that began with `before` units charged
/// ([`Scratch::charged`](scx_brep::op::Scratch::charged)): `make` makes the operation again with the face moved by no more than
/// the millimetres given. What is made is dropped. The name is taken off where nothing is made.
///
/// The tries share what the operation left of its budget, and their work is noted as unreported.
pub fn checked<K>(
    e: &mut LocalError,
    before: u64,
    cx: &mut Cx<'_>,
    mut make: impl FnMut(FaceId, f64, &mut Cx<'_>) -> Option<Done<K>>,
) {
    let Some((face, most)) = named(e) else {
        return;
    };
    let Some(reach) = most.take() else {
        return;
    };
    let mut budget = cx.settings.budget();
    let spent = cx.scratch.charged().saturating_sub(before);
    if budget.charge(spent).is_err() {
        return;
    }
    *most = first_made(reach, |by| {
        if cx.stop.is_set() {
            return false;
        }
        let mm = f64::from(by) / 1000.0;
        let made = cx.metered(&mut budget, |cx| make(face, mm, cx));
        if let Some(done) = &made {
            cx.scratch.note_unreported(done.report.work);
        }
        made.is_some()
    });
}

/// `reach`, or the first number a little under it ([`LESS`]), that is `made`.
fn first_made(reach: u32, mut made: impl FnMut(u32) -> bool) -> Option<u32> {
    (LESS.iter())
        .filter_map(|less| reach.checked_sub(*less))
        .filter(|by| *by > 0)
        .find(|by| made(*by))
}

/// `by` the same way, but no farther than `most` millimetres along the normal of the flat face `face`; `None` where it turns
/// the face or moves it along itself.
#[must_use]
pub fn shortened(by: Motion, body: &Brep, face: FaceId, most: f64) -> Option<Motion> {
    if let Motion::Offset(d) = by {
        return Some(Motion::Offset(Length::from_mm(most.copysign(d.mm()))));
    }
    let t = by.translation()?;
    let Surface::Plane(p) = body.face(face)?.surface() else {
        return None;
    };
    let along = t.dot(p.frame().z().as_vec()).abs();
    (along > most).then(|| Motion::Translate(t * (most / along)))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The move named is one that was made; where none is, none is named.
    #[test]
    fn only_a_move_that_is_made_is_named() {
        let left = |reach: u32, makes: u32| {
            let mut tried = 0;
            let named = first_made(reach, |by| {
                tried += 1;
                by <= makes
            });
            (named, tried)
        };
        assert_eq!(left(6597, u32::MAX), (Some(6597), 1));
        assert_eq!(left(6597, 6594), (Some(6593), 3));
        assert_eq!(left(6597, 100), (None, 4));
        assert_eq!(left(3, 0), (None, 2));
    }
}
