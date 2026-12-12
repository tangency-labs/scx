// Written for solidcorex. Apache-2.0.
//! SolidCraft's folding form wall (row PF3139; SolidCraft's
//! `eval::form_offset::tests::a_wall_that_folds_says_which_fit_of_the_form_it_was_and_keeps_its_code`):
//! a closed body of six faces whose face 0 is a 19 x 19 bicubic wall, shelled inward with no
//! face open under `Proofs::Prove`, as SolidCraft asks it: first 12 mm, then 0.95 of the room
//! the first refusal names.

#![allow(clippy::unwrap_used, clippy::panic)]

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::units::Length;
use scx_offset::{Join, OffsetError, OffsetFacesError, OffsetSurfaceError, shell};
use scx_surface::{OffsetError as SurfaceOffsetError, ProceduralError};

fn wall(doc: Document) -> Brep {
    scx_record::read_text(
        include_str!("data/folding_form_wall.scx.txt"),
        &doc,
        scx_record::Limits::default(),
    )
    .unwrap()
}

/// The shell of the wall by `by` mm under `Proofs::Prove` (no time asserted: the test runner
/// times each call).
fn shelled(by: f64) -> Result<Brep, OffsetError> {
    let doc = Document::default();
    let body = wall(doc);
    let settings = Settings::new().with_proofs(Proofs::Prove);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    shell(&body, &[], Length::from_mm(by), Join::Extend, &mut cx).map(|d| d.body)
}

/// SolidCraft's first ask: 12 mm inward is more than the wall's room, the least radius of
/// curvature on the inward side of face 0 (the pin's room, 7.184398, too).
#[test]
fn twelve_millimetres_in_is_too_thin_a_wall() {
    let e = shelled(-12.0).unwrap_err();
    assert!(
        matches!(e, OffsetError::WallTooThin { room, .. } if (room.mm() - 7.184_398).abs() < 1e-5),
        "{e:?}"
    );
}

/// SolidCraft's second ask, 0.95 of that room: the face's own offset is clear of folds, but
/// the pin's Ruled continuation of the wall, which the meets need far past two of its sides,
/// turns back on itself there (its normal flips across a curve near `v = 0.04`), so the
/// offset is not defined over the fit's box. It is refused by that cause before any fit
/// (row PF3139: `ProceduralError::Unbounded`, the cause the fit would at last have ended
/// with), where the certified fit ran past 300 s. The pin refuses too, after 14 s:
/// its certified normal query reads no offset surface.
#[test]
fn ninety_five_hundredths_of_the_room_is_refused_where_the_continuation_turns_back() {
    let e = shelled(-6.825_178).unwrap_err();
    let OffsetError::Faces(OffsetFacesError::Face { face, cause }) = &e else {
        panic!("{e:?}");
    };
    assert_eq!(*face, FaceId::from_raw(0), "{e:?}");
    let OffsetSurfaceError::Surface(SurfaceOffsetError::Definition(ProceduralError::Unbounded {
        cell,
    })) = cause
    else {
        panic!("{e:?}");
    };
    // Not within the face's own box, [0, 1] x [0, 1].
    let (lo, hi) = (cell.min(), cell.max());
    assert!(
        !(lo.x >= 0.0 && lo.y >= 0.0 && hi.x <= 1.0 && hi.y <= 1.0),
        "{cell:?}"
    );
}
