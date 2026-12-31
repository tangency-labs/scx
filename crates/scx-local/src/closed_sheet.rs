// Written for solidcorex. Apache-2.0.
//! An edit that needs a side of material, on a closed sheet that records what it encloses (a
//! solid's faces with its material taken out): [`with_sheet_filled`].

use scx_brep::Brep;
use scx_brep::op::{Cx, Done};
use scx_curve::CurveError;
use scx_num::budget::Budget;

use crate::error::{LocalDefect, LocalError};

/// Runs `op` on `body`; where `body` is a closed sheet in one piece that records the space it
/// encloses ([`Brep::enclosed_region`]), on that sheet with the space made material, which is empty
/// again in the result (D196's reading of such a sheet, row `PF11450`). So a face's outward side is
/// the one away from the enclosed space, whichever way its stored surface looks, and the result is
/// a closed sheet that records its inside.
///
/// Only the regions' kinds are written: every face, edge and vertex keeps its id on the way in and
/// out, so what `op` reports names the sheet's own. Any other body goes to `op` as it is, and so does
/// a sheet that does not finish as a solid. A body of one region beside the outside is charged for
/// what is read of it, which is nothing for a solid but the empty slots before its region; a body of
/// more regions, or of none, is charged nothing. Called within itself it does nothing more, as the body then
/// holds material.
///
/// # Errors
///
/// `op`'s; and `own` of a [`LocalError`] where the budget ends or the stop is set while the sheet is
/// read, or the result does not finish with its material taken out.
pub fn with_sheet_filled<K, E>(
    body: &Brep,
    cx: &mut Cx<'_>,
    own: impl Fn(LocalError) -> E,
    op: impl FnOnce(&Brep, &mut Cx<'_>) -> Result<Done<K>, E>,
) -> Result<Done<K>, E> {
    // (an open sheet has no region but the outside)
    if body.regions().len() != 2 || body.resolution() != cx.doc.resolution() {
        return op(body, cx);
    }
    let mut budget = cx.budget();
    let solid = filled(body, &mut budget, cx);
    let spent = budget.used();
    if spent == 0 && matches!(solid, Ok(None)) {
        return op(body, cx);
    }
    cx.scratch.note_charged(spent);
    let made = solid.map_err(&own).and_then(|solid| {
        let Some(solid) = solid else {
            return cx.metered(&mut budget, |cx| op(body, cx));
        };
        let mut done = cx.metered(&mut budget, |cx| op(&solid, cx))?;
        done.body = emptied(&done.body, cx).map_err(&own)?;
        Ok(done)
    });
    match made {
        Ok(mut done) => {
            done.report.work = done.report.work.saturating_add(spent);
            Ok(done)
        }
        Err(e) => {
            cx.scratch.note_unreported(spent);
            Err(e)
        }
    }
}

/// `sheet` with the space it encloses made material; `None` where it records none, or does not
/// finish so.
fn filled(sheet: &Brep, budget: &mut Budget, cx: &Cx<'_>) -> Result<Option<Brep>, LocalError> {
    let region = sheet.enclosed_region(|n| {
        cx.stop.check().map_err(|_| LocalError::Stopped)?;
        budget.charge(n as u64).map_err(CurveError::from)?;
        Ok::<(), LocalError>(())
    })?;
    let Some(region) = region else {
        return Ok(None);
    };
    let mut draft = sheet.edit();
    let Some(record) = draft.region_mut(region) else {
        return Ok(None);
    };
    record.solid = true;
    Ok(draft.finish(cx.doc).ok().map(|(solid, _)| solid))
}

/// `solid` with no material: its faces and what they part stay as they are, so no side is read again.
fn emptied(solid: &Brep, cx: &Cx<'_>) -> Result<Brep, LocalError> {
    let mut draft = solid.edit();
    for r in solid.regions().filter(|r| r.is_solid()) {
        if let Some(record) = draft.region_mut(r.id()) {
            record.solid = false;
        }
    }
    draft
        .finish_sides_carried(cx.doc, &[solid])
        .map(|(sheet, _)| sheet)
        .map_err(|un| LocalDefect::Finish(un.cause).into())
}
