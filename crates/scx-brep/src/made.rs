// Written for solidcorex. Apache-2.0.
//! Where each face was made on its surface ([`MadeOver`], row PF4971), kept at a draft's
//! finish.
//!
//! The pin's analytic surfaces carry a domain: the box of the face they were created for (a
//! block's side), which stays as the face is cut down (its edges rounded), and its extension
//! grows from it (`SmFeatureExecutive::ExtSurfaceRebuild`, `extended_sides` over every side).
//! scx's analytic surfaces have none, so the face keeps it: a face the draft started with and
//! wrote, still on the same analytic surface, keeps the box it already kept, or else takes
//! its region before the write ([`FaceRecord::uv_extent`] of the record as it was); each
//! piece of its split on that surface likewise (the pin's pieces share the surface), and a face
//! the draft made whose one origin is such a face, on its surface (a Boolean's rebuild of a
//! kept face, rows PF5781, PF5782). A Boolean's piece of its second operand's face is on no face
//! the draft started with: the Boolean gives it its box itself ([`FaceRecord::made_on`], row
//! PF12617), so a body united with a block is the same body whichever of the two is named first.
//! A turned seam puts the face on a turned surface, and the box is turned with it
//! ([`crate::seam::turn_seam`]). Any other face the draft made keeps none until a later draft
//! writes it.

use std::collections::BTreeMap;
use std::sync::Arc;

use scx_curve::CurveError;
use scx_num::budget::Stopped;
use scx_num::extent2d::Extent2d;

use crate::changes::{Changes, Origin};
use crate::check::uses_in;
use crate::finish::FinishCause;
use crate::id::FaceId;
use crate::paying::Purse;
use crate::record::{FaceRecord, MadeOver};
use crate::tables::Tables;

/// Each written face's [`MadeOver`] to keep in `t` (module docs), by the face it goes on: `written`
/// holds the records as they were of the faces the draft started with and wrote, `changes` the
/// draft's splits. `t` is only read, so that the draft stays whole where `purse` ends the work; the
/// copies [`carry`] makes of the faces' uses are paid for here.
///
/// # Errors
///
/// Of the budget and the stop of `purse`.
pub(crate) fn kept(
    t: &Tables,
    written: &[(FaceId, Arc<FaceRecord>)],
    changes: &Changes,
    purse: &mut Purse<'_>,
) -> Result<BTreeMap<FaceId, Arc<MadeOver>>, FinishCause> {
    let mut out: BTreeMap<FaceId, Arc<MadeOver>> = BTreeMap::new();
    // The record `f` of `old`'s surface that keeps no box yet.
    let wants = |f: FaceId, old: &FaceRecord, out: &BTreeMap<FaceId, Arc<MadeOver>>| {
        t.faces
            .get(f)
            .filter(|rec| {
                rec.surface == old.surface && rec.made_box().is_none() && !out.contains_key(&f)
            })
            .map(|rec| rec.surface.clone())
    };
    for (id, old) in written {
        // the analytic kinds' extension grows from a box
        if !old.surface.is_analytic() {
            continue;
        }
        // The box, found once for the face and its pieces.
        let mut uv = None;
        let pieces = changes.faces.split_of(*id).map(|s| s.pieces.as_slice());
        purse.record::<FinishCause>(|| pieces.map_or(0, <[_]>::len))?;
        for &f in core::iter::once(id).chain(pieces.into_iter().flatten()) {
            let Some(surface) = wants(f, old, &out) else {
                continue;
            };
            if uv.is_none() {
                uv = made_for_pieces(old, purse)?;
            }
            let Some(uv) = uv else {
                break;
            };
            purse.pass::<FinishCause>(|| t.faces.get(f).map_or(0, |r| uses_in(r)))?;
            out.insert(f, Arc::new(MadeOver::new(surface, uv)));
        }
    }
    // A face the draft made as a piece of one face it started with and wrote, still on that
    // face's surface, keeps its box as a piece of a split does: a Boolean builds each kept face
    // of its first operand anew, naming the old face its one origin, and the pin's piece is on
    // the old face's surface, domain and all (rows PF5781, PF5782).
    purse.pass::<FinishCause>(|| written.len() + changes.faces.created.len())?;
    let old: BTreeMap<FaceId, &Arc<FaceRecord>> = written.iter().map(|(id, r)| (*id, r)).collect();
    for (f, origins) in &changes.faces.created {
        purse.look()?;
        let [Origin::Face(from)] = origins.as_slice() else {
            continue;
        };
        let Some(&old) = old.get(from) else {
            continue;
        };
        if !old.surface.is_analytic() {
            continue;
        }
        let Some(surface) = wants(*f, old, &out) else {
            continue;
        };
        let Some(uv) = made_for_pieces(old, purse)? else {
            continue;
        };
        purse.pass::<FinishCause>(|| t.faces.get(*f).map_or(0, |r| uses_in(r)))?;
        out.insert(*f, Arc::new(MadeOver::new(surface, uv)));
    }
    Ok(out)
}

/// Writes what [`kept`] found.
pub(crate) fn carry(t: &mut Tables, kept: BTreeMap<FaceId, Arc<MadeOver>>) {
    for (f, made) in kept {
        if let Some(rec) = t.faces.get_mut(f) {
            Arc::make_mut(rec).made_over = Some(made);
        }
    }
}

/// [`FaceRecord::made_for_pieces`], the face's boundary and the search for its region paid for where
/// somebody pays, as much where they were read before.
fn made_for_pieces(
    old: &FaceRecord,
    purse: &mut Purse<'_>,
) -> Result<Option<Extent2d>, FinishCause> {
    let Some((budget, stop)) = purse.both() else {
        return Ok(old.made_for_pieces());
    };
    let found = if old.surface.is_analytic() && old.made_box().is_none() {
        old.region_within(budget, stop)
            .and_then(|()| old.made_for_pieces_within(budget, stop))
    } else {
        old.made_for_pieces_within(budget, stop)
    };
    found.map_err(|e| match e {
        CurveError::Exhausted(e) => FinishCause::Exhausted(e),
        // the one other error it gives
        _ => FinishCause::Stopped(Stopped),
    })
}
