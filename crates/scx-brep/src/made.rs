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

use crate::changes::{Changes, Origin};
use crate::id::FaceId;
use crate::record::{FaceRecord, MadeOver};
use crate::tables::Tables;

/// Keeps each written face's [`MadeOver`] in `t` (module docs): `written` holds the records
/// as they were of the faces the draft started with and wrote, `changes` the draft's splits.
pub(crate) fn carry(t: &mut Tables, written: &[(FaceId, Arc<FaceRecord>)], changes: &Changes) {
    for (id, old) in written {
        // the analytic kinds' extension grows from a box
        if !old.surface.is_analytic() {
            continue;
        }
        // The box, found once for the face and its pieces.
        let mut uv = None;
        let pieces = changes.faces.split_of(*id).map(|s| s.pieces.as_slice());
        for &f in core::iter::once(id).chain(pieces.into_iter().flatten()) {
            let Some(rec) = t.faces.get_mut(f) else {
                continue;
            };
            if rec.surface != old.surface || rec.made_box().is_some() {
                continue;
            }
            if uv.is_none() {
                uv = old.made_for_pieces();
            }
            let Some(uv) = uv else {
                break;
            };
            let surface = rec.surface.clone();
            Arc::make_mut(rec).made_over = Some(Arc::new(MadeOver::new(surface, uv)));
        }
    }
    // A face the draft made as a piece of one face it started with and wrote, still on that
    // face's surface, keeps its box as a piece of a split does: a Boolean builds each kept face
    // of its first operand anew, naming the old face its one origin, and the pin's piece is on
    // the old face's surface, domain and all (rows PF5781, PF5782).
    let old: BTreeMap<FaceId, &Arc<FaceRecord>> = written.iter().map(|(id, r)| (*id, r)).collect();
    for (f, origins) in &changes.faces.created {
        let [Origin::Face(from)] = origins.as_slice() else {
            continue;
        };
        let Some(&old) = old.get(from) else {
            continue;
        };
        if !old.surface.is_analytic() {
            continue;
        }
        let Some(rec) = t.faces.get_mut(*f) else {
            continue;
        };
        if rec.surface != old.surface || rec.made_box().is_some() {
            continue;
        }
        let Some(uv) = old.made_for_pieces() else {
            continue;
        };
        let surface = rec.surface.clone();
        Arc::make_mut(rec).made_over = Some(Arc::new(MadeOver::new(surface, uv)));
    }
}
