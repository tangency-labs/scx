// Written for solidcorex. Apache-2.0.
//! A face on a sphere or a torus turned over, and then its whole shell (scx#417).
//!
//! On such a surface a face's loop bounds a patch or, run the other way, all the rest. A face
//! that holds the rest, taken for the patch with a wrong sense, is turned over
//! ([`Note::TurnedFace`]). With the faces beside it that makes the patch side of the cut, every
//! face pointing inwards, so the shell is turned as well ([`Note::TurnedShell`]). What comes out
//! is closed and passes every check, and the two notes each read as a repair. So the pair has a
//! note of its own, [`Note::FaceAndShellTurned`], beside them. The seam pass settles the side
//! wherever the file shows it (`assemble::seam::beside`); this is for where it does not.
//!
//! It is no finding of the check's: the file contradicts itself, and the body may be the one meant
//! all the same. A ball cut flat whose sense is wrong, with its flat's sense and loop both wrong,
//! comes in right by the same two turns.
//!
//! What tells it from a repair is the faces that were not turned. In the wrong solid they end up
//! against the sense the file gives them: the flat of a ball cut flat, taken as the flat of the cap,
//! looks into the ball. Where the file runs the one loop the wrong way round and its sense is right,
//! as on a rod bent through patches of a torus, every other face keeps its sense, and there is no
//! such note. Nor is there where every face was turned over: turned with their shell, the faces all have
//! the sense the file gives them.
//!
//! A body sewn from faces built one by one is oriented by the stitch, which notes no shell: there
//! the faces alone tell.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{Brep, FaceId, FaceSide};
use scx_surface::Surface;

use crate::assemble::Assembled;
use crate::import::Note;
use crate::read::ImportedBody;

/// The notes for the faces of `body` on a sphere or a torus that were turned over with their
/// shells, in the file's order; `built` is the body made of it, `sewn` from its faces or not.
/// They come beside the notes of each turn.
pub(super) fn turned_sides(
    body: &ImportedBody,
    built: &Brep,
    sewn: bool,
    parts: &Assembled,
) -> Vec<Note> {
    let mut faces: BTreeSet<u64> = BTreeSet::new();
    let mut shells: BTreeSet<u64> = BTreeSet::new();
    for n in &parts.notes {
        match *n {
            Note::TurnedFace { face } => faces.insert(face),
            Note::TurnedShell { shell } => shells.insert(shell),
            _ => false,
        };
    }
    if faces.is_empty() || (shells.is_empty() && !sewn) {
        return Vec::new();
    }
    let mut at: BTreeMap<u64, Vec<FaceId>> = BTreeMap::new();
    for &(entity, face) in &parts.faces {
        at.entry(entity).or_default().push(face);
    }
    let natural: BTreeMap<u64, bool> = parts.natural.iter().copied().collect();
    let mut found = Vec::new();
    let mut said: BTreeSet<u64> = BTreeSet::new();
    for s in &body.shells {
        if !(sewn || shells.contains(&s.entity)) {
            continue;
        }
        let turned: Vec<u64> = s
            .faces
            .iter()
            .filter(|f| faces.contains(&f.entity))
            .map(|f| f.entity)
            .filter(|e| {
                at.get(e)
                    .is_some_and(|ids| ids.iter().any(|&id| on_closed(built, id)))
            })
            .collect();
        let against = s
            .faces
            .iter()
            .filter(|f| !faces.contains(&f.entity))
            .filter_map(|f| Some((at.get(&f.entity)?, *natural.get(&f.entity)?)))
            .any(|(ids, natural)| {
                ids.iter()
                    .any(|&id| looks_inwards(built, id, natural != s.reversed))
            });
        if turned.is_empty() || !against {
            continue;
        }
        for entity in turned {
            if said.insert(entity) {
                found.push(Note::FaceAndShellTurned { face: entity });
            }
        }
    }
    found
}

/// Whether `face` has the material of `built` on the side it looks to: its surface's natural
/// normal, or the other way.
pub(super) fn looks_inwards(built: &Brep, face: FaceId, natural: bool) -> bool {
    let to = if natural {
        FaceSide::Front
    } else {
        FaceSide::Back
    };
    built.face(face).is_some_and(|f| {
        let solid = |side| f.shell(side).region().is_solid();
        solid(to) && !solid(to.other())
    })
}

/// Whether `face` lies on a sphere or a torus, where a loop bounds a face run either way.
fn on_closed(built: &Brep, face: FaceId) -> bool {
    built
        .face(face)
        .is_some_and(|f| matches!(f.record().surface, Surface::Sphere(_) | Surface::Torus(_)))
}
