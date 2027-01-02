// Written for solidcorex. Apache-2.0.
//! The order the tangent contacts a piece would lose are slit in ([`super::slit`]).
//!
//! A touch may run over an edge that splits the other side's face, and then comes as several contacts
//! end to end, all inside one piece (#4718: a rod split across, with a level plate further on). One
//! slit hangs from the corner the touch leaves, the next from the first one's end. Slit in the
//! order of their faces, the far one would be a loop of its own, and the one between it and the
//! corner have both its ends on loops, which no slit has.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{EdgeId, Face, FaceId, VertexId};
use scx_num::budget::{Budget, Stop};
use scx_surface::Surface;

use super::step;
use crate::error::BooleanError;
use crate::geom::{Operands, Side};
use crate::imprint::Imprint;
use crate::reading::Readings;

/// A contact to slit: its edge, the piece across it, and that piece's operand face and side.
pub(super) struct Lost {
    pub(super) edge: EdgeId,
    pub(super) piece: FaceId,
    pub(super) of: FaceId,
    pub(super) side: Side,
    /// The faces that touch along it, `a`'s, then `b`'s: a section's pair, or the faces beside an
    /// edge that lies on a face, each with that face.
    pub(super) pairs: Vec<[FaceId; 2]>,
}

/// Whether `faces` (`a`'s, then `b`'s) touch exactly along a line or a circle
/// ([`crate::mouth::exact_line_touch`]), a NURBS face as the surface it is proved to be
/// ([`Readings::of`]) where that is within the rounding of a point's foot on it. Its work is a
/// closed form, and each NURBS face's reading, once.
fn exact(
    ops: Operands<'_>,
    read: &mut Readings,
    [a, b]: [FaceId; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let Some((fa, fb)) = ops.a.face(a).zip(ops.b.face(b)) else {
        return Ok(false);
    };
    let faces = [fa, fb];
    let mut on = |side: Side, f: Face<'_>| -> Result<Option<Surface>, BooleanError> {
        if !matches!(f.surface(), Surface::Nurbs(_)) {
            return Ok(Some(f.surface().clone()));
        }
        let Some([at, ..]) = f.bounding_box().map(|b| b.corners()) else {
            return Ok(None);
        };
        let room = crate::guard::feet_rounding(faces, at);
        let r = read.of(ops, side, f, budget, stop)?;
        Ok(r.filter(|r| r.gap <= room).map(|r| r.surface().clone()))
    };
    let (Some(sa), Some(sb)) = (on(Side::A, fa)?, on(Side::B, fb)?) else {
        return Ok(false);
    };
    Ok(crate::mouth::exact_line_touch(faces, [&sa, &sb]))
}

/// `lost` in the order to slit it: each contact after one that holds an end of it, where a piece's
/// boundary or another contact on the piece does; else as given. A contact two face pairs hold (a
/// face split along it) is slit once.
///
/// A piece with a contact that isn't exact keeps the order given, and with it the refusal it had: such
/// a contact stands off the piece by up to the resolution, so it need not join on to the piece's own
/// edges, and slit all the same it ran a second time beside one of them (a box leaned by 3e-7 and
/// 8e-6 above the plate).
///
/// Its work is a look at each contact's pairs, each NURBS face's reading ([`exact`]), a look at each
/// contact and one at each use of the pieces' loops, charged; none for a single contact.
///
/// # Errors
///
/// [`BooleanError::Exhausted`] and [`BooleanError::Cancelled`].
pub(super) fn ordered(
    ops: Operands<'_>,
    m: &Imprint,
    lost: Vec<Lost>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Lost>, BooleanError> {
    if lost.len() < 2 {
        return Ok(lost);
    }
    let (mut read, mut loose) = (Readings::default(), BTreeSet::new());
    for l in &lost {
        let mut any = false;
        for &pair in &l.pairs {
            step(budget, stop)?;
            any = any || exact(ops, &mut read, pair, budget, stop)?;
        }
        if !any {
            loose.insert(l.piece);
        }
    }
    let (mut out, mut lost): (Vec<Lost>, Vec<Lost>) =
        lost.into_iter().partition(|l| loose.contains(&l.piece));
    let mut seen = BTreeSet::new();
    lost.retain(|l| seen.insert((l.edge, l.piece)));
    let ends = |e: EdgeId| {
        m.draft
            .edge(e)
            .map(scx_brep::Edge::ends)
            .into_iter()
            .flatten()
    };
    // The contacts on each piece at each of their ends.
    let mut at: BTreeMap<(FaceId, VertexId), Vec<usize>> = BTreeMap::new();
    for (i, l) in lost.iter().enumerate() {
        step(budget, stop)?;
        for v in ends(l.edge) {
            at.entry((l.piece, v)).or_default().push(i);
        }
    }
    let mut ready: BTreeSet<usize> = BTreeSet::new();
    for p in lost.iter().map(|l| l.piece).collect::<BTreeSet<_>>() {
        for u in m.draft.face(p).into_iter().flat_map(Face::uses) {
            step(budget, stop)?;
            for v in ends(u.record().edge) {
                ready.extend(at.get(&(p, v)).into_iter().flatten());
            }
        }
    }
    let mut left: BTreeSet<usize> = (0..lost.len()).collect();
    let mut lost: Vec<Option<Lost>> = lost.into_iter().map(Some).collect();
    while let Some(i) = ready.pop_first().or_else(|| left.first().copied()) {
        step(budget, stop)?;
        if !left.remove(&i) {
            continue;
        }
        let Some(here) = lost.get_mut(i).and_then(Option::take) else {
            continue;
        };
        for v in ends(here.edge) {
            // Each end's contacts are made ready once.
            ready.extend(at.remove(&(here.piece, v)).into_iter().flatten());
        }
        out.push(here);
    }
    Ok(out)
}
