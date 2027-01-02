// Written for solidcorex. Apache-2.0.
//! The seam step of [`shell`](crate::shell) and [`offset_sheet`](crate::offset_sheet)
//! (research 80 `SE1b`, the seam proposal researched by N3MI; the pin's `shell_seams`).
//!
//! Before the faces are offset, each face that wraps about its axis has its seam turned
//! clear of its own loops ([`Region::Loops`]): a hole whose offset would cross the seam
//! then offsets inside one period of the face. After the operation the faces it kept turn
//! back ([`turn_back`]); the faces it made keep the turned seam.
//!
//! A shell refused where a wrapping face's seam may be the cause (its end passed on its rim,
//! or faces that no longer close or an edge with no section on such a face) is tried once more
//! from the input body with the seams turned clear of the rims' features too
//! ([`clear_features`], the pin's `Clearance::Features`): a notch beside the seam would
//! otherwise put the seam's end on the notch's offset floor, and a seam that ends on the
//! notch's dip leaves a vertex there whose offset may not exist (#24728). The retry runs only
//! where it moved an end of such a face's seam.
//!
//! A face the step cannot place or turn (no gap, a pole or apex the bound does not clear, a
//! rim of several edges the seam does not end between two arcs of) is left on its input
//! seam: the operation then runs on it as it did before the step, and any refusal is the
//! operation's own.

use scx_brep::op::{Cx, Done};
use scx_brep::seam::{Region, SeamRoom, Turned, or_left, seam_room, turn_back, turn_seam};
use scx_brep::{Brep, Changes, Face, FaceId};
use scx_local::LocalError;
use scx_surface::Surface;

/// A body with its wrapping faces' seams turned clear of their loops.
pub(crate) struct Cleared {
    /// The turned body.
    pub(crate) body: Brep,
    changes: Changes,
    turned: Vec<Turned>,
}

impl Cleared {
    /// The changes of the turn.
    pub(crate) const fn changes(&self) -> &Changes {
        &self.changes
    }

    /// Whether an end of `face`'s seam was moved along its rim or off a feature of it.
    pub(crate) fn moved_end(&self, face: FaceId) -> bool {
        self.turned.iter().any(|t| t.slid() && t.face() == face)
    }
}

/// Whether `face` lies on a surface a rotation turns and wraps about its axis: one of its
/// edges bounds it twice (its seam).
pub(crate) fn wraps(face: Face<'_>) -> bool {
    if !matches!(
        face.surface(),
        Surface::Cylinder(_) | Surface::Cone(_) | Surface::Sphere(_) | Surface::Torus(_)
    ) {
        return false;
    }
    let mut seen = Vec::new();
    for u in face.record().loops.iter().flat_map(|l| l.uses.iter()) {
        if seen.contains(&u.edge) {
            return true;
        }
        seen.push(u.edge);
    }
    false
}

/// `body` with the seam of every wrapping face turned clear of the face's loops, where one
/// is to turn; `None` where none is (the operation runs on `body`).
pub(crate) fn clear(body: &Brep, cx: &Cx<'_>) -> Option<Cleared> {
    clear_of(body, &Region::Loops, cx)
}

/// [`clear`], with the seams that end on a rim broken by other edges turned clear of those
/// too; `None` where no such seam turns, so where the body would be [`clear`]'s again.
pub(crate) fn clear_features(body: &Brep, cx: &Cx<'_>) -> Option<Cleared> {
    clear_of(body, &Region::Features, cx).filter(|c| c.turned.iter().any(Turned::slid))
}

/// `body` with the sphere faces whose rims run round another axis placed about it
/// ([`scx_local::poles_off_rims`], the pin's `Clearance::SpherePoles`), and every other
/// wrapping face's seam turned clear of its loops and its rims' features, as the pin turns them
/// beside a placed sphere (`seams_clear_of_loops`); `None` where no sphere is placed. The placed
/// spheres are not put back (the pin's too: put back, the poles would be on the rim again);
/// the other faces kept turn back as after [`clear_features`].
///
/// # Errors
///
/// As [`scx_local::poles_off_rims`].
pub(crate) fn poles_placed(body: &Brep, cx: &Cx<'_>) -> Result<Option<Cleared>, LocalError> {
    let Some((placed, changes, faces)) = scx_local::poles_off_rims(body, cx)? else {
        return Ok(None);
    };
    let Some(more) = clear_skipping(&placed, &Region::Features, &faces, cx) else {
        return Ok(Some(Cleared {
            body: placed,
            changes,
            turned: Vec::new(),
        }));
    };
    Ok(Some(Cleared {
        changes: changes.then(more.changes, &more.body, |o| o),
        body: more.body,
        turned: more.turned,
    }))
}

fn clear_of(body: &Brep, region: &Region, cx: &Cx<'_>) -> Option<Cleared> {
    clear_skipping(body, region, &[], cx)
}

/// [`clear_of`], the faces `skip` left as they are.
fn clear_skipping(body: &Brep, region: &Region, skip: &[FaceId], cx: &Cx<'_>) -> Option<Cleared> {
    let mut draft = None;
    let mut turned = Vec::new();
    for f in body.faces() {
        if !wraps(f) || skip.contains(&f.id()) {
            continue;
        }
        let Ok(room @ SeamRoom::Turn { .. }) = or_left(seam_room(body, f.id(), region), cx.trace)
        else {
            continue;
        };
        // A refused turn leaves the draft as it was: the face keeps its input seam.
        if let Ok(t) = or_left(
            turn_seam(
                draft.get_or_insert_with(|| body.edit()),
                f.id(),
                &room,
                cx.doc,
            ),
            cx.trace,
        ) {
            turned.push(t);
        }
    }
    if turned.is_empty() {
        return None;
    }
    let (body, changes) = draft?.finish(cx.doc).ok()?;
    Some(Cleared {
        body,
        changes,
        turned,
    })
}

/// `done`, the operation on `cleared`'s body, with the faces it kept turned back to their
/// input seams, and its changes composed with the turn's and the turn back's.
pub(crate) fn back<C>(cleared: Cleared, done: Done<C>, cx: &Cx<'_>) -> Done<C> {
    let Done {
        body,
        changes,
        report,
    } = done;
    let changes = cleared.changes.then(changes, &body, |o| o);
    let mut draft = body.edit();
    // A face the writer refuses on its input surface keeps the turned seam, as one the
    // operation changed does.
    if !turn_back(&mut draft, &cleared.turned, cx.doc).is_ok_and(|b| !b.back.is_empty()) {
        return Done::new(body, changes, report);
    }
    match draft.finish(cx.doc) {
        Ok((made, more)) => {
            let changes = changes.then(more, &made, |o| o);
            Done::new(made, changes, report)
        }
        Err(_) => Done::new(body, changes, report),
    }
}
