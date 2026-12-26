// Written for solidcorex. Apache-2.0.
//! Whether the faces of a filled space cross each other (row PF6547). The sheets come as
//! separate bodies and only their rims are joined, so nothing says that two sheets on one solid
//! do not run through each other, nor that a sheet does not run into the solid it stands on: a
//! cube with a hood on its top and one from its bottom through the first would be one solid
//! counting the overlap twice, and a hood whose roof has a well down through the cube's top would
//! take the well's end out of the cube.
//!
//! So the faces are asked as they stand before the fill, those it removes among them: the
//! solid's face under a hood is what tells that the hood stays outside the solid.
//!
//! Faces of one connected set share edges, where their distance is nought, so
//! [`skin`](super::skin) cannot answer for all of them. The pairs are asked of
//! [`scx_check::faces_cross_pairs`], the full check's own test, which takes out what two faces
//! share. It proves in every mode; a pair it cannot settle leaves the space unfilled too.
//!
//! That test passes over faces that meet only on the boundary of one, and a sheet can enter the
//! solid just there: down through the edges round a face printed on the cube's top. So of a
//! sheet's face and a solid's of one set that share no edge it is asked as well whether they
//! touch where no vertex they share holds it ([`scx_check::faces_touch_pairs`], the check's test
//! of shells apart).

use std::collections::BTreeSet;

use scx_brep::op::Cx;
use scx_brep::{Brep, Entity, Face, FaceId};
use scx_check::{CheckError, Finding, Undecided};
use scx_num::budget::Budget;

use super::{is_sheet, lost, not_solid};
use crate::error::{NestingPending, SolidFault, StitchError, StitchUnsupported};
use crate::stitch::Build;

impl Build<'_> {
    // perf: the full check's crossing test on each pair of faces whose boxes meet, one of them
    // of a filled set, before the result is given, and whether a sheet's face touches a solid's
    // (row PF6547)
    /// Why the spaces of `body` may not be filled: two faces cross, or are not proved not to.
    /// `body` is the trial body, with every face the filling would remove, and `sets` are the
    /// faces of the connected sets with a space to fill. A pair is asked where one of the two is
    /// of `sets`, but for two faces one solid came with, which the stitch did not bring
    /// together. Faces that lie on each other over an area cross; in a line or a point they only
    /// touch, which is not settled between a sheet and a solid of `sets` where no edge or vertex
    /// they share holds it.
    pub(super) fn crossed(
        &self,
        body: &Brep,
        sets: &BTreeSet<FaceId>,
        cx: &Cx<'_>,
        budget: &mut Budget,
    ) -> Result<Option<StitchError>, StitchError> {
        let mut pairs = [BTreeSet::new(), BTreeSet::new()];
        for &a in sets {
            let f = body.face(a).ok_or_else(lost)?;
            let bx = f.bounding_box().ok_or_else(|| self.face_query(a))?;
            let sheet = is_sheet(&self.draft, a)?;
            let own = (!sheet).then(|| self.name_face(a).0);
            for b in body.faces_meeting(bx).map(Face::id) {
                budget.charge(1)?;
                if a == b {
                    continue;
                }
                let other = is_sheet(&self.draft, b)?;
                if own.is_some_and(|own| own == self.name_face(b).0) && !other {
                    continue;
                }
                let [cross, touch] = &mut pairs;
                let asked = if sheet != other && sets.contains(&b) {
                    touch
                } else {
                    cross
                };
                asked.insert((a.min(b), a.max(b)));
            }
        }
        let [cross, touch] = pairs.map(|p| p.into_iter().collect::<Vec<_>>());
        let failed = |e| match e {
            CheckError::Exhausted { limit } => StitchError::Exhausted { limit },
            CheckError::Cancelled => StitchError::Cancelled,
            _ => lost(),
        };
        let (mut found, mut open) =
            scx_check::faces_cross_pairs(body, &cross, budget, cx.stop).map_err(failed)?;
        let (f, o) = scx_check::faces_touch_pairs(body, &touch, budget, cx.stop).map_err(failed)?;
        found.extend(f);
        open.extend(o);
        // the sheet's face of the two, for the solid's stood before it
        let named = |a: FaceId, b: FaceId| -> Result<_, StitchError> {
            let at = if is_sheet(&self.draft, a)? { a } else { b };
            let (operand, face) = self.name_face(at);
            Ok((operand, Entity::Face(face)))
        };
        for f in &found {
            if let Finding::FacesCross { a, b, .. } = *f {
                let (operand, at) = named(a, b)?;
                return Ok(Some(not_solid(operand, at, SolidFault::Crossing)));
            }
        }
        let (a, b) = match (found.first(), open.first()) {
            (Some(Finding::ShellsTouch { a, b, .. }), _)
            | (
                None,
                Some(
                    Undecided::FacesCross { a, b, .. }
                    | Undecided::SsiRefused { a, b, .. }
                    | Undecided::FacesTangent { a, b, .. }
                    | Undecided::ShellsTouch { a, b, .. },
                ),
            ) => (*a, *b),
            (None, None) => return Ok(None),
            // the pairs' tests leave nothing else
            _ => return Err(lost()),
        };
        let (operand, at) = named(a, b)?;
        Ok(Some(StitchError::Unsupported(StitchUnsupported::Nesting {
            operand,
            at,
            why: NestingPending::Touching,
        })))
    }
}
