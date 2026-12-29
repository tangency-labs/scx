// Written for solidcorex. Apache-2.0.
//! Scaling can turn the implicit resolution of straight trims into
//! explicit, wider measured bounds. Before continuing a ridge or
//! cutting through stock, certify the stored lines, their ends and
//! their lifts against the original resolution. No geometry changes.
//! Keep certificates, debt and every vertex incident to a curved edge.

use super::super::tick;
use super::{Brep, Cx, Done, Moved, OffsetError};
use scx_num::budget::Budget;
use scx_surface::{Aim, GapError, Short};

pub(super) fn lines(
    body: &Brep,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Option<Done<Moved>>, OffsetError> {
    use scx_brep::{
        EdgeShape,
        need::{Unsettled, edge_need},
        op::{Report, rewrite},
    };
    use scx_curve::Curve;
    use scx_num::Basis;

    let res = body.resolution();
    let z = res.zone().mm();
    let mut draft = body.edit();
    let mut corners = std::collections::BTreeSet::new();
    let mut other = std::collections::BTreeSet::new();
    let mut any = false;
    for e in body.edges() {
        tick(cx, budget)?;
        let EdgeShape::Curve {
            curve: c @ Curve::Line(_),
            interval,
        } = e.shape()
        else {
            other.extend(e.ends());
            continue;
        };
        if !e
            .accuracy()
            .is_some_and(|r| matches!(r.basis, Basis::Measured))
        {
            other.extend(e.ends());
            continue;
        }
        for (v, t) in [(e.start(), interval.min()), (e.end(), interval.max())] {
            if !scx_surface::vertex_curve_gap(v.point(), c, t).is_ok_and(|g| g.upper() <= z) {
                return Ok(None);
            }
            if v.accuracy()
                .is_some_and(|r| matches!(r.basis, Basis::Measured))
            {
                corners.insert(v.id());
            }
        }
        let prior = budget.used();
        let need = edge_need(e, res, z, budget, cx.stop);
        cx.scratch.note_charged(budget.used() - prior);
        match need {
            Err(Unsettled::Stopped) => return Err(OffsetError::Stopped),
            Err(Unsettled::Exhausted(_)) => return Err(OffsetError::Exhausted),
            Ok(Some(n)) if n <= z => {}
            _ => return Ok(None),
        }
        let Some(g) = draft.edge_mut(e.id()) else {
            return Ok(None);
        };
        rewrite(&mut g.accuracy, None);
        any = true;
    }
    if !any {
        return Ok(Some(Done::new(
            body.clone(),
            scx_brep::Changes::default(),
            Report::empty(0),
        )));
    }
    // A wall's curve lying on the support is not evidence that the
    // stored pcurve lifts to that curve. Check each whole trim
    // independently, including both uses of a periodic seam.
    for face in body.faces() {
        for (i, lp) in face.loops().enumerate() {
            for (j, u) in lp.uses().enumerate() {
                if !u
                    .bound()
                    .is_some_and(|r| matches!(r.basis, Basis::Measured) && r.acc.length().mm() > z)
                {
                    continue;
                }
                let EdgeShape::Curve {
                    curve: c @ Curve::Line(_),
                    interval,
                } = u.edge().shape()
                else {
                    continue;
                };
                let scx_brep::UseGeom::Pcurve { curve: pc, .. } = u.geom() else {
                    continue;
                };
                tick(cx, budget)?;
                let prior = budget.used();
                let gap = scx_surface::pcurve_edge_gap(
                    face.surface(),
                    pc,
                    c,
                    interval,
                    Aim::Width(z),
                    budget,
                    cx.stop,
                );
                cx.scratch.note_charged(budget.used() - prior);
                match gap {
                    Err(GapError::Undecided {
                        why: Short::Stopped,
                        ..
                    }) => return Err(OffsetError::Stopped),
                    Err(GapError::Undecided {
                        why: Short::Exhausted(_),
                        ..
                    }) => return Err(OffsetError::Exhausted),
                    Ok(g) if g.upper() <= z => {}
                    _ => continue,
                }
                if draft
                    .edit_face(face.id(), |f| {
                        rewrite(&mut f.loops.get_mut(i)?.uses.get_mut(j)?.bound, None);
                        Some(())
                    })
                    .flatten()
                    .is_none()
                {
                    return Ok(None);
                }
            }
        }
    }
    for &id in corners.difference(&other) {
        tick(cx, budget)?;
        let Some(v) = draft.vertex_mut(id) else {
            return Ok(None);
        };
        rewrite(&mut v.accuracy, None);
    }
    Ok(draft
        .finish(cx.doc)
        .ok()
        .map(|(b, c)| Done::new(b, c, Report::empty(0))))
}
