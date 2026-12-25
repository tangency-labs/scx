// Written for solidcorex. Apache-2.0.
//! Heal a raised feature whose footprint runs into or over the stock rim.
//! Its rim need not be a closed inner loop on any one remaining face.
use super::{BTreeSet, Brep, Cx, Done, FaceId, OffsetError, Surface, Vec3, stage, tick};
use scx_brep::{Face, FaceSide, PartError};
use scx_local::{DeleteRefusal, DeleteUnsupported, Deleted, LocalCause, LocalError, LocalRefusal};

fn outer(f: Face<'_>) -> Option<Vec3> {
    let Surface::Plane(p) = f.surface() else {
        return None;
    };
    let n = p.frame().z().as_vec();
    match [FaceSide::Front, FaceSide::Back].map(|s| f.shell(s).region().is_solid()) {
        [true, false] => Some(-n),
        [false, true] => Some(n),
        _ => None,
    }
}

// A retained landing, with all picks above it and a picked outward
// cap. In particular the coplanar underside faces the other way.
fn landing(
    body: &Brep,
    picked: &BTreeSet<FaceId>,
    cx: &mut Cx<'_>,
    budget: &mut scx_num::budget::Budget,
) -> Result<Option<FaceId>, OffsetError> {
    let mut adjacent = BTreeSet::new();
    let mut points = Vec::new();
    let mut caps = Vec::new();
    for &id in picked {
        let Some(f) = body.face(id) else {
            return Ok(None);
        };
        for u in f.uses() {
            tick(cx, budget)?;
            points.push(u.start().point());
            // A shared corner joins two posts along a radial edge.
            // The adjacent post's walls are not landing planes.
            if u.edge().fins().len() != 2 {
                continue;
            }
            adjacent.extend(
                u.edge()
                    .fins()
                    .map(|v| v.face)
                    .filter(|i| !picked.contains(i)),
            );
        }
        if let Some(n) = outer(f)
            && let Surface::Plane(p) = f.surface()
        {
            caps.push((n, p.frame().origin()));
        }
    }
    let mut found = None;
    let tol = body.resolution().zone().mm();
    for id in adjacent {
        let Some(f) = body.face(id) else {
            return Ok(None);
        };
        let (Some(n), Surface::Plane(p)) = (outer(f), f.surface()) else {
            continue;
        };
        let origin = p.frame().origin();
        if !caps.iter().any(|(m, at)| {
            m.dot(n) > 0.
                && m.cross(n).length() <= 64. * f64::EPSILON
                && (*at - origin).dot(n) > tol
        }) {
            continue;
        }
        let mut above = true;
        for &q in &points {
            tick(cx, budget)?;
            if (q - origin).dot(n) < -tol {
                above = false;
                break;
            }
        }
        if above && found.replace(id).is_some() {
            return Ok(None);
        }
    }
    Ok(found)
}

pub(super) fn heal(
    body: &Brep,
    faces: &[FaceId],
    cx: &mut Cx<'_>,
) -> Result<Done<Deleted>, OffsetError> {
    let mut budget = cx.budget();
    let refusal = match stage(
        cx,
        &mut budget,
        |cx| crate::blends::heal(body, faces, cx),
        |d| Some(&d.report),
    ) {
        Err(
            e @ OffsetError::Local(
                LocalError::Refused(LocalRefusal::Delete(DeleteRefusal::GapDoesNotClose {
                    ..
                }))
                | LocalError::Unsupported(LocalCause::Delete(
                    DeleteUnsupported::NeighbourCount { .. }
                    | DeleteUnsupported::NonManifold { .. },
                )),
            ),
        ) if faces.len() >= 2 => e,
        other => return other,
    };
    let picked: BTreeSet<_> = faces.iter().copied().collect();
    let Some(id) = landing(body, &picked, cx, &mut budget)? else {
        return Err(refusal);
    };
    let Some(Post { tool, feet, report }) = extract(body, &picked, id, cx, &mut budget)? else {
        return Err(refusal);
    };
    let mut out = stage(
        cx,
        &mut budget,
        |cx| {
            scx_boolean::boolean(body, &tool, scx_boolean::BooleanOp::Subtract, cx)
                .map_err(OffsetError::Boolean)
        },
        |s| Some(&s.report),
    )?;
    if !picked.iter().all(|&i| out.changes.faces.kept(i).is_empty())
        || out
            .changes
            .faces
            .removed
            .iter()
            .any(|i| !picked.contains(i) && !feet.contains(i))
        || out.body.lumps().count() != body.lumps().count()
    {
        return Err(refusal);
    }
    out.report = report.then(out.report);
    cx.metered(&mut budget, |cx| crate::join::gate(&out.body, cx))?;
    Ok(super::own(out.kind()))
}

struct Post {
    tool: Brep,
    feet: BTreeSet<FaceId>,
    report: scx_brep::op::Report<scx_boolean::NoItems>,
}

fn extract(
    body: &Brep,
    picked: &BTreeSet<FaceId>,
    id: FaceId,
    cx: &mut Cx<'_>,
    budget: &mut scx_num::budget::Budget,
) -> Result<Option<Post>, OffsetError> {
    let faces = &picked.iter().copied().collect::<Vec<_>>();
    let base = body.face(id).ok_or_else(|| super::topology(faces))?;
    let plane = base.surface();
    let cut = stage(
        cx,
        budget,
        |cx| {
            scx_boolean::split(body, &scx_boolean::Tool::Surface(plane), cx)
                .map_err(OffsetError::Boolean)
        },
        |s| Some(&s.done.report),
    )?;
    let (above, below) = if base.shell(FaceSide::Front).region().is_solid() {
        (&cut.back, &cut.front)
    } else {
        (&cut.front, &cut.back)
    };
    let mut parts = BTreeSet::new();
    let mut allowed = BTreeSet::new();
    let bounds = body.bounding_box().ok_or(OffsetError::NoSolid)?;
    let mut feet = BTreeSet::new();
    // Follow the picks through the split. A wall flush with a side of
    // the stock can donate a piece, but must retain its lower portion.
    for f in body.faces() {
        tick(cx, budget)?;
        let selected = picked.contains(&f.id());
        let pieces = cut.done.changes.faces.kept(f.id());
        let foot = scx_surface::same_surface(plane, f.surface(), &bounds, body.resolution())
            && outer(f)
                .zip(outer(base))
                .is_some_and(|(a, b)| a.dot(b) < 0.);
        if foot {
            feet.insert(f.id());
        }
        let mut lower = false;
        for &next in &pieces {
            tick(cx, budget)?;
            let part = cut
                .done
                .body
                .face(next)
                .ok_or_else(|| super::topology(faces))?;
            for side in [FaceSide::Front, FaceSide::Back] {
                let r = part.shell(side).region().id();
                lower |= below.contains(&r);
                if selected && above.contains(&r) {
                    parts.insert(r);
                }
            }
        }
        if selected && (lower || pieces.is_empty()) {
            return Ok(None);
        }
        if selected || foot || (lower && pieces.len() > 1) {
            allowed.extend(pieces);
        }
    }
    if parts.is_empty() {
        return Ok(None);
    }
    let mut attached = BTreeSet::new();
    for f in cut.done.body.faces() {
        tick(cx, budget)?;
        for (s, t) in [
            (FaceSide::Front, FaceSide::Back),
            (FaceSide::Back, FaceSide::Front),
        ] {
            let owner = f.shell(s).region().id();
            if !parts.contains(&owner) {
                continue;
            }
            let other = f.shell(t).region();
            if other.is_solid() && below.contains(&other.id()) {
                attached.insert(owner);
            } else if !allowed.contains(&f.id()) {
                return Ok(None);
            }
        }
    }
    if attached != parts {
        return Ok(None);
    }
    // Subtract just the selected regions from the original. Remote
    // features intersected by the auxiliary plane are never rebuilt.
    let (tool, _) = cut
        .done
        .body
        .part(&parts.into_iter().collect::<Vec<_>>(), cx.doc)
        .map_err(|e| match e {
            PartError::TableFull(t) => OffsetError::Defect(crate::OffsetDefect::Table(t)),
            PartError::Unfinished(u) => OffsetError::Defect(crate::OffsetDefect::Finish(u.cause)),
            _ => OffsetError::NoSolid,
        })?;

    Ok(Some(Post {
        tool,
        feet,
        report: cut.done.report,
    }))
}
