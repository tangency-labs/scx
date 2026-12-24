// Written for solidcorex. Apache-2.0.
//! Continued cuts through an inner loop.
use super::super::{stage, tick};
use super::{
    BTreeSet, Brep, Budget, Cx, Done, Face, FaceId, Moved, OffsetError, Stroke, Surface, Vec3,
    neighbours, on_opening, outward_plane, prism, sweep,
};
pub(super) fn parallel_rail(wall: Face<'_>, axis: Vec3) -> bool {
    match wall.surface() {
        Surface::Plane(t) => t.frame().z().as_vec().dot(axis).abs() <= 64. * f64::EPSILON,
        Surface::Cylinder(c) => c.frame().z().as_vec().cross(axis).length() <= 64. * f64::EPSILON,
        _ => false,
    }
}

/// An inner loop can clip the moving plane into several patches.
/// A unique opposing face, connected by common straight rails,
/// supplies the section lost at the interruption. Check that its
/// entire sweep up to the picked plane lies in empty space.
pub(super) fn step(
    b: &Brep,
    ids: &[FaceId],
    travel: f64,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Option<(Done<Moved>, f64)>, OffsetError> {
    let zone = b.resolution().zone().mm();
    let Some(first) = ids.first().and_then(|i| b.face(*i)) else {
        return Ok(None);
    };
    let Some((p, out)) = outward_plane(first) else {
        return Ok(None);
    };

    let mut sides = BTreeSet::new();
    let mut inside = false;

    for &id in ids {
        let Some(face) = b.face(id) else {
            return Ok(None);
        };
        let Some((q, n)) = outward_plane(face) else {
            return Ok(None);
        };
        if (n - out).length() > 64. * f64::EPSILON || (q - p).dot(out).abs() > zone {
            return Ok(None);
        }
        for w in neighbours(face) {
            tick(cx, budget)?;

            sides.insert(w);
        }
        if !inside {
            inside = on_opening(face, None, cx, budget)?;
        }
    }
    if !inside {
        return Ok(None);
    }
    let mut ends = BTreeSet::new();
    let mut limit = f64::INFINITY;
    for &w in &sides {
        let Some(wall) = b.face(w) else {
            return Ok(None);
        };
        for g in neighbours(wall) {
            tick(cx, budget)?;
            let Some((q, n)) = b.face(g).and_then(outward_plane) else {
                continue;
            };
            if n.cross(out).length() > 64. * f64::EPSILON {
                continue;
            }
            let z = (p - q).dot(out);
            if z > zone {
                limit = limit.min(z);
            }
            if z < -zone && n.dot(out) < 0. {
                ends.insert(g);
            }
        }
    }
    let mut profile = None;
    // Two stock faces alone can be common to unrelated pockets.
    // Require another shared support and reject ambiguous sections.
    for end in ends {
        tick(cx, budget)?;
        let Some(back) = b.face(end) else {
            return Ok(None);
        };
        let rails = neighbours(back);
        if rails.intersection(&sides).count() < 3
            || !rails
                .iter()
                .all(|r| b.face(*r).is_some_and(|f| parallel_rail(f, out)))
        {
            continue;
        }
        if profile.replace(back).is_some() {
            return Ok(None);
        }
    }
    let Some(back) = profile else { return Ok(None) };
    let rails = neighbours(back);
    if ids.len() == 1 && rails == sides {
        return Ok(None);
    }
    // If a wider coplanar landing was taken in, continue with the
    // joined face instead of narrowing it to the back wall.
    let mut wider = false;
    for r in rails.difference(&sides) {
        let Some((q, n)) = b.face(*r).and_then(outward_plane) else {
            continue;
        };
        let mut min = f64::INFINITY;
        let mut max = f64::NEG_INFINITY;
        for edge in back.uses() {
            let x = (edge.start().point() - q).dot(n);
            min = min.min(x);
            max = max.max(x);
        }
        let beyond = first.uses().any(|edge| {
            let x = (edge.start().point() - q).dot(n);
            (min >= -zone && x < -zone) || (max <= zone && x > zone)
        });
        if beyond {
            if ids.len() != 1 {
                return Ok(None);
            }
            wider = true;
        }
    }
    let Surface::Plane(s) = back.surface() else {
        return Ok(None);
    };
    let length = (p - s.frame().origin()).dot(s.frame().z().as_vec());
    let bore = prism(b, back, 0., length, cx, budget)?;
    let overlap = stage(
        cx,
        budget,
        |cx| {
            crate::shell::solid_boolean(b, &bore, scx_boolean::BooleanOp::Intersect, cx)
                .map_err(OffsetError::Boolean)
        },
        |d| Some(&d.report),
    )?;
    if overlap.body.lumps().next().is_some() {
        return Ok(None);
    }
    let contact = travel + zone >= limit;
    let distance = if contact { limit } else { travel };
    let distance = if wider {
        distance
    } else {
        station(back, first, distance, zone, cx, budget)?
    };
    let made = sweep(
        b,
        Stroke {
            ids,
            profile: if wider { first.id() } else { back.id() },
            distance: -distance,
            opening: true,
        },
        cx,
        budget,
    )?;
    Ok(Some((made, distance)))
}

/// Detect a possible loss of the whole moving wall between parallel
/// levels. Look at the lateral extremes of another opening on *both*
/// caps. On a resumed stroke its rim already belongs to the channel,
/// so only the part ahead of the cut contributes. These are candidate
/// sections only. The solid operation must actually remove the wall.
pub(super) fn station(
    section: Face<'_>,
    front: Face<'_>,
    distance: f64,
    zone: f64,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<f64, OffsetError> {
    let Some((p, out)) = outward_plane(front) else {
        return Ok(distance);
    };
    let mut hits: Vec<(Vec3, f64)> = Vec::new();
    let mut next = distance;
    for u in section.uses() {
        for side in u
            .edge()
            .uses_on(|f| f.id() != section.id() && f.loops().len() > 1)
        {
            if side.lp().index() == 0 {
                continue;
            }
            let Some((_, n)) = outward_plane(side.face()) else {
                continue;
            };
            let cross = out.cross(n);
            let a = (u.start().point() - p).dot(cross);
            let z = (u.end().point() - p).dot(cross);
            if (a - z).abs() <= zone {
                continue;
            }
            for ring in side.face().loops().skip(1) {
                if section.id() == front.id() && ring.index() == side.lp().index() {
                    continue;
                }
                let mut min = (f64::INFINITY, 0.);
                let mut max = (f64::NEG_INFINITY, 0.);
                for edge in ring.uses() {
                    tick(cx, budget)?;
                    let scx_brep::EdgeShape::Curve { curve, interval } = edge.edge().shape() else {
                        continue;
                    };
                    let before = budget.used();
                    let pair = curve.ends_along_within(
                        interval.min(),
                        interval.max(),
                        cross,
                        budget,
                        cx.stop,
                    );
                    cx.scratch.note_charged(budget.used() - before);
                    let points = pair
                        .map_err(|_| {
                            if cx.stop.is_set() {
                                OffsetError::Stopped
                            } else {
                                OffsetError::Exhausted
                            }
                        })?
                        .unwrap_or_else(|| [edge.start().point(), edge.end().point()]);
                    for pt in points {
                        let t = (p - pt).dot(out);
                        if t <= zone {
                            continue;
                        }
                        let w = (pt - p).dot(cross);
                        if w < min.0 || (w == min.0 && t < min.1) {
                            min = (w, t);
                        }
                        if w > max.0 || (w == max.0 && t < max.1) {
                            max = (w, t);
                        }
                    }
                }
                let at = min.1.midpoint(max.1);
                if min.0 > a.min(z) + zone
                    || max.0 < a.max(z) - zone
                    || at <= zone
                    || at >= next - zone
                {
                    continue;
                }
                if let Some((_, other)) = hits.iter().find(|&&(m, t)| {
                    (m + n).length() <= 64. * f64::EPSILON && (at - t).abs() <= zone
                }) {
                    next = at.midpoint(*other);
                }
                hits.push((n, at));
            }
        }
    }
    Ok(next)
}
