// Written for solidcorex. Apache-2.0.
//! The seam step of the face replacement (research 80 `SE1d`, the seam proposal researched
//! by N3MI): [`replace_faces`](crate::replace_faces), and through it
//! [`move_faces`](crate::move_faces) and the offset of faces.
//!
//! Before the faces are replaced, each face that keeps its surface, meets a replaced face
//! along an edge and wraps about its axis has its seam turned clear of its own loops
//! ([`Region::Loops`]): a loop the replacement moves across that seam then stays inside one
//! period of the face. After the replacement the faces it kept turn back ([`turn_back`]).
//!
//! Only those neighbours are asked: a face no replaced face meets keeps its loops, so its
//! seam needs no room. A neighbour whose seam already sits clear pays the hull test alone.
//! A face the step cannot place or turn (no gap, a pole or apex the bound does not clear, a
//! rim of several edges) is left on its input seam, and the replacement runs on it as it did
//! before the step: any refusal is the replacement's own.
//!
//! A replaced face is not turned: its new surface, the caller's, carries its own seam.

use std::collections::BTreeSet;

use scx_brep::op::{Cx, Done};
use scx_brep::seam::{
    Hull, Region, SeamRoom, Turned, seam_frame, seam_room, seam_room_clear_of, turn_back, turn_seam,
};
use scx_brep::{Brep, Changes, EdgeId, EdgeShape, Face, FaceId};
use scx_num::cert::Owed;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_nurbs::Approach;
use scx_surface::Surface;
use scx_surface::{CurveSurfaceHit, intersect_curve};

pub(crate) mod poles;

/// A body with its asked faces' seams turned clear of their loops.
pub(crate) struct Cleared {
    /// The turned body.
    pub(crate) body: Brep,
    changes: Changes,
    turned: Vec<Turned>,
}

/// Whether `face` lies on a surface a rotation turns and wraps about its axis: one of its
/// edges bounds it twice (its seam).
fn wraps(face: Face<'_>) -> bool {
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

/// The faces outside `replaced` that share an edge with one in it and wrap.
fn neighbours(body: &Brep, replaced: &BTreeSet<FaceId>) -> BTreeSet<FaceId> {
    let mut out = BTreeSet::new();
    for &f in replaced {
        let Some(face) = body.face(f) else { continue };
        for u in face.uses() {
            let Some(edge) = body.edge(u.record().edge) else {
                continue;
            };
            for fin in edge.fins() {
                if !replaced.contains(&fin.face) && !out.contains(&fin.face) {
                    out.insert(fin.face);
                }
            }
        }
    }
    out.retain(|&g| body.face(g).is_some_and(wraps));
    out
}

/// `body` with the seam of every wrapping neighbour of `replaced` turned clear of the face's
/// loops, and of the lens its new loop will cut off ([`lens`]), where one is to turn; `None`
/// where none is (the replacement runs on `body`). `with` are the replaced faces' new
/// surfaces.
pub(crate) fn clear(
    body: &Brep,
    with: &[(FaceId, Surface)],
    replaced: &BTreeSet<FaceId>,
    cx: &Cx<'_>,
) -> Option<Cleared> {
    let mut draft = None;
    let mut turned = Vec::new();
    for g in neighbours(body, replaced) {
        let room = match lens(body, g, with, replaced, cx) {
            Some(band) => seam_room_clear_of(body, g, &band),
            None => seam_room(body, g, &Region::Loops),
        };
        let Ok(room @ SeamRoom::Turn { .. }) = room else {
            continue;
        };
        // A refused turn leaves the draft as it was: the face keeps its input seam.
        if let Ok(t) = turn_seam(draft.get_or_insert_with(|| body.edit()), g, &room, cx.doc) {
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

/// The stretches of wrapping face `g`'s own edges that a replaced face's new surface will
/// cut away (PF2012), as a hull on `g`'s seam frame; `None` where there are none, or where they
/// are not read (the face keeps [`Region::Loops`] alone).
///
/// A wall standing on a replaced face `f` has its foot carried along it onto `f`'s new surface.
/// Where the new surface passes the wall's other rim, that rim lies behind it (on `f`'s
/// material side) and the wall's loop crosses itself there: the replacement cuts the lens
/// between the crossings away (`crate::crossing::itself`). A seam inside it would have its
/// foot carried past its other end (`GapDoesNotClose`), so the seam is turned clear of those
/// stretches, as of the loops: the result does not hang on where the seam lay. Each edge of
/// `g` not on a replaced face and not its seam is cut where its curve meets the new surface
/// ([`intersect_curve`]); a piece whose middle stands behind the new surface by more than the
/// zone goes in the hull. Decided up front, from the input and the asked surfaces.
fn lens(
    body: &Brep,
    g: FaceId,
    with: &[(FaceId, Surface)],
    replaced: &BTreeSet<FaceId>,
    cx: &Cx<'_>,
) -> Option<Hull> {
    let face = body.face(g)?;
    let frame = seam_frame(face.surface(), g).ok()?;
    let res = body.resolution();
    let zone = res.zone().mm();
    let corners = body.bounding_box()?.corners();
    let m = corners[0].distance(corners[7]);
    let mut budget = cx.budget();
    let mut uses: Vec<EdgeId> = Vec::new();
    for u in face.record().loops.iter().flat_map(|l| l.uses.iter()) {
        uses.push(u.edge);
    }
    let mut hull = Hull::new();
    for (f, s) in with {
        let on_g = |e: EdgeId| body.edge(e).is_some_and(|e| e.fins().any(|n| n.face == *f));
        if !replaced.contains(f) || !uses.iter().any(|&e| on_g(e)) {
            continue;
        }
        let Ok(Some(out)) = crate::draft::out_side(body, *f) else {
            continue;
        };
        // `out` is the old face's: the new surface's normal is read against the old one's as
        // the replacement turns it (PF2064: a valley cylinder over a boss faces down where the
        // top it replaces faces up, and its material side is then the other one).
        let Some(old) = body.face(*f) else { continue };
        let points = old.uses().map(|u| u.start().point());
        let Ok(Some(alike)) =
            crate::replace::faces_alike(old.surface(), s, points, &mut budget, cx.stop)
        else {
            continue;
        };
        let out = if alike { out } else { -out };
        // The new surface's extent over the body's box (its feet, and the box's size past).
        let mut lo = Point2::new(f64::INFINITY, f64::INFINITY);
        let mut hi = Point2::new(f64::NEG_INFINITY, f64::NEG_INFINITY);
        for &c in &corners {
            let uv = s
                .invert(c, None, None, &mut budget, cx.stop)
                .ok()?
                .foot()
                .at;
            lo = Point2::new(lo.x.min(uv.x), lo.y.min(uv.y));
            hi = Point2::new(hi.x.max(uv.x), hi.y.max(uv.y));
        }
        let d = s.domain();
        let se = Extent2d::from_intervals(
            crate::replace::range(d.u, lo.x, hi.x, m)?,
            crate::replace::range(d.v, lo.y, hi.y, m)?,
        );
        let behind = |p: Point3, budget: &mut _| -> Option<bool> {
            let uv = s.invert(p, None, None, budget, cx.stop).ok()?.foot().at;
            let n = s.normal(uv, [Approach::Above; 2])?.as_vec() * out;
            Some((p - s.point(uv)).dot(n) < -zone)
        };
        for (i, &e) in uses.iter().enumerate() {
            // Not the seam (used twice), nor an edge the replaced face moves.
            if uses.iter().skip(i + 1).any(|&o| o == e)
                || uses.iter().take(i).any(|&o| o == e)
                || on_g(e)
            {
                continue;
            }
            let edge = body.edge(e)?;
            let EdgeShape::Curve { curve, interval } = &edge.geometry().shape else {
                // A collapsed edge (a pole or apex) is its vertex: on the axis, the hull holds
                // it as the axis where it stands behind.
                let p = edge.start().point();
                if behind(p, &mut budget)? {
                    hull.add_points(&frame, &[p], zone);
                }
                continue;
            };
            let hits = intersect_curve(curve, interval, s, &se, res, &mut budget, cx.stop).ok()?;
            let mut cuts: Vec<f64> = hits
                .iter()
                .filter_map(|h| match h {
                    CurveSurfaceHit::Point { t, .. } => Some(*t),
                    CurveSurfaceHit::Overlap { .. } => None,
                })
                .filter(|t| *t > interval.min() && *t < interval.max())
                .collect();
            cuts.sort_by(f64::total_cmp);
            let mut from = interval.min();
            for to in cuts.into_iter().chain([interval.max()]) {
                if to > from && behind(curve.point(0.5 * (from + to)), &mut budget)? {
                    hull.add_curve(&frame, curve, Extent1d::new(from, to)?, zone);
                }
                from = to;
            }
        }
    }
    (hull.is_whole() || !hull.arcs().is_empty()).then_some(hull)
}

/// `done`, the replacement on `cleared`'s body, with the faces it kept turned back to their
/// input seams, and its changes composed with the turn's and the turn back's.
pub(crate) fn back<C>(cleared: Cleared, done: Done<C>, cx: &mut Cx<'_>) -> Done<C> {
    let Done {
        body,
        changes,
        report,
    } = done;
    let changes = cleared.changes.then(changes, &body, |o| o);
    let mut draft = body.edit();
    // A face the writer refuses on its input surface keeps the turned seam, as does one
    // whose moved loop now crosses its input seam. Owed::ScxRetry (PF1227, G10) where a
    // refusal is read so: scx's own fallback (the pin turns seams back only in shell_seams):
    // the turn back was refused and the body keeps the turned seams, which move no point.
    match turn_back(&mut draft, &cleared.turned, cx.doc) {
        Ok(b) if !b.back.is_empty() => {}
        Ok(_) => return Done::new(body, changes, report),
        Err(_) => {
            cx.scratch.owe(Owed::ScxRetry, None);
            return Done::new(body, changes, report);
        }
    }
    if let Ok((made, more)) = draft.finish(cx.doc) {
        let changes = changes.then(more, &made, |o| o);
        Done::new(made, changes, report)
    } else {
        cx.scratch.owe(Owed::ScxRetry, None);
        Done::new(body, changes, report)
    }
}
