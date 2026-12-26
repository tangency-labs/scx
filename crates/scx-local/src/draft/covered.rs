// Written for solidcorex. Apache-2.0.
//! A recess through a drafted face's rim that the draft covers, closed into a pocket (the
//! pin's #18252 `offset_executive::covered_recess`: `find_covered_recesses`,
//! `covered_recess`, `edges_across`, `edges_with`, `loop_count`, `band_box`).
//!
//! **The event.** A drafted face F, a kept plane G (the top) beside it, and a recess cut down
//! through their edge: a wall W on a whole cylinder whose axis is square to G, and a kept
//! plane P (the floor) parallel to G. W meets F, G and P (and itself, along its own seam where
//! it has one), and P meets W and F and nothing else, each in one loop (a notch through the
//! rim of a block's, a cylinder's or a frustum's side). Drafted onto its new surface F', F
//! leans out past the recess: the band of W's cylinder between P and G, and with it the
//! floor's disc inside it, lies wholly on the material side of every drafted face's new
//! surface. Then F' and the recess share no point, and the recess closes: W is the whole band,
//! P the whole disc, and G keeps W's circle as an inner loop.
//!
//! **How it is decided.** From the topology and the move alone, before anything is built, as
//! the pin decides it: the faces as above (of W's two planes, P is the one whose outward
//! normal points along the axis towards the other, into the recess; G's points away from it),
//! and the band's box (W's cylinder from P's height to G's, grown by the body's zone) proved
//! on the material side of every drafted face's new surface ([`beyond_surface`] across the
//! face's inward normal).
//!
//! **What is built.** The pin rebuilds the four faces inside its offset executive. scx's
//! replacement keeps topology, so the same body is built from the operations that already do
//! each part (ruled 12-07, PF1764): the recesses' walls and floors deleted
//! ([`delete_faces`]: F and G run on across each recess on their own surfaces), F's pieces
//! along G joined again where the recess parted them (the pin's `join_pieces`), the draft made
//! on that body, and each band, the closed-form cylinder between P's and G's heights, taken
//! out of it by the Boolean, merging across the band's own edges so that G' keeps one face and
//! the pocket's floor and wall one each. The proof puts the band inside the drafted body,
//! touching its boundary only on G's plane, so the Boolean's result is the pocket. The band's
//! wall stands in the result's lineage for W and its floor for P.
//!
//! The route is decided up front; an error on it is the draft's error, nothing falls back.
//!
//! [`delete_faces`]: crate::delete_faces

use std::collections::BTreeSet;

use scx_boolean::{BooleanError, BooleanOp};
use scx_brep::op::{Cx, Done, MergeFaces, Report};
use scx_brep::{Brep, EdgeId, FaceId, Operand, VertexId};
use scx_num::extent3d::Extent3d;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use super::Drafted;
use crate::beyond::{beyond_surface, outward_normal};
use crate::error::{LocalDefect, LocalError, LocalRefusal};
use crate::wedge::operand_faces_as;

/// The largest `||n . a| - 1|` of a plane square to the wall's axis, `n` its unit normal and
/// `a` the axis: the pin's `1e-9` in `covered_recess`.
const SQUARE_TO_AXIS: f64 = 1e-9;

/// A recess the draft covers (module docs).
#[derive(Debug, Clone)]
pub(super) struct Covered {
    /// W: the recess's wall, on a whole cylinder.
    wall: FaceId,
    /// P: the recess's floor.
    floor: FaceId,
    /// The ends, on G, of F's two edges with G that end at the recess: where they are joined
    /// again once the recess is gone.
    corners: Vec<VertexId>,
    /// The band's frame: on W's axis at P's height, its z towards G, its x W's own.
    frame: Frame,
    /// W's radius and the band's height, from P to G.
    size: [f64; 2],
}

/// The edges of face `f`, each with the faces across it (not `f`): the pin's `edges_across`.
fn edges_across(body: &Brep, f: FaceId) -> Vec<(EdgeId, Vec<FaceId>)> {
    let mut out: Vec<(EdgeId, Vec<FaceId>)> = Vec::new();
    let Some(face) = body.face(f) else {
        return out;
    };
    for u in face.uses() {
        let e = u.edge();
        if out.iter().any(|(id, _)| *id == e.id()) {
            continue;
        }
        let mut across: Vec<FaceId> = Vec::new();
        for fin in e.fins() {
            if fin.face != f && !across.contains(&fin.face) {
                across.push(fin.face);
            }
        }
        out.push((e.id(), across));
    }
    out
}

/// Whether `arcs`, W's edges with one plane, are one arc: one edge (the pin's count), or
/// pieces parted only where W's own seam ends (each shared vertex holds two of them and a seam
/// of `w`, both its sides on `w`): a seam is the wall's parameterisation, so where it ends
/// does not change the recess (row `PF5460`: the Boolean puts a notch's seam on the top's
/// arc).
fn one_arc(body: &Brep, w: FaceId, arcs: &[EdgeId]) -> bool {
    if arcs.len() == 1 {
        return true;
    }
    let ends = |e: EdgeId| body.edge(e).map(|x| [x.start().id(), x.end().id()]);
    let mut shared = 0;
    for (i, &a) in arcs.iter().enumerate() {
        let Some(ea) = ends(a) else {
            return false;
        };
        for &b in arcs.get(i + 1..).unwrap_or_default() {
            let Some(eb) = ends(b) else {
                return false;
            };
            for v in ea.into_iter().filter(|v| eb.contains(v)) {
                let seam_only = body.vertex(v).is_some_and(|x| {
                    let others: Vec<_> = x.edges().filter(|e| !arcs.contains(&e.id())).collect();
                    matches!(others.as_slice(), [e] if e.fins().all(|f| f.face == w))
                });
                if !seam_only {
                    return false;
                }
                shared += 1;
            }
        }
    }
    // a chain of n pieces shares n - 1 vertices, a closed one n
    shared + 1 >= arcs.len()
}

/// The edges whose only face across is `g`: the pin's `edges_with`.
fn edges_with(all: &[(EdgeId, Vec<FaceId>)], g: FaceId) -> Vec<EdgeId> {
    all.iter()
        .filter(|(_, across)| across.as_slice() == [g])
        .map(|(e, _)| *e)
        .collect()
}

/// The box of the band of a cylinder of radius `r` about the axis through `origin` along the
/// unit `axis`, between the heights `h0` and `h1` on it, grown by `grow`: the pin's
/// `band_box`.
fn band_box(origin: Point3, axis: Vec3, r: f64, [h0, h1]: [f64; 2], grow: f64) -> Option<Extent3d> {
    let ends = [origin + axis * h0, origin + axis * h1];
    let reach = |a: f64| r * (1.0 - a * a).max(0.0).sqrt() + grow;
    let (rx, ry, rz) = (reach(axis.x), reach(axis.y), reach(axis.z));
    Extent3d::from_corners(
        Point3::new(
            ends[0].x.min(ends[1].x) - rx,
            ends[0].y.min(ends[1].y) - ry,
            ends[0].z.min(ends[1].z) - rz,
        ),
        Point3::new(
            ends[0].x.max(ends[1].x) + rx,
            ends[0].y.max(ends[1].y) + ry,
            ends[0].z.max(ends[1].z) + rz,
        ),
    )
}

/// The recesses the move of each face of `with` onto its new surface covers (module docs),
/// each wall once: the pin's `find_covered_recesses`. Empty where a drafted face has no
/// outward normal.
pub(super) fn choose(body: &Brep, with: &[(FaceId, Surface)]) -> Vec<Covered> {
    let tol = body.resolution().zone().mm();
    let mut moves: Vec<(&Surface, Vec3, Vec3)> = Vec::new();
    for (f, surface) in with {
        let Some((at, out)) = outward_normal(body, *f) else {
            return Vec::new();
        };
        moves.push((surface, at, out));
    }
    let mut found: Vec<Covered> = Vec::new();
    for (f, _) in with {
        for (_, across) in edges_across(body, *f) {
            for &w in &across {
                if found.iter().any(|r| r.wall == w) {
                    continue;
                }
                if let Some(r) = covered(body, *f, w, with, &moves, tol) {
                    found.push(r);
                }
            }
        }
    }
    found
}

/// The recess with wall `w` through drafted face `f`, where the move covers it (module docs):
/// the pin's `covered_recess`.
fn covered(
    body: &Brep,
    f: FaceId,
    w: FaceId,
    with: &[(FaceId, Surface)],
    moves: &[(&Surface, Vec3, Vec3)],
    tol: f64,
) -> Option<Covered> {
    let moved = |g: FaceId| with.iter().any(|(m, _)| *m == g);
    let loops = |g: FaceId| body.face(g).map_or(0, |x| x.loops().len());
    if moved(w) {
        return None;
    }
    let Surface::Cylinder(c) = body.face(w)?.surface() else {
        return None;
    };
    if loops(w) != 1 {
        return None;
    }
    let frame = *c.frame();
    let (origin, axis, x_axis) = (frame.origin(), frame.z().as_vec(), frame.x().as_vec());
    let radius = c.radius().mm();
    if radius.partial_cmp(&tol) != Some(core::cmp::Ordering::Greater) {
        return None;
    }
    // W's edges: with F, one each with two kept planes square to the axis, and its own seam
    let w_edges = edges_across(body, w);
    let mut others: Vec<FaceId> = Vec::new();
    for (_, across) in &w_edges {
        match across.as_slice() {
            [] => {}
            [g] => {
                if *g != f && !others.contains(g) {
                    others.push(*g);
                }
            }
            _ => return None,
        }
    }
    let &[a, b] = others.as_slice() else {
        return None;
    };
    // each plane's height on the axis and its outward normal's component along it
    let height = |g: FaceId| -> Option<(f64, f64)> {
        if moved(g) {
            return None;
        }
        let Surface::Plane(p) = body.face(g)?.surface() else {
            return None;
        };
        let (_, out) = outward_normal(body, g)?;
        let along = out.normalized()?.as_vec().dot(axis);
        if (along.abs() - 1.0).abs() > SQUARE_TO_AXIS {
            return None;
        }
        Some(((p.frame().origin() - origin).dot(axis), along))
    };
    let ((ha, na), (hb, nb)) = (height(a)?, height(b)?);
    if (ha - hb).abs() <= tol {
        return None;
    }
    // the floor faces out into the recess, towards the top; the top faces away from it
    let (top, floor, heights) = match (na * (hb - ha) > 0.0, nb * (ha - hb) > 0.0) {
        (false, true) => (a, b, [ha, hb]),
        (true, false) => (b, a, [hb, ha]),
        _ => return None,
    };
    // the floor meets only W and F, in one loop
    let floor_edges = edges_across(body, floor);
    if loops(floor) != 1
        || !floor_edges
            .iter()
            .all(|(_, across)| across.as_slice() == [w] || across.as_slice() == [f])
    {
        return None;
    }
    let (top_arcs, floor_arcs) = (edges_with(&w_edges, top), edges_with(&w_edges, floor));
    if !one_arc(body, w, &top_arcs) || !one_arc(body, w, &floor_arcs) {
        return None;
    }
    let mut covered = edges_with(&w_edges, f);
    covered.extend(edges_with(&floor_edges, f));
    if covered.is_empty() {
        return None;
    }
    let mut vertices: Vec<VertexId> = Vec::new();
    for &e in &covered {
        let edge = body.edge(e)?;
        for v in [edge.start().id(), edge.end().id()] {
            if !vertices.contains(&v) {
                vertices.push(v);
            }
        }
    }
    // F's two edges with G that end at the recess's corners on G
    let mut corners: Vec<VertexId> = Vec::new();
    let mut pieces = 0;
    for e in edges_with(&edges_across(body, top), f) {
        let edge = body.edge(e)?;
        let ends = [edge.start().id(), edge.end().id()];
        let at: Vec<VertexId> = ends.into_iter().filter(|v| vertices.contains(v)).collect();
        if !at.is_empty() {
            pieces += 1;
            corners.extend(at);
        }
    }
    if pieces != 2 {
        return None;
    }
    // the band, and with it the floor's disc, on every moved face's material side
    let band = band_box(origin, axis, radius, heights, tol)?;
    for (surface, at, out) in moves {
        if !beyond_surface(surface, *at, *out * -1.0, &band, tol) {
            return None;
        }
    }
    let [top_h, floor_h] = heights;
    let up = if top_h > floor_h { axis } else { axis * -1.0 };
    let frame = Frame::new(origin + axis * floor_h, up, x_axis)?;
    Some(Covered {
        wall: w,
        floor,
        corners,
        frame,
        size: [radius, (top_h - floor_h).abs()],
    })
}

/// The draft of `body` with the `recesses` it covers closed into pockets (module docs):
/// `draft` is the draft itself, made on the body without them.
///
/// # Errors
///
/// Those of the deletion, of the draft without the recesses and of the Boolean
/// ([`LocalError::Boolean`], a cancelled one [`LocalError::Stopped`]);
/// [`LocalRefusal::NoFace`] for a drafted face the deletion did not leave;
/// [`LocalDefect::Make`] for a band that cannot be made; [`LocalDefect::Finish`] where the
/// joined pieces do not finish.
pub(super) fn build(
    body: &Brep,
    recesses: &[Covered],
    faces: &[FaceId],
    cx: &mut Cx<'_>,
    draft: impl FnOnce(&Brep, &mut Cx<'_>) -> Result<Done<Drafted>, LocalError>,
) -> Result<Done<Drafted>, LocalError> {
    let gone: Vec<FaceId> = recesses.iter().flat_map(|r| [r.wall, r.floor]).collect();
    let removed = crate::delete::delete_once(body, &gone, cx)?;
    if let Some(&f) = faces.iter().find(|&&f| removed.body.face(f).is_none()) {
        return Err(LocalRefusal::NoFace(f).into());
    }
    // F's pieces along G, parted by the recess, are one edge again (the pin's `join_pieces`):
    // only at the recesses' corners, every other edge of the body kept as it is
    let corners: BTreeSet<VertexId> = recesses.iter().flat_map(|r| r.corners.clone()).collect();
    let mut joining = removed.body.edit();
    let protected: BTreeSet<EdgeId> = removed
        .body
        .edges()
        .filter(|e| !corners.contains(&e.start().id()) && !corners.contains(&e.end().id()))
        .map(scx_brep::Edge::id)
        .collect();
    joining
        .join_edges(&protected, cx.doc)
        .map_err(LocalDefect::Absent)?;
    let (joined, joins) = joining
        .finish(cx.doc)
        .map_err(|u| LocalDefect::Finish(u.cause))?;
    let changes = removed.changes.then(joins, &joined, |o| o);
    let made = draft(&joined, cx)?;
    let mut changes = changes.then(made.changes, &made.body, |o| o);
    let mut work = removed.report.work.saturating_add(made.report.work);
    let mut done = made.body;
    // each band out of the drafted body, its wall standing for W and its floor for P: recess
    // `i`'s band is operand `i + 1` of the composed edit, read as W and P once all are cut
    let mut bands = Vec::with_capacity(recesses.len());
    for (i, r) in recesses.iter().enumerate() {
        let [radius, height] = r.size;
        let band = scx_make::cylinder(
            &r.frame,
            Length::from_mm(radius),
            Length::from_mm(height),
            cx,
        )
        .map_err(LocalDefect::Make)?;
        let cut = match scx_boolean::boolean_with(
            &done,
            &band.body,
            BooleanOp::Subtract,
            MergeFaces::AcrossOperandEdges,
            cx,
        ) {
            Ok(cut) => cut,
            Err(BooleanError::Cancelled) => return Err(LocalError::Stopped),
            Err(e) => return Err(LocalError::Boolean(e)),
        };
        let op = Operand::from_raw(u32::try_from(i + 1).unwrap_or(u32::MAX));
        changes = changes.then(cut.changes, &cut.body, |_| op);
        bands.push((op, band.faces.wall, r.wall));
        bands.push((op, band.faces.bottom, r.floor));
        work = work.saturating_add(cut.report.work);
        done = cut.body;
    }
    operand_faces_as(&mut changes, |op, g| {
        bands
            .iter()
            .find(|&&(o, f, _)| o == op && f == g)
            .map(|&(.., to)| to)
    });
    Ok(Done::new(done, changes, Report::empty(work)))
}
