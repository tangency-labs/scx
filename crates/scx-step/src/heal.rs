// Written for solidcorex. Apache-2.0.
//! The import-time heal (PT29, the pin's `step_in/checks.rs`): a built body the import check
//! faults is healed (`scx_repair::heal`, failing items skipped) and checked again; the healed
//! body is kept only when it has fewer findings and no more undecided checks, and the file
//! entities' lists follow the heal's changes.
//!
//! Then (PF2127, the pin's `heal_curve_cusps_given_check` after its tolerance heal) the same
//! faulty import is read by the shape tests ([`scx_check::shapes`]), which the import check
//! does not ask; where an edge's curve fails the radius test or a trim fails the trim radius
//! test, the curve-cusp heal ([`heal_cusps_kept`], failing items skipped) runs on those
//! findings. Its body is kept only when the shape tests on the edges it touched find fewer
//! failures than those edges had and the import check adds no finding and no undecided
//! check. A clean import is never read by the shape tests (the caller checks what it wants;
//! `heal_cusps_found` takes a caller's `Scope::Full` findings).

use scx_brep::op::{Cx, OwedMark};
use scx_brep::{Brep, Changes, EntityChanges, Tracked};
use scx_check::Scope;
use scx_repair::{CuspsHealed, CuspsKept, OnItemFailure, heal, heal_cusps_kept};

use crate::RepairStage;
use crate::import::{Built, Note};

/// `b`, healed where its import check found faults and the heal leaves fewer.
pub(crate) fn healed(b: Built, cx: &mut Cx<'_>) -> Built {
    if b.findings.list.is_empty() {
        return b;
    }
    let b = tolerance_healed(b, cx);
    cusps_healed(b, cx)
}

/// `b` (with import findings), healed by `scx_repair::heal` where it leaves fewer.
fn tolerance_healed(mut b: Built, cx: &mut Cx<'_>) -> Built {
    let mark = cx.scratch.owed_mark();
    let Ok(mut done) = heal(&b.body, OnItemFailure::Skip, cx) else {
        return dropped(b, cx, mark);
    };
    if done.changes.is_empty() {
        return dropped(b, cx, mark);
    }
    // the heal's notes are its body's (row PF3476)
    done.settle(cx.scratch, mark);
    let Ok(findings) = scx_check::check(&done.body, cx, Scope::Import) else {
        return dropped(b, cx, mark);
    };
    let (before, after) = (b.findings.list.len(), findings.list.len());
    if after >= before || findings.undecided.len() > b.findings.undecided.len() {
        return dropped(b, cx, mark);
    }
    remap(&mut b, &done.body, &done.changes, RepairStage::Heal);
    b.body = done.body;
    b.findings = findings;
    b.notes.push(Note::Healed { before, after });
    b
}

/// `b` as it was, a heal tried on it set aside: the notes the heal made since `mark` go with
/// it (row PF3476), as a refused route's do.
fn dropped(b: Built, cx: &mut Cx<'_>, mark: OwedMark) -> Built {
    drop(cx.scratch.take_owed(mark));
    b
}

/// `b`, a faulty import, with the curve-cusp heal kept where it mends (module docs).
fn cusps_healed(mut b: Built, cx: &mut Cx<'_>) -> Built {
    let Ok(found) = scx_check::shapes(&b.body, &[], cx) else {
        return b;
    };
    let mark = cx.scratch.owed_mark();
    let Ok(CuspsHealed {
        kept: Some(kept), ..
    }) = heal_cusps_kept(&b.body, &found, cx)
    else {
        return dropped(b, cx, mark);
    };
    let CuspsKept {
        done,
        before,
        after: left,
        ..
    } = kept;
    let Ok(findings) = scx_check::check(&done.body, cx, Scope::Import) else {
        return dropped(b, cx, mark);
    };
    if findings.list.len() > b.findings.list.len()
        || findings.undecided.len() > b.findings.undecided.len()
    {
        return dropped(b, cx, mark);
    }
    remap(&mut b, &done.body, &done.changes, RepairStage::HealCusps);
    b.body = done.body;
    b.findings = findings;
    b.notes.push(Note::CuspsHealed {
        before,
        after: left,
    });
    b
}

/// Commit the same lineage to the repair report and the file-to-body maps. The healed body is no
/// longer known to be of the sizes the file gave it by.
fn remap(b: &mut Built, after: &Brep, changes: &Changes, stage: RepairStage) {
    b.source_solid = None;
    let touched = crate::places::touched(&changes.faces);
    let healed = b.origins.iter().filter(|o| touched.contains(&o.face));
    b.healed.extend(healed.map(|o| o.place));
    b.origins = crate::places::followed(&changes.faces, &b.origins);
    b.origins.retain(|o| after.face(o.face).is_some());
    b.faces = follow(&changes.faces, &b.faces, |_, _, _| {});
    b.edges = follow(
        &changes.edges,
        &b.edges,
        crate::repair::record(&b.body, after, stage, None, &mut b.edge_repairs),
    );
    b.vertices = follow(&changes.vertices, &b.vertices, |_, _, _| {});
}

/// Each file entity's body entities after `changes`: a removed one goes, an absorbed one is
/// its survivor, a split one each of its pieces.
fn follow<I: Tracked>(
    changes: &EntityChanges<I>,
    list: &[(u64, I)],
    mut record: impl FnMut(u64, I, &[I]),
) -> Vec<(u64, I)> {
    let mut out = Vec::with_capacity(list.len());
    for &(entity, id) in list {
        let targets = if changes.removed.binary_search(&id).is_ok() {
            &[][..]
        } else if let Some(m) = changes.merged.iter().find(|m| m.absorbed.contains(&id)) {
            std::slice::from_ref(&m.survivor)
        } else if let Some(s) = changes.split_of(id) {
            s.pieces.as_slice()
        } else {
            std::slice::from_ref(&id)
        };
        record(entity, id, targets);
        out.extend(targets.iter().map(|&p| (entity, p)));
    }
    out.dedup();
    out
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]

    use std::sync::Arc;

    use scx_brep::op::{NoTrace, Scratch, Settings};
    use scx_brep::{
        Document, Draft, EdgeGeom, EdgeShape, EdgeUse, FaceRecord, LoopRecord, RegionId,
        ShellRecord, UseGeom, VertexId, VertexRecord,
    };
    use scx_curve::{Curve, Line};
    use scx_num::budget::Stop;
    use scx_num::extent1d::Extent1d;
    use scx_num::frame::{Frame, Sense};
    use scx_num::vector3d::{Point3, Vec3};
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_surface::{Plane, Surface, pcurve_of};

    use super::*;
    use crate::write::{Body, WriteOptions, write_bodies};
    use crate::{ReadOptions, import};

    /// A sheet in `z = 0` bounded by `first` (from `corners[0]` to `corners[1]` over `over`)
    /// and lines back through the other corners; no accuracy recorded (an import's).
    fn sheet(first: &Curve, over: Extent1d, corners: &[Point3]) -> Brep {
        let mut d = Draft::new();
        let outer = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
        let vs: Vec<VertexId> = corners
            .iter()
            .map(|&p| d.add_vertex(VertexRecord::new(p)).unwrap())
            .collect();
        let frame =
            Frame::new(Point3::ORIGIN, Vec3::new(0., 0., 1.), Vec3::new(1., 0., 0.)).unwrap();
        let surface = Surface::Plane(Plane::new(frame));
        let res = Document::default().resolution();
        let n = corners.len();
        let mut uses = Vec::new();
        for k in 0..n {
            let (a, b) = (k, (k + 1) % n);
            let (curve, over) = if k == 0 {
                (first.clone(), over)
            } else {
                let line = Line::new(corners[a], corners[b] - corners[a]).unwrap();
                (Curve::Line(line), Extent1d::new(0.0, 1.0).unwrap())
            };
            let g = EdgeGeom::new(
                EdgeShape::Curve {
                    curve: curve.clone(),
                    interval: over,
                },
                [vs[a], vs[b]],
            );
            let e = d.add_edge(g).unwrap();
            uses.push(EdgeUse::new(
                e,
                Sense::Forward,
                UseGeom::Pcurve {
                    curve: pcurve_of(&curve, &surface, over, res).unwrap(),
                    interval: over,
                },
            ));
        }
        d.add_face(FaceRecord::new(
            surface,
            [outer, outer],
            vec![LoopRecord::new(uses)],
        ))
        .unwrap();
        d.finish(&Document::default())
            .map_err(|u| u.cause)
            .unwrap()
            .0
    }

    /// scx-repair's compressed-domain case: a sheet in `z = 0` bounded by a quarter circle of
    /// radius `0.05` drawn as a cubic on `[0, 8e-5]` and two lines. The cubic's speed is so
    /// high that test 14 fails it; reparametrizing it to `[0, 1]` is exact, so it heals at
    /// the import's own accuracy.
    fn compressed_sheet() -> Brep {
        const R: f64 = 0.05;
        const K: f64 = 0.552_284_749_8;
        let t = 8e-5;
        let knots = KnotVector::new(3, vec![0., 0., 0., 0., t, t, t, t]).unwrap();
        let points = vec![
            [0.0, 0.0, 0.0],
            [R * K, 0.0, 0.0],
            [R, R * (1.0 - K), 0.0],
            [R, R, 0.0],
        ];
        let first = Curve::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()));
        sheet(
            &first,
            Extent1d::new(0.0, t).unwrap(),
            &[
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(R, R, 0.0),
                Point3::new(0.0, R, 0.0),
            ],
        )
    }

    /// scx-repair's narrow bump (PF2258): the edge from `(0, 0, 0)` to `(10, 0, 0)` a cubic on
    /// `[0, 1]` with a bump of `2e-6` in `y` over knots `1e-6` apart about `1/2`, within the
    /// zone (`1e-5`); its radius there (about `2.5e-5`) fails test 14 (tolerance about
    /// `1e-3`), and the trim's test 13. Only a refit mends it at the import's accuracy.
    fn bump_sheet() -> Brep {
        let (a, w) = (2e-6, 1e-6);
        let lerp = |t: f64| [10.0 * t, 0.0, 0.0];
        let bump = |t: f64, dy: f64| [10.0 * t, dy, 0.0];
        let knots = [
            0.0,
            0.0,
            0.0,
            0.0,
            0.25,
            0.5 - 2.0 * w,
            0.5 - w,
            0.5,
            0.5 + w,
            0.5 + 2.0 * w,
            0.75,
            1.0,
            1.0,
            1.0,
            1.0,
        ];
        let points = vec![
            lerp(0.0),
            lerp(0.08),
            lerp(0.20),
            lerp(0.35),
            bump(0.5 - w, 0.3 * a),
            bump(0.5, a),
            bump(0.5 + w, 0.3 * a),
            lerp(0.65),
            lerp(0.80),
            lerp(0.92),
            lerp(1.0),
        ];
        let kv = KnotVector::new(3, knots.to_vec()).unwrap();
        let first = Curve::Nurbs(Arc::new(NurbsCurve::new(kv, points, None).unwrap()));
        sheet(
            &first,
            Extent1d::new(0.0, 1.0).unwrap(),
            &[
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(10.0, 0.0, 0.0),
                Point3::new(10.0, 10.0, 0.0),
                Point3::new(0.0, 10.0, 0.0),
            ],
        )
    }

    /// `body` written to a file and imported with healing, its one body.
    fn round_trip(body: &Brep, cx: &mut Cx<'_>) -> Built {
        let w = write_bodies(
            "part",
            &[Body::new("sheet", body)],
            &WriteOptions::default(),
            cx,
        )
        .unwrap();
        let ex = scx_p21::parse(&w.into_parts().0.text).unwrap().exchange;
        let read = import(&ex, &ReadOptions::default().healing(), cx).unwrap();
        read.built.into_iter().next().unwrap()
    }

    /// `b` as if its file gave it by a ball: no solid by construction is known to need a heal.
    fn with_source(mut b: Built) -> Built {
        b.source_solid = Some(Box::new(crate::SourceSolid {
            entity: b.entity,
            solid: scx_p21::part42::geom::Solid::Sphere {
                radius: 1.0,
                centre: [0.0; 3],
            },
        }));
        b
    }

    /// PF2127: the compressed sheet written and read back imports clean, and its shape tests
    /// pass too, as in the pin (`heal_curve_cusps_keeps_smooth_compressed_domain_curve_and_trim`:
    /// 0 failures): its edge passes test 14 (row PF4510) and its trim the sharp test (row
    /// PF4556, the pin's `bounded_radius_tol` on the mapped box, WR-560). The cusp step a faulty
    /// import runs leaves it as built, with no note.
    ///
    /// Changed on purpose with row PF4556: before, the trim failed its sharp test against the
    /// speed's tolerance and the cusp step healed it (3 edges, the note made). The cusp step's
    /// heal on an import is still proved by `a_refit_at_import_accuracy_heals_with_its_trim`.
    #[test]
    fn a_compressed_import_is_clean_and_the_cusp_step_leaves_it() {
        let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
        let mut scratch = Scratch::default();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let b = round_trip(&compressed_sheet(), &mut cx);
        assert!(b.findings.list.is_empty(), "{:?}", b.findings);
        let shapes = scx_check::shapes(&b.body, &[], &mut cx).unwrap();
        assert!(shapes.is_clean(), "{shapes:?}");
        let edges = b.edges.len();
        let b = with_source(b);
        let h = cusps_healed(b, &mut cx);
        assert!(h.source_solid.is_some());
        assert!(
            h.notes
                .iter()
                .all(|n| !matches!(n, Note::CuspsHealed { .. }))
        );
        assert!(h.findings.list.is_empty(), "{:?}", h.findings);
        assert_eq!(h.edges.len(), edges);
    }

    /// PF2258, a refit at the import's accuracy: the narrow bump written and read back keeps
    /// its test 14 failure (the import check is clean, so the cusp step is run as a faulty
    /// import runs it). No exact edit mends it (the interval is the edge's length, a split
    /// leaves sharp pieces), so the refit within the zone takes the bump out and the trim
    /// sync gives the use the candidate's own pcurve: fewer shape failures on the edge, the
    /// shapes clean after, no import finding, the edge kept (not split) with a new curve.
    /// Refused on main: no fit of the pin's traces followed the refit within the zone.
    #[test]
    fn a_refit_at_import_accuracy_heals_with_its_trim() {
        let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
        let mut scratch = Scratch::default();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let b = round_trip(&bump_sheet(), &mut cx);
        assert!(b.findings.list.is_empty(), "{:?}", b.findings);
        let shapes = scx_check::shapes(&b.body, &[], &mut cx).unwrap();
        assert!(shapes.list.iter().any(scx_repair::mends), "{shapes:?}");
        let before: Vec<Curve> = b
            .body
            .edges()
            .filter_map(|e| match e.shape() {
                EdgeShape::Curve { curve, .. } => Some(curve.clone()),
                EdgeShape::Collapsed => None,
            })
            .collect();
        let h = cusps_healed(with_source(b), &mut cx);
        assert!(h.source_solid.is_none());
        let note = h
            .notes
            .iter()
            .find_map(|n| match *n {
                Note::CuspsHealed { before, after } => Some((before, after)),
                _ => None,
            })
            .unwrap();
        assert!(note.1 < note.0, "{note:?}");
        let after = scx_check::shapes(&h.body, &[], &mut cx).unwrap();
        assert!(after.is_clean(), "{after:?}");
        assert!(h.findings.list.is_empty(), "{:?}", h.findings);
        assert_eq!(h.body.edges().len(), 4);
        let changed = h
            .body
            .edges()
            .filter(|e| match e.shape() {
                EdgeShape::Curve { curve, .. } => !before.contains(curve),
                EdgeShape::Collapsed => false,
            })
            .count();
        assert_eq!(changed, 1);
        // No endpoint-only estimate for the changed interior of the spline.
        assert!(h.edge_repairs.iter().any(|r| {
            r.stage == RepairStage::HealCusps
                && r.reference == crate::EdgeReference::Kept
                && r.deviation.is_none()
        }));
    }
}
