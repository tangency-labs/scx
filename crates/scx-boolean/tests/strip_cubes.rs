// Written for solidcorex. Apache-2.0.
//! The pin's WR-614 strip cubes (tangency-labs/solidcore#1794, its `coincident_strip`): a
//! 4 mm cube A and a 4 mm cube B turned atan(0.1) about z, B's face crossing A's face y = 20 at
//! a small angle and staying within `d` of it across a strip. The crossing is fixed only to
//! the tolerance over the sine, so it is no feature: the union is one valid solid of both
//! volumes less their wedge of overlap and A less B is box A. Every volume is a closed form.
//!
//! The intersection is the wedge alone, a lump thinner than the resolution everywhere. By
//! Brett's 12-12 ruling (PF3173, "sub-resolution geometry is gone") it does not exist: the
//! intersection is empty, as the pin returns it, named by a removal warning and recorded with
//! a bound covering the wedge's closed form (refused `ThinnerThanResolution` from `PF2748`
//! to PF3173, under the 12-10 ruling's (c)), wherever the wedge is proved under the zone
//! (thin-review-2: the dropped pieces' corners over the other face's plane, or the lump's
//! depth at a dipped edge's ends; a recorded accuracy does not widen the resolution). So it
//! is below the collapse offsets (d 1e-7 to 5e-7), where B's corner edge is read as lying on
//! A's face and dipping through it (`PF2867`). With straight NURBS edges the wedge's pieces
//! are read as lone pieces (`PF2867`) with no such bound: refused.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_boolean::{BooleanOp, NoItems, boolean};
use scx_brep::op::{Cx, Done, NoTrace, Removal, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document};
use scx_check::{Contacts, ContractError};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::block;

const SIDE: f64 = 4.0;
const SLOPE: f64 = 0.1;

/// The block on `frame` with edges `size`.
fn blk(frame: &Frame, size: [f64; 3]) -> Brep {
    block(frame, size.map(Length::from_mm), &Document::default())
        .unwrap()
        .body
}

/// A: `width` along x from (-2, 16, 0), 4 deep and high.
fn a_box(width: f64) -> Brep {
    let f = Frame::new(
        Point3::new(-2.0, 16.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    blk(&f, [width, SIDE, SIDE])
}

/// B: a 4 mm cube turned atan(0.1) about z, its face toward A crossing y = 20 at
/// x = 2 - d / 0.1, its corner edge at x = 2 - 2 d / 0.1, d below y = 20.
fn b_box(d: f64) -> Brep {
    let turn = fmath::atan(SLOPE);
    let half = d / SLOPE;
    let f = Frame::new(
        Point3::new(2.0 - 2.0 * half, 20.0 - d, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(fmath::cos(turn), fmath::sin(turn), 0.0),
    )
    .unwrap();
    blk(&f, [SIDE; 3])
}

/// The wedge A and B share.
fn overlap(d: f64) -> f64 {
    0.5 * (d / SLOPE + SLOPE * d) * d * SIDE
}

fn run(a: &Brep, b: &Brep, op: BooleanOp) -> Result<Brep, String> {
    let doc = Document::default();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let body = boolean(a, b, op, &mut cx)
        .map_err(|e| format!("{op:?} refused: {e:?}"))?
        .body;
    // An empty result has nothing to check.
    if body.faces().len() == 0 {
        return Ok(body);
    }
    match scx_check::contract(&body, &mut cx, Contacts::Radial) {
        Ok(_) | Err(ContractError::Mass(_)) => Ok(body),
        Err(e) => Err(format!("{op:?}: {e:?}")),
    }
}

fn volume(body: &Brep) -> f64 {
    scx_mass::volume(
        body,
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn solids(body: &Brep) -> usize {
    body.regions().filter(|r| r.is_solid()).count()
}

fn counts(b: &Brep) -> [usize; 3] {
    [b.faces().count(), b.edges().count(), b.vertices().count()]
}

/// `a ∩ b`, with its report.
fn intersect(a: &Brep, b: &Brep) -> Result<Done<NoItems>, String> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, BooleanOp::Intersect, &mut cx).map_err(|e| format!("Intersect refused: {e:?}"))
}

/// What is wrong, if anything, with `a ∩ b` as the wedge gone (PF3173): empty, a removal
/// named, the records' bound no less than `exact`, the wedge's closed form.
fn wedge_gone(a: &Brep, b: &Brep, exact: f64) -> Option<String> {
    match intersect(a, b) {
        Err(e) => Some(e),
        Ok(d) if d.body.faces().len() != 0 || solids(&d.body) != 0 => {
            Some(format!("intersection {:?}", counts(&d.body)))
        }
        Ok(d) if crate::x::removed_named(&d) == 0 => Some("intersection unnamed".to_owned()),
        Ok(d) if crate::x::removed_bound(&d) < exact => Some(format!(
            "intersection bound {} < {exact}",
            crate::x::removed_bound(&d)
        )),
        Ok(_) => None,
    }
}

/// The union is `regions` valid solids of `|A| + 64 - overlap`, the intersection the wedge
/// gone (empty, named and recorded) where `lump` (else empty unnamed), and A less B box A of
/// `|A| - overlap`, each to 1e-6 (the pin's accuracy). What failed.
fn strip_cases(width: f64, d: f64, regions: usize, lump: bool) -> Vec<String> {
    let mut failed = Vec::new();
    let (a, b) = (a_box(width), b_box(d));
    let at = format!("A {width}, d {d}");
    match run(&a, &b, BooleanOp::Union) {
        Err(e) => failed.push(format!("{at}: {e}")),
        Ok(u) => {
            let want = width * SIDE * SIDE + SIDE * SIDE * SIDE - overlap(d);
            let v = volume(&u);
            if solids(&u) != regions || (v - want).abs() > 1e-6 * want {
                failed.push(format!(
                    "{at}: union {:?}, {} solids, volume {v} (want {want})",
                    counts(&u),
                    solids(&u)
                ));
            }
        }
    }
    if lump {
        if let Some(e) = wedge_gone(&a, &b, overlap(d)) {
            failed.push(format!("{at}: {e}"));
        }
    } else {
        match run(&a, &b, BooleanOp::Intersect) {
            Err(e) => failed.push(format!("{at}: {e}")),
            Ok(i) if i.faces().len() != 0 || solids(&i) != 0 => {
                failed.push(format!("{at}: intersection {:?}", counts(&i)));
            }
            Ok(_) => {}
        }
    }
    match run(&a, &b, BooleanOp::Subtract) {
        Err(e) => failed.push(format!("{at}: {e}")),
        Ok(s) => {
            let want = width * SIDE * SIDE - overlap(d);
            let v = volume(&s);
            if counts(&s) != [6, 12, 8] || solids(&s) != 1 || (v - want).abs() > 1e-6 * want {
                failed.push(format!(
                    "{at}: difference {:?}, volume {v} (want {want})",
                    counts(&s)
                ));
            }
        }
    }
    failed
}

/// PF7598: the wedge a wide A (12) and B have in common. The smaller face of a lost pair is B's, 4 by 4,
/// so its area is read there. A pair of planes square to each other has no height over the first: its
/// amount is an estimate and says so. With B first the intersection is refused, thinner than the
/// resolution, so only this order is asked.
#[test]
fn a_wedge_lost_beside_a_wider_box_is_read_on_the_smaller_face() {
    for d in [1e-5, 5e-6, 2.5e-6] {
        let (a, b) = (a_box(12.0), b_box(d));
        assert_eq!(wedge_gone(&a, &b, overlap(d)), None, "d {d}");
        let done = intersect(&a, &b).unwrap();
        for r in done.body.removed() {
            assert!(r.area <= 1.01 * SIDE * SIDE, "d {d}: {r:?}");
            match r.owed {
                // An area times twice the resolution holds any estimate.
                Some(Owed::FilmLocal) => {
                    assert!(r.bound <= 2.0 * r.area * 1e-5, "d {d}: {r:?}");
                }
                // Between the two faces at a slope of 0.1, along all the leaning walls: a
                // bound, but as loose as the boxes are large (PF8480).
                None => assert!(r.bound >= overlap(d), "d {d}: {r:?}"),
                Some(_) => panic!("d {d}: {r:?}"),
            }
        }
        let owes = done.body.removed().iter().any(|r| r.owed.is_some());
        assert!(owes, "d {d}");
    }
}

/// The narrow A ([-2, 2]) at the pin's offsets from 1e-5 down to 1.2e-6: one solid, the
/// intersection the wedge gone (the pin: empty), A less B box A
/// (the pin's
/// `wr_614_strip_union_is_one_solid_and_intersection_empty_across_offsets`, which takes in
/// its `wr_614_all_booleans_at_1e5_and_5e6`). The crossing is inside the coincident pair, so
/// no section. At 9.99e-6 and 1e-5 (the reach itself) the line where B's side face crosses
/// A's face y = 20 stands 1.004 d from B's corner edge, which lies on A's face, so a sample
/// reads it past the reach of that edge; its two ends are that edge's vertices, so it is that
/// edge (`faceface::line_on_line`, PF1159; was `Defect(Trace)` on A's face y = 20).
#[test]
fn a_strip_union_is_one_solid_and_its_intersection_gone_across_offsets() {
    let failed: Vec<String> = [
        1e-5, 9.99e-6, 9e-6, 7.4e-6, 5e-6, 3e-6, 2e-6, 1.5e-6, 1.2e-6,
    ]
    .into_iter()
    .flat_map(|d| strip_cases(SIDE, d, 1, true))
    .collect();
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}

/// Below the offsets where B's corner and the crossing are within the reach of each other,
/// they are one point: the union is the two boxes touching along a line, two solids (the
/// pin's `wr_614_union_below_the_collapse_offsets_is_two_touching_solids`, at its wide 5e-7;
/// the narrow box at 3e-7 and 1e-7, below the pin's 8e-7 and 5e-7, which scx's reach of half
/// the pin's tolerance puts above the collapse and still refuses). B's corner edge, lying on
/// A's face y = 20 (inside it for the wide A, along its corner edge for the narrow), stands
/// `d` inside A with both its faces rising to that face: the wedge is a lump of both cubes
/// under the edge's depth, and the intersection is it gone (`PF2867`, PF3173; the pin:
/// empty).
#[test]
fn below_the_collapse_offsets_the_union_is_two_touching_solids_and_the_intersection_gone() {
    let failed: Vec<String> = [(12.0, 5e-7), (SIDE, 3e-7), (SIDE, 1e-7)]
        .into_iter()
        .flat_map(|(width, d)| strip_cases(width, d, 2, true))
        .collect();
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}

/// The wide A's face y = 20 with B's corner edge on it exactly (d 0: the cubes touch along
/// that line, nothing of both) and dipped 3e-7 through it (`PF2867`): the intersection is
/// empty at the touch, unnamed, and at the dip the wedge gone, named and recorded (PF3173).
#[test]
fn a_corner_edge_on_the_face_intersects_empty_and_dipped_through_it_is_gone() {
    let a = a_box(12.0);
    match intersect(&a, &b_box(0.0)) {
        Ok(i) => {
            assert_eq!(counts(&i.body), [0, 0, 0], "touch");
            assert_eq!(crate::x::removed_named(&i), 0, "touch");
        }
        Err(e) => panic!("touch: {e}"),
    }
    let got = wedge_gone(&a, &b_box(3e-7), overlap(3e-7));
    assert!(got.is_none(), "dip: {got:?}");
}

/// The wider A (12 along x): its face y = 20 goes on past the crossing, which is an exit and
/// stays. At each end of it, the crossing's end and the end of B's corner edge on A's edge
/// are one place, and the crossing ends where it meets A's edge. Between the crossing and B's
/// corner edge, A's and B's faces are one strip, each corner within the reach of the other's
/// plane. So the union is one valid solid of 11 faces, 27 edges and 18 vertices, the
/// intersection is the wedge gone (PF3173; the pin: empty)
/// and A less B is box A, at the pin's offsets from 9e-6 down to 2.5e-6
/// and at 1.5e-6 (the pin's `wr_614_wider_protruding_box_keeps_exit_crossing` and
/// `wr_614_wider_box_union_is_one_solid_and_intersection_empty_across_offsets`), and at
/// 9.99e-6 and the reach 1e-5 (PF1159, as the narrow A).
#[test]
fn a_wider_box_union_keeps_the_exit_crossing_across_offsets() {
    let mut failed = Vec::new();
    for d in [
        1e-5, 9.99e-6, 9e-6, 7.45e-6, 7.4e-6, 5e-6, 3e-6, 2.5e-6, 1.5e-6,
    ] {
        failed.extend(strip_cases(12.0, d, 1, true));
        match run(&a_box(12.0), &b_box(d), BooleanOp::Union) {
            Ok(u) if counts(&u) != [11, 27, 18] => {
                failed.push(format!("d {d}: union {:?}", counts(&u)));
            }
            _ => {}
        }
    }
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}

/// The wider A less B (PF3958 fix round): B's wedge would cut a notch in A's face y = 20 under
/// the resolution, one strip with B's face, so it is filled (a void lump, closed, as a dent is,
/// PF3875) and named exactly once: one warning, one record, its bound no less than the wedge.
/// The corner's slivers named on other pieces of the same faces (collapsed) do not stand for
/// it; the notch was filled unnamed while they did.
#[test]
fn a_wider_box_less_the_strip_names_its_notch_once() {
    let closed = WarningKind::FeatureRemoved {
        how: Removal::Closed,
    };
    let mut failed = Vec::new();
    for d in [
        1e-5, 9.99e-6, 9e-6, 7.45e-6, 7.4e-6, 5e-6, 3e-6, 2.5e-6, 1.5e-6,
    ] {
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let got = match boolean(&a_box(12.0), &b_box(d), BooleanOp::Subtract, &mut cx) {
            Ok(got) => got,
            Err(e) => {
                failed.push(format!("d {d}: {e:?}"));
                continue;
            }
        };
        let named = got
            .report
            .warnings
            .iter()
            .filter(|w| w.kind == closed)
            .count();
        let records: Vec<_> = got
            .body
            .removed()
            .iter()
            .filter(|r| r.how == Removal::Closed)
            .collect();
        let bound: f64 = records.iter().map(|r| r.bound).sum();
        if named != 1 || records.len() != 1 || bound < overlap(d) {
            failed.push(format!(
                "d {d}: named {named}, records {records:?}, bound {bound} < {}",
                overlap(d)
            ));
        }
    }
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}

/// The wider A less a pocket [2, 3] x [19, 21] x `cut` beside the crossing, and B cut to z in
/// [`z0`, `z0` + `h`]: what failed of `ops` among the union (one solid of
/// `|A| + 16 h - overlap`), the intersection (the wedge gone, PF3173; the pin: empty) and A
/// less B (one solid of `|A| - overlap`), each volume to 1e-6.
fn pocketed_cases(d: f64, cut: (f64, f64), z0: f64, h: f64, ops: &[BooleanOp]) -> Vec<String> {
    let mut failed = Vec::new();
    let at = format!("pocket z {cut:?}, d {d}");
    let pocket = Frame::new(
        Point3::new(2.0, 19.0, cut.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let a = run(
        &a_box(12.0),
        &blk(&pocket, [1.0, 2.0, cut.1 - cut.0]),
        BooleanOp::Subtract,
    )
    .unwrap();
    let va = 12.0 * SIDE * SIDE - (cut.1 - cut.0).min(SIDE - cut.0);
    let turn = fmath::atan(SLOPE);
    let half = d / SLOPE;
    let f = Frame::new(
        Point3::new(2.0 - 2.0 * half, 20.0 - d, z0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(fmath::cos(turn), fmath::sin(turn), 0.0),
    )
    .unwrap();
    let b = blk(&f, [SIDE, SIDE, h]);
    let overlap = overlap(d) / SIDE * h;
    for (op, want) in [
        (BooleanOp::Union, Some(va + SIDE * SIDE * h - overlap)),
        (BooleanOp::Intersect, None),
        (BooleanOp::Subtract, Some(va - overlap)),
    ] {
        if !ops.contains(&op) {
            continue;
        }
        if want.is_none() {
            if let Some(e) = wedge_gone(&a, &b, overlap) {
                failed.push(format!("{at}: {e}"));
            }
            continue;
        }
        match (run(&a, &b, op), want) {
            (_, None) => {}
            (Err(e), _) => failed.push(format!("{at}: {e}")),
            (Ok(r), Some(want)) => {
                let v = volume(&r);
                if solids(&r) != 1 || (v - want).abs() > 1e-6 * want {
                    failed.push(format!(
                        "{at}: {op:?} {:?}, {} solids, volume {v} (want {want})",
                        counts(&r),
                        solids(&r)
                    ));
                }
            }
        }
    }
    failed
}

/// A real exit beside an edge that looks like a bound: a hole in A's face y = 20 (an inner
/// loop) and a reentrant notch (its outer loop) each put a straight edge within the reach of
/// B's face's plane, spanning B's height and facing the crossing, while A's face goes on
/// past it: the crossing stays (the pin's
/// `wr_614_wider_box_with_a_hole_or_notch_keeps_exit_crossing`, at 5e-6 and at the pin's
/// 1e-5, scx's reach itself, PF1159). The intersection is the wedge gone (PF3173; the pin:
/// empty) and A less B is one solid
/// (PF1074: the edge's end beside the crossing on the line where the planes cross is that
/// crossing, `faceface::on_edge_of`); all three were `Defect(Trace)`.
#[test]
fn a_wider_box_with_a_hole_or_notch_keeps_the_exit_crossing() {
    let ops = [BooleanOp::Intersect, BooleanOp::Subtract];
    let failed: Vec<String> = [((0.5, 3.5), 1.0, 2.0), ((2.0, 5.0), 2.5, 1.0)]
        .into_iter()
        .flat_map(|(cut, z0, h)| [5e-6, 1e-5].map(|d| pocketed_cases(d, cut, z0, h, &ops)))
        .flatten()
        .collect();
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}

/// The union of the same: one solid (PF1074 part 2). B's bottom (or top) edge crosses A's
/// face y = 20 at 0.1 rad, within reach of it on both sides of the crossing: from B's corner
/// to the crossing (the wedge side, where a dropped section gives the stretch) and from the
/// crossing to the hole's edge 5e-5 on (the gap side, `faceface::crossing_runs`). Without
/// the gap side's lying piece A's gap strip never formed (`Defect(Build)`).
#[test]
fn a_wider_box_with_a_hole_or_notch_unions_to_one_solid() {
    let failed: Vec<String> = [((0.5, 3.5), 1.0, 2.0), ((2.0, 5.0), 2.5, 1.0)]
        .into_iter()
        .flat_map(|(cut, z0, h)| {
            [5e-6, 1e-5].map(|d| pocketed_cases(d, cut, z0, h, &[BooleanOp::Union]))
        })
        .flatten()
        .collect();
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}

/// The block with every edge at the accuracy `edge` and every vertex at `vertex` recorded.
fn imported(body: &Brep, edge: f64, vertex: f64) -> Brep {
    use scx_num::cert::{Basis, Recorded};
    use scx_num::units::Accuracy;
    use std::sync::Arc;
    let rec = |mm: f64| {
        Arc::new(Recorded {
            acc: Accuracy::new(Length::from_mm(mm)).unwrap(),
            basis: Basis::Measured,
        })
    };
    let mut d = body.edit();
    let edges: Vec<_> = body.edges().map(scx_brep::Edge::id).collect();
    for e in edges {
        d.edge_mut(e).unwrap().accuracy = Some(rec(edge));
    }
    let vertices: Vec<_> = body.vertices().map(scx_brep::Vertex::id).collect();
    for v in vertices {
        d.vertex_mut(v).unwrap().accuracy = Some(rec(vertex));
    }
    d.finish(&Document::default()).unwrap().0
}

/// The pin's `wr_614_imported_tolerances_union_and_intersection_at_5e6` (#1794's imported
/// tolerances): every edge of both cubes at the accuracy 1e-5 and every vertex at 1.5e-5. The
/// intersection is the wedge gone (PF3173; the pin: empty).
#[test]
fn imported_accuracies_union_to_one_solid_and_lose_the_intersection() {
    let mut failed = Vec::new();
    for d in [4.95e-6, 5e-6, 1e-5] {
        let (a, b) = (
            imported(&a_box(SIDE), 1e-5, 1.5e-5),
            imported(&b_box(d), 1e-5, 1.5e-5),
        );
        match run(&a, &b, BooleanOp::Union) {
            Err(e) => failed.push(format!("d {d}: {e}")),
            Ok(u) => {
                let want = 2.0 * SIDE * SIDE * SIDE - overlap(d);
                let v = volume(&u);
                if solids(&u) != 1 || (v - want).abs() > 1e-6 * want {
                    failed.push(format!(
                        "d {d}: union {:?} {} solids, volume {v}",
                        counts(&u),
                        solids(&u)
                    ));
                }
            }
        }
        if let Some(e) = wedge_gone(&a, &b, overlap(d)) {
            failed.push(format!("d {d}: {e}"));
        }
    }
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}

/// The body with every straight edge written as the degree-1 NURBS curve over the same
/// interval, as recorded bodies may carry them.
fn nurbs_lines(body: &Brep) -> Brep {
    use scx_brep::EdgeShape;
    use scx_curve::Curve;
    use scx_nurbs::{KnotVector, NurbsCurve};
    use std::sync::Arc;
    let mut d = body.edit();
    let edges: Vec<_> = body
        .edges()
        .filter_map(|e| match e.shape() {
            EdgeShape::Curve {
                curve: curve @ Curve::Line(_),
                interval,
            } => Some((e.id(), curve.clone(), *interval)),
            _ => None,
        })
        .collect();
    for (e, line, ivl) in edges {
        let (a, b) = (ivl.min(), ivl.max());
        let (p, q) = (line.point(a), line.point(b));
        let knots = KnotVector::new(1, vec![a, a, b, b]).unwrap();
        let n = NurbsCurve::new(knots, vec![[p.x, p.y, p.z], [q.x, q.y, q.z]], None).unwrap();
        if let EdgeShape::Curve { curve, .. } = &mut d.edge_mut(e).unwrap().shape {
            *curve = Curve::Nurbs(Arc::new(n));
        }
    }
    d.finish(&Document::default()).unwrap().0
}

/// The narrow strip cubes with every edge of both a degree-1 NURBS curve: the strip test
/// bounds the faces by the curves' hulls (the pin's `boundary_hulls`), so the crossing is
/// inside the coincident pair as with lines; at 9.99e-6 B's side face's crossing with A's
/// face is B's corner edge, a straight NURBS curve too (PF1159). Not at 1e-5: B's corner
/// stands at the reach itself, and a NURBS curve's hull points carry their enclosure's
/// rounding, so the strip test cannot prove the corner within the reach (the pin's strict
/// bound alike); the line's ends are exact and it passes. The intersection, the wedge alone,
/// is refused `ThinnerThanResolution` (the pin: empty): the wedge's pieces are read as lone
/// pieces lying on the other cube's faces, not a strip (`PF2867`), and no bound under the
/// zone is proved for them, so the wedge is not shown under the resolution (thin-review-2:
/// only a proved bound removes, ruling (e)).
#[test]
fn strip_cubes_with_nurbs_straight_edges_union_to_one_solid_and_refuse_the_intersection() {
    let mut failed = Vec::new();
    for d in [9.99e-6, 9e-6, 5e-6, 2e-6] {
        let (a, b) = (nurbs_lines(&a_box(SIDE)), nurbs_lines(&b_box(d)));
        match run(&a, &b, BooleanOp::Union) {
            Err(e) => failed.push(format!("d {d}: {e}")),
            Ok(u) => {
                let want = 2.0 * SIDE * SIDE * SIDE - overlap(d);
                let v = volume(&u);
                if solids(&u) != 1 || (v - want).abs() > 1e-6 * want {
                    failed.push(format!(
                        "d {d}: union {:?} {} solids, volume {v}",
                        counts(&u),
                        solids(&u)
                    ));
                }
            }
        }
        match intersect(&a, &b) {
            Err(e) if e.contains("ThinnerThanResolution") => {}
            other => failed.push(format!(
                "d {d}: intersection {:?}",
                other.map(|d| counts(&d.body))
            )),
        }
    }
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}
