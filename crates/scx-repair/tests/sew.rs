// Written for solidcorex. Apache-2.0.
//! Sewing within a gap (research 75 §8.2, RP5), on the app's fixture: the six faces of a
//! 10 x 20 x 30 box, the five that are not the top stitched into an open box, and the lid
//! lifted by `delta` above the walls, gathered into one body of two pieces whose eight free
//! edges pair up `delta` apart (the app's `A/repair.rs` test
//! `a_gap_between_faces_is_sewn_each_sewn_edge_carrying_its_gap`).
//!
//! The truth of §8.2: within the gap the box sews to a closed solid of 6 faces, 12 edges and
//! 8 vertices whose volume is within area x `delta` of 6000; each of the four sewn edges'
//! recorded accuracy is at least the closed-form gap `delta` (and no wider than the search
//! width past it), in the report's raises, the bound its use on the dropped face carries
//! certified; the check passes; the resolution
//! stays. Past the gap each of the four pairs is `TooFar`, its bracket holding `delta`.
//!
//! The app sews a 0.05 mm gap at its 1 mm cap; here the gap must be under the ratio limit
//! (1000 times the zone), so the gap fixtures run at a zone of 1e-4 mm (limit 0.1 mm).

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::collections::BTreeMap;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, Draft, EdgeId, Entity, RegionId, ShellRecord, VertexId};
use scx_check::Scope;
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Claim, Recorded};
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::Vec3;
use scx_repair::{OnItemFailure, RepairCause, RepairError, SewCause, sew};
use scx_stitch::{SolidFault, StitchError, StitchRefusal, Want, gather, open_edges, stitch};
use scx_testkit::bodies::made;

/// The zone of the gap fixtures: a 0.05 mm gap is under its ratio limit (0.1 mm).
const ZONE: f64 = 1e-4;

fn doc(zone: f64) -> Document {
    Document::with_resolution(Resolution::new(Length::from_mm(zone)).unwrap())
}

fn with_cx<T>(d: &Document, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn block(d: &Document) -> Brep {
    made::block(&Frame::WORLD, [10.0, 20.0, 30.0].map(Length::from_mm), d)
        .unwrap()
        .body
}

/// `body`'s faces, each its own sheet, the top (`top`) moved by `lift` in z.
fn sheets(body: &Brep, top: scx_brep::FaceId, lift: f64, d: &Document) -> Vec<(bool, Brep)> {
    body.faces()
        .map(|f| {
            let mut dr = Draft::new();
            let shell = dr.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
            let mut vs: BTreeMap<VertexId, VertexId> = BTreeMap::new();
            let mut es: BTreeMap<EdgeId, EdgeId> = BTreeMap::new();
            let mut rec = f.record().clone();
            for u in rec.loops.iter_mut().flat_map(|l| l.uses.iter_mut()) {
                let e = u.edge;
                if let Some(&x) = es.get(&e) {
                    u.edge = x;
                    continue;
                }
                let mut g = body.edge(e).unwrap().geometry().clone();
                for end in &mut g.ends {
                    let v = *end;
                    *end = *vs.entry(v).or_insert_with(|| {
                        dr.add_vertex(body.vertex(v).unwrap().record().clone())
                            .unwrap()
                    });
                }
                let x = dr.add_edge(g).unwrap();
                es.insert(e, x);
                u.edge = x;
            }
            rec.sides = [shell, shell];
            dr.add_face(rec).unwrap();
            let is_top = f.id() == top;
            if is_top {
                dr.transform(&Affine::translation(Vec3::new(0.0, 0.0, lift)), d)
                    .unwrap();
            }
            (is_top, dr.finish(d).map_err(|u| u.cause).unwrap().0)
        })
        .collect()
}

/// The open box and the lid `lift` above it, one body of two pieces.
fn lidded(lift: f64, d: &Document) -> Brep {
    let made = made::block(&Frame::WORLD, [10.0, 20.0, 30.0].map(Length::from_mm), d).unwrap();
    let all = sheets(&made.body, made.faces.top, lift, d);
    let walls: Vec<&Brep> = all.iter().filter(|(t, _)| !t).map(|(_, b)| b).collect();
    let lid = &all.iter().find(|(t, _)| *t).unwrap().1;
    let open = with_cx(d, |cx| stitch(&walls, Want::Sheets, cx)).unwrap();
    let open = open.done.body;
    with_cx(d, |cx| gather(&[&open, lid], cx)).unwrap().body
}

fn run(
    b: &Brep,
    gap: f64,
    mode: OnItemFailure,
) -> Result<scx_brep::op::Done<SewCause>, RepairError> {
    let d = Document::with_resolution(b.resolution());
    with_cx(&d, |cx| sew(b, Length::from_mm(gap), mode, cx))
}

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn area(b: &Brep) -> f64 {
    scx_mass::area(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn counts(b: &Brep) -> (usize, usize, usize) {
    (b.faces().count(), b.edges().count(), b.vertices().count())
}

#[test]
fn the_fixture_is_two_pieces_with_eight_free_edges() {
    let d = doc(ZONE);
    let b = lidded(0.05, &d);
    assert_eq!(counts(&b), (6, 16, 12));
    assert_eq!(open_edges(&b).len(), 8);
}

#[test]
fn a_gap_within_the_asked_one_is_sewn_each_sewn_edge_carrying_its_gap() {
    let d = doc(ZONE);
    for (delta, gap) in [(0.05, 0.08), (0.01, 0.08), (0.002, 0.005)] {
        let b = lidded(delta, &d);
        let done = run(&b, gap, OnItemFailure::Stop).unwrap();
        let s = &done.body;
        assert_eq!(counts(s), (6, 12, 8), "{delta}");
        assert!(open_edges(s).is_empty(), "{delta}");
        assert!(done.report.skipped.is_empty(), "{delta}");
        assert_eq!(s.resolution(), b.resolution());

        let v = volume(s);
        let bound = area(s) * delta;
        assert!(
            (v - 6000.0).abs() <= bound,
            "{delta}: volume {v}, bound {bound}"
        );

        // The four sewn edges, raised in the report to their certified gap.
        let raised: Vec<_> = done
            .report
            .raised
            .iter()
            .filter_map(|r| match r.entity {
                Entity::Edge(e) => Some((e, r.after.length().mm())),
                _ => None,
            })
            .collect();
        assert_eq!(raised.len(), 4, "{delta}: {raised:?}");
        let width = 1e-3 * gap + ZONE;
        for &(e, after) in &raised {
            assert!(after >= delta && after <= delta + width, "{delta}: {after}");
            let rec: &Recorded = s.edge(e).unwrap().accuracy().unwrap();
            assert_eq!(rec.acc.length().mm(), after);
            // The edge's use on the dropped face carries the certificate: its lift's gap
            // from the kept curve, `PcurveOnSurface`, the edge's accuracy.
            let certs: Vec<f64> = s
                .faces()
                .flat_map(|f| f.uses().collect::<Vec<_>>())
                .filter(|u| u.edge().id() == e)
                .filter_map(|u| u.bound())
                .map(|b| {
                    let Basis::Certified(c) = &b.basis else {
                        panic!("{delta}: {b:?}")
                    };
                    assert_eq!(c.claim, Claim::PcurveOnSurface);
                    c.bound.mm()
                })
                .collect();
            assert_eq!(certs, vec![after], "{delta}");
        }
        // Every other edge keeps the zone: only the sewn ones carry the gap.
        let loose = s
            .edges()
            .filter(|e| e.accuracy().is_some_and(|r| r.acc.length().mm() > ZONE))
            .count();
        assert_eq!(loose, 4, "{delta}");

        let findings = with_cx(&d, |cx| scx_check::check(s, cx, Scope::Import)).unwrap();
        assert!(findings.is_clean(), "{delta}: {:?}", findings.list);
        // Closed: the result is a solid.
        assert_eq!(s.regions().filter(|r| r.is_solid()).count(), 1, "{delta}");
    }
}

#[test]
fn a_gap_wider_than_asked_is_too_far_with_its_bracket() {
    let d = doc(ZONE);
    let (delta, gap) = (0.05, 0.01);
    let b = lidded(delta, &d);

    let done = run(&b, gap, OnItemFailure::Skip).unwrap();
    assert_eq!(done.report.skipped.len(), 4, "{:?}", done.report.skipped);
    assert_eq!(open_edges(&done.body).len(), 8);
    for (k, s) in done.report.skipped.iter().enumerate() {
        assert_eq!((s.item, s.round), (k, 1));
        let SewCause::TooFar {
            gap: bracket,
            allowed,
            ..
        } = &s.cause
        else {
            panic!("{:?}", s.cause)
        };
        assert_eq!(allowed.mm(), gap);
        assert!(
            bracket.lower() <= delta && delta <= bracket.upper(),
            "{bracket:?}"
        );
        assert!(bracket.upper() - bracket.lower() <= 1e-3 * gap + 1e-12);
        let resize = s.cause.resize().unwrap().mm();
        assert!(resize > gap && resize >= delta, "{resize}");
    }
    // In order of the lowest input edge, each pair once.
    let lows: Vec<EdgeId> = done
        .report
        .skipped
        .iter()
        .map(|s| match &s.cause {
            SewCause::TooFar { edges, .. } => edges[0],
            c => panic!("{c:?}"),
        })
        .collect();
    assert!(lows.windows(2).all(|w| w[0] < w[1]), "{lows:?}");

    // The resize sews it.
    let resize = done.report.skipped[0].cause.resize().unwrap().mm();
    let again = run(&b, resize.max(0.06), OnItemFailure::Stop).unwrap();
    assert!(open_edges(&again.body).is_empty());

    let first = done.report.skipped[0].cause.clone();
    assert_eq!(
        run(&b, gap, OnItemFailure::Stop).unwrap_err(),
        RepairError::Cause(RepairCause::Sew(first))
    );
    match run(&b, gap, OnItemFailure::Collect).unwrap_err() {
        RepairError::Items(items) => {
            assert_eq!(items.len(), 4);
            for (i, s) in items.iter().zip(&done.report.skipped) {
                assert_eq!(i.cause, RepairCause::Sew(s.cause.clone()));
            }
        }
        e => panic!("{e:?}"),
    }
}

#[test]
fn a_closed_part_is_returned_as_it_is() {
    let d = Document::default();
    let b = block(&d);
    let done = run(&b, 0.005, OnItemFailure::Stop).unwrap();
    assert_eq!(counts(&done.body), (6, 12, 8));
    assert!(done.report.skipped.is_empty() && done.report.raised.is_empty());
    assert!((volume(&done.body) - 6000.0).abs() < 1e-6);
}

#[test]
fn a_gap_not_finite_not_above_zero_or_at_the_limit_is_refused() {
    let d = Document::default();
    let b = block(&d);
    let limit = 1000.0 * d.resolution().zone().mm();
    for gap in [0.0, -1.0, limit, 2.0, f64::NAN, f64::INFINITY] {
        match run(&b, gap, OnItemFailure::Stop).unwrap_err() {
            RepairError::Cause(RepairCause::Gap { limit: l, .. }) => assert_eq!(l.mm(), limit),
            e => panic!("{gap}: {e:?}"),
        }
    }
}

#[test]
fn a_body_of_another_document_is_refused() {
    let b = lidded(0.05, &doc(ZONE));
    let other = Document::default();
    assert_eq!(
        with_cx(&other, |cx| sew(
            &b,
            Length::from_mm(0.08),
            OnItemFailure::Stop,
            cx
        ))
        .unwrap_err(),
        RepairError::Cause(RepairCause::OtherDocument)
    );
}

#[test]
fn sew_is_deterministic() {
    let d = doc(ZONE);
    let b = lidded(0.05, &d);
    let one = run(&b, 0.08, OnItemFailure::Stop).unwrap();
    let two = run(&b, 0.08, OnItemFailure::Stop).unwrap();
    assert_eq!(one.report.raised, two.report.raised);
    assert_eq!(one.report.work, two.report.work);
    let ids = |b: &Brep| b.edges().map(|e| e.id()).collect::<Vec<_>>();
    assert_eq!(ids(&one.body), ids(&two.body));
    let far1 = run(&b, 0.01, OnItemFailure::Skip).unwrap();
    let far2 = run(&b, 0.01, OnItemFailure::Skip).unwrap();
    assert_eq!(far1.report.skipped, far2.report.skipped);
}

#[test]
fn a_cancelled_sew_is_cancelled() {
    let d = doc(ZONE);
    let b = lidded(0.05, &d);
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    stop.set();
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    assert_eq!(
        sew(&b, Length::from_mm(0.08), OnItemFailure::Stop, &mut cx).unwrap_err(),
        RepairError::Cancelled
    );
}

/// The top face of a `side` cube at `x0` in x, as its own sheet.
fn square(x0: f64, side: f64, d: &Document) -> Brep {
    let at = Frame::new(
        scx_num::vector3d::Point3::new(x0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let made = made::block(&at, [side; 3].map(Length::from_mm), d).unwrap();
    let top = made.faces.top;
    sheets(&made.body, top, 0.0, d)
        .into_iter()
        .find(|(t, _)| *t)
        .unwrap()
        .1
}

/// The pin's `sheets_sewn_across_a_wide_gap_pass_the_check_on_their_edge_tolerances`
/// (#24219, #17295: `surface.stitch` at 0.05 and 0.1): two 2 mm squares `0.95 tol` apart, at
/// the default resolution (a ratio limit of 0.01 mm). The pin sews them and raises the body's
/// tolerance to cover the seam (`cover_widest_tolerance`). scx keeps one resolution per
/// document (ruled 12-05): the sew refuses the gap with the resolution that takes it, the
/// caller moves the gathered sheets there (`rebase`) and sews in a document of that
/// resolution: 2 faces and 7 edges, the check clean, the seam's ends raised to the gap.
#[test]
fn sheets_across_a_gap_past_the_ratio_limit_sew_once_rebased_to_the_zone_the_refusal_names() {
    let d = Document::default();
    let side = 2.0;
    for tol in [0.02, 0.05, 0.1] {
        let gap = 0.95 * tol;
        let (a, b) = (square(0.0, side, &d), square(side + gap, side, &d));
        let both = with_cx(&d, |cx| gather(&[&a, &b], cx)).unwrap().body;
        let zone = match run(&both, tol, OnItemFailure::Stop).unwrap_err() {
            RepairError::Cause(RepairCause::Gap {
                zone: Some(zone), ..
            }) => zone,
            e => panic!("tolerance {tol}: {e:?}"),
        };
        assert!(1000.0 * zone.zone().mm() > tol, "tolerance {tol}: {zone:?}");
        let moved = with_cx(&d, |cx| scx_stitch::rebase(&both, zone, cx))
            .unwrap()
            .done
            .body;
        let done = run(&moved, tol, OnItemFailure::Stop).unwrap();
        let s = &done.body;
        assert_eq!(
            (s.faces().count(), s.edges().count()),
            (2, 7),
            "tolerance {tol}"
        );
        assert_eq!(s.resolution(), zone);
        // The squares lie in one plane, so the kept seam lies on both faces: the gap is
        // taken up at its two ends, each vertex raised to how far the merge moved it.
        assert_eq!(s.edges().filter(|e| e.fins().len() == 2).count(), 1);
        let raised: Vec<f64> = done
            .report
            .raised
            .iter()
            .filter(|r| matches!(r.entity, Entity::Vertex(_)))
            .map(|r| r.after.length().mm())
            .collect();
        assert_eq!(raised.len(), 2, "tolerance {tol}: {:?}", done.report.raised);
        for r in raised {
            // `gap` up to the rounding of the corners placed at `side + gap`
            assert!(
                r >= gap - 1e-12 && r < tol,
                "tolerance {tol}: vertex raised to {r}"
            );
        }
        let nd = Document::with_resolution(zone);
        let findings = with_cx(&nd, |cx| scx_check::check(s, cx, Scope::Import)).unwrap();
        assert!(findings.is_clean(), "tolerance {tol}: {:?}", findings.list);
    }
}

/// A gap not finite or not above zero names no resolution; one at or past the limit does.
#[test]
fn the_gap_refusal_names_a_resolution_only_for_a_gap_one_takes() {
    let d = Document::default();
    let b = block(&d);
    let limit = 1000.0 * d.resolution().zone().mm();
    for (gap, takes) in [
        (0.0, false),
        (-1.0, false),
        (f64::NAN, false),
        (f64::INFINITY, false),
        (limit, true),
        (2.0, true),
    ] {
        match run(&b, gap, OnItemFailure::Stop).unwrap_err() {
            RepairError::Cause(RepairCause::Gap { zone, .. }) => {
                assert_eq!(zone.is_some(), takes, "{gap}");
                if let Some(z) = zone {
                    assert!(1000.0 * z.zone().mm() > gap, "{gap}: {z:?}");
                }
            }
            e => panic!("{gap}: {e:?}"),
        }
    }
}

/// The pin's `fill_closed_shell` (stitch): a closed shell that came in already glued, with
/// no solid region (six sheets joined edge to edge), is made a solid by the sew: the space
/// it encloses is material.
#[test]
fn a_closed_shell_with_no_solid_region_is_sewn_into_a_solid() {
    let d = Document::default();
    let made = made::block(&Frame::WORLD, [10.0, 20.0, 30.0].map(Length::from_mm), &d).unwrap();
    let all = sheets(&made.body, made.faces.top, 0.0, &d);
    let faces: Vec<&Brep> = all.iter().map(|(_, b)| b).collect();
    let shell = with_cx(&d, |cx| stitch(&faces, Want::Sheets, cx))
        .unwrap()
        .done
        .body;
    assert!(open_edges(&shell).is_empty());
    assert_eq!(shell.regions().filter(|r| r.is_solid()).count(), 0);
    let done = run(&shell, 0.005, OnItemFailure::Stop).unwrap();
    assert_eq!(counts(&done.body), (6, 12, 8));
    assert_eq!(done.body.regions().filter(|r| r.is_solid()).count(), 1);
    assert!((volume(&done.body) - 6000.0).abs() < 1e-6);
}

/// #30637 (`a_lifted_cube_lid_sews_only_within_the_requested_tolerance`): the lid lifted 1e-5,
/// 2e-5 or 5e-5 sews shut (6 faces, 12 edges, 8 vertices, no open edge) only when the asked gap
/// is wider than the lift; asked 1e-6 or 1e-9 it stays two pieces (6, 16, 12, eight open
/// edges), the edges' own accuracies never widening what is asked. At a zone of 1e-6, so
/// every lift is above the zone and under the ratio limit (1e-3).
#[test]
fn a_lifted_lid_sews_only_within_the_asked_gap() {
    let d = doc(1e-6);
    for lift in [1e-5, 2e-5, 5e-5] {
        let b = lidded(lift, &d);
        for gap in [1e-4, 1e-6, 1e-9] {
            let done = run(&b, gap, OnItemFailure::Skip).unwrap();
            let joins = lift < gap;
            let s = &done.body;
            assert_eq!(
                counts(s),
                if joins { (6, 12, 8) } else { (6, 16, 12) },
                "lift {lift}, gap {gap}"
            );
            assert_eq!(
                open_edges(s).len(),
                if joins { 0 } else { 8 },
                "lift {lift}, gap {gap}"
            );
            assert_eq!(
                done.report.skipped.is_empty(),
                joins,
                "lift {lift}, gap {gap}"
            );
        }
    }
}

/// Two boxes with four of their sides flush that run 5 into each other: told apart by their edges,
/// and refused as solids. The sew says so before the lines it leaves open, and stops with it.
#[test]
fn flush_boxes_in_each_other_are_told_as_a_crossing() {
    let d = Document::default();
    let mut all = Vec::new();
    for x in [0.0, 15.0] {
        let frame = Frame::new(
            scx_num::vector3d::Point3::new(x, 0.0, 0.0),
            Vec3::Z,
            Vec3::X,
        );
        let sizes = [20.0, 10.0, 10.0].map(Length::from_mm);
        let made = made::block(&frame.unwrap(), sizes, &d).unwrap();
        all.extend(sheets(&made.body, made.faces.top, 0.0, &d));
    }
    let faces: Vec<&Brep> = all.iter().map(|(_, b)| b).collect();
    let body = with_cx(&d, |cx| gather(&faces, cx)).unwrap().body;
    let crossed = |c: &SewCause| {
        let SewCause::Flush { edge, why } = c else {
            return false;
        };
        let StitchError::Refused(StitchRefusal::NotSolid { at, why, .. }) = **why else {
            return false;
        };
        let known = matches!(at, Entity::Face(f) if body.face(f).is_some());
        known && why == SolidFault::Crossing && body.edge(*edge).is_some()
    };
    let done = run(&body, 0.001, OnItemFailure::Skip).unwrap();
    let causes: Vec<&SewCause> = done.report.skipped.iter().map(|s| &s.cause).collect();
    assert!(crossed(causes[0]), "{causes:?}");
    let open = |c: &&&SewCause| matches!(c, SewCause::Ambiguous { .. });
    assert_eq!(causes.iter().filter(open).count(), causes.len() - 1);
    assert_eq!(done.body.regions().filter(|r| r.is_solid()).count(), 0);
    match run(&body, 0.001, OnItemFailure::Stop) {
        Err(RepairError::Cause(RepairCause::Sew(c))) => assert!(crossed(&c), "{c}"),
        other => panic!("{other:?}"),
    }
}

/// Two boxes that run through each other and, 60 beside them, two that stand flush: the refusal names
/// a face of the crossing ones, and the edge beside it is the first by id of all that stay open. Those
/// are the flush pair's, so it is no place of the crossing, whichever pair comes first.
#[test]
fn the_edge_of_a_refusal_is_the_first_open_one_and_not_its_place() {
    let d = Document::default();
    let through = [
        ([0.0; 3], [20.0, 20.0, 10.0]),
        ([3.0, 4.0, 5.0], [24.0, 11.0, 17.0]),
    ];
    let flush = [
        ([60.0, 0.0, 0.0], [20.0, 20.0, 10.0]),
        ([65.0, 0.0, 10.0], [10.0; 3]),
    ];
    for order in [[flush, through], [through, flush]] {
        let mut all = Vec::new();
        for ([x, y, z], sizes) in order.into_iter().flatten() {
            let at = scx_num::vector3d::Point3::new(x, y, z);
            let frame = Frame::new(at, Vec3::Z, Vec3::X).unwrap();
            let made = made::block(&frame, sizes.map(Length::from_mm), &d).unwrap();
            all.extend(sheets(&made.body, made.faces.top, 0.0, &d));
        }
        let faces: Vec<&Brep> = all.iter().map(|(_, b)| b).collect();
        let body = with_cx(&d, |cx| gather(&faces, cx)).unwrap().body;
        let done = run(&body, 0.001, OnItemFailure::Skip).unwrap();
        let causes: Vec<&SewCause> = done.report.skipped.iter().map(|s| &s.cause).collect();
        let SewCause::Flush { edge, why } = causes[0] else {
            panic!("{causes:?}");
        };
        let StitchError::Refused(StitchRefusal::NotSolid { at, why, .. }) = **why else {
            panic!("{why}");
        };
        assert_eq!(why, SolidFault::Crossing);
        let Entity::Face(f) = at else {
            panic!("{at}");
        };
        let x = |b: scx_num::extent3d::Extent3d| b.x_interval().mid();
        assert!(x(body.face(f).unwrap().bounding_box().unwrap()) < 30.0);
        assert!(x(body.edge(*edge).unwrap().bounding_box().unwrap()) > 50.0);
        let mut open = Vec::new();
        for c in &causes[1..] {
            let SewCause::Ambiguous { edge, partners } = c else {
                panic!("{c}");
            };
            open.push(*edge);
            open.extend(partners);
        }
        assert_eq!(open.iter().min(), Some(edge));
    }
}
