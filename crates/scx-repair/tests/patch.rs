// Written for solidcorex. Apache-2.0.
//! Hole patches (research 75 §6.5, RP6), on closed-form truths: a body with faces left out
//! is patched back to its volume.
//!
//! - A 10 x 20 x 30 box less its top: the hole is four lines on one plane, filled by a
//!   plane face; the result is a solid of 6 faces, its volume 6000, and the check passes.
//! - A cylinder of radius 5 and height 10 less its top cap: the hole is one circle, filled
//!   by the circle's plane; the volume is 250 pi.
//! - A rounded rectangle extruded, less one corner's quarter-cylinder wall: the hole is two
//!   quarter circles and two lines, off any plane, filled by MK11's Coons patch, which is
//!   that quarter cylinder exactly, so the volume is the prism's; the patch meets the flat
//!   walls tangent (proved within G1) and the caps square (`Unproven`, about pi/2).
//! - Two boxes less a face each, touching at one corner: their holes meet at a vertex, so
//!   they are not a loop, by mode beside a third box's hole that is.
//! - One hole picked (research 88 PT32): picks that are not one open loop are refused by
//!   name, and the box's top picked is patched as `patch_holes` patches it. The G1 and G2
//!   truths are scx-surfacing's (`tests/fill.rs`), on a block rounded by scx-blend.
//! - A cap on a support (row KC-19, the pin's `patch_edges_on_face`, SolidCraft's matched
//!   Forms cap; its test `a_matched_cut_trims_coincident_form_walls_and_conserves_volume`
//!   closes an open form on a box's top): the open box capped on a second box's top is the
//!   box again, the cap that top's plane exactly; on a box above's bottom, whose normal runs
//!   the other way, the cap takes the plane reversed; the rounded prism less its corner wall
//!   capped on the solid's own quarter cylinder is the prism exactly (no Coons fit); a
//!   support standing 1e-4 off the rim builds within an allowance of 1e-3, the four rim
//!   edges raised to the gap, and is refused within 1e-5; a support off the rim's run, a
//!   face that is not the support's and an allowance of zero are refused by name.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::collections::BTreeMap;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, Draft, EdgeId, FaceId, RegionId, ShellRecord, VertexId};
use scx_check::Scope;
use scx_make::{G1_ANGLE, Tangency};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_repair::{
    Continuity, Fill, OnItemFailure, PatchCause, Patched, RepairCause, RepairError, Step,
    patch_holes, patch_loop, patch_on_face, repair,
};
use scx_stitch::{Want, open_edges, stitch};
use scx_testkit::bodies::made::{self, Region, Segment, Span, extrude};

const ZONE: f64 = 1e-6;

fn doc() -> Document {
    Document::with_resolution(Resolution::new(Length::from_mm(ZONE)).unwrap())
}

fn with_cx<T>(d: &Document, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// `body`'s faces but `leave`, each its own sheet moved by `by`, stitched into one open
/// body.
fn without(bodies: &[(&Brep, &[FaceId], Vec3)], d: &Document) -> Brep {
    let mut sheets = Vec::new();
    for (body, leave, by) in bodies {
        for f in body.faces().filter(|f| !leave.contains(&f.id())) {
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
            if by.length() > 0.0 {
                dr.transform(&Affine::translation(*by), d).unwrap();
            }
            sheets.push(dr.finish(d).map_err(|u| u.cause).unwrap().0);
        }
    }
    let refs: Vec<&Brep> = sheets.iter().collect();
    with_cx(d, |cx| stitch(&refs, Want::Sheets, cx))
        .unwrap()
        .done
        .body
}

fn run(b: &Brep, mode: OnItemFailure) -> Result<Patched, RepairError> {
    let d = Document::with_resolution(b.resolution());
    with_cx(&d, |cx| patch_holes(b, mode, cx))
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

fn assert_solid(b: &Brep, d: &Document) {
    assert!(open_edges(b).is_empty());
    assert_eq!(b.regions().filter(|r| r.is_solid()).count(), 1);
    let findings = with_cx(d, |cx| scx_check::check(b, cx, Scope::Import)).unwrap();
    assert!(findings.is_clean(), "{:?}", findings.list);
}

fn block(d: &Document) -> made::Made<made::BlockFaces> {
    made::block(&Frame::WORLD, [10.0, 20.0, 30.0].map(Length::from_mm), d).unwrap()
}

fn open_box(d: &Document) -> Brep {
    let m = block(d);
    without(&[(&m.body, &[m.faces.top], Vec3::new(0.0, 0.0, 0.0))], d)
}

#[test]
fn a_box_less_its_top_is_patched_back_to_its_volume() {
    let d = doc();
    let b = open_box(&d);
    assert_eq!(open_edges(&b).len(), 4);
    let p = run(&b, OnItemFailure::Stop).unwrap();
    let s = &p.done.body;
    assert_solid(s, &d);
    assert_eq!(s.faces().count(), 6);
    assert!((volume(s) - 6000.0).abs() < 1e-6, "{}", volume(s));
    assert_eq!(p.holes.len(), 1);
    let h = &p.holes[0];
    assert_eq!((h.item, h.fill, h.edges.len()), (0, Fill::Plane, 4));
    assert_eq!(h.faces.len(), 1);
    assert!(h.joins.is_empty() && h.inner.is_empty());
    assert!(p.done.report.skipped.is_empty());
    assert!(p.done.report.work > 0);
}

#[test]
fn a_cylinder_less_its_cap_is_patched_planar() {
    let d = doc();
    let m = made::cylinder(
        &Frame::WORLD,
        Length::from_mm(5.0),
        Length::from_mm(10.0),
        &d,
    )
    .unwrap();
    let b = without(&[(&m.body, &[m.faces.top], Vec3::new(0.0, 0.0, 0.0))], &d);
    assert_eq!(open_edges(&b).len(), 1);
    let p = run(&b, OnItemFailure::Stop).unwrap();
    let s = &p.done.body;
    assert_solid(s, &d);
    assert_eq!(p.holes[0].fill, Fill::Plane);
    let truth = 250.0 * core::f64::consts::PI;
    assert!(
        (volume(s) - truth).abs() < 1e-6 * truth,
        "{} {truth}",
        volume(s)
    );
}

/// The rounded rectangle 20 x 10 with corners of radius 2, extruded 5, and its first
/// corner's wall (the quarter cylinder about (18, 2)).
fn rounded(d: &Document) -> (Brep, FaceId) {
    let p = Point2::new;
    let (f, r) = (Sense::Forward, 2.0);
    let outer = vec![
        Segment::line(p(r, 0.0), p(20.0 - r, 0.0)),
        Segment::arc(p(20.0 - r, r), p(20.0 - r, 0.0), p(20.0, r), f),
        Segment::line(p(20.0, r), p(20.0, 10.0 - r)),
        Segment::arc(
            p(20.0 - r, 10.0 - r),
            p(20.0, 10.0 - r),
            p(20.0 - r, 10.0),
            f,
        ),
        Segment::line(p(20.0 - r, 10.0), p(r, 10.0)),
        Segment::arc(p(r, 10.0 - r), p(r, 10.0), p(0.0, 10.0 - r), f),
        Segment::line(p(0.0, 10.0 - r), p(0.0, r)),
        Segment::arc(p(r, r), p(0.0, r), p(r, 0.0), f),
    ];
    let region = Region::new(outer, vec![], d.resolution()).unwrap();
    let m = extrude(
        &region,
        &Frame::WORLD,
        Span::new(Length::from_mm(0.0), Length::from_mm(5.0)),
        d,
    )
    .unwrap();
    (m.body, m.faces.walls[0][1])
}

#[test]
fn a_curved_hole_is_patched_and_its_joins_recorded() {
    let d = doc();
    let (solid, corner) = rounded(&d);
    let truth = 5.0 * (200.0 - 16.0 + 4.0 * core::f64::consts::PI);
    assert!((volume(&solid) - truth).abs() < 1e-9 * truth);
    let b = without(&[(&solid, &[corner], Vec3::new(0.0, 0.0, 0.0))], &d);
    assert_eq!(open_edges(&b).len(), 4);
    let p = run(&b, OnItemFailure::Stop).unwrap();
    let s = &p.done.body;
    assert_solid(s, &d);
    assert!(
        (volume(s) - truth).abs() < 1e-6 * truth,
        "{} {truth}",
        volume(s)
    );
    let h = &p.holes[0];
    assert_eq!(h.fill, Fill::Coons);
    assert_eq!(h.faces.len(), 1);
    assert_eq!(h.joins.len(), 4, "{:?}", h.joins);
    let (mut within, mut square) = (0, 0);
    for j in &h.joins {
        assert_eq!(j.faces[0], h.faces[0]);
        match j.tangency {
            Tangency::Within { angle } => {
                assert!(angle <= G1_ANGLE);
                within += 1;
            }
            Tangency::Unproven { sampled } => {
                assert!(
                    (sampled - core::f64::consts::FRAC_PI_2).abs() < 1e-6,
                    "{sampled}"
                );
                square += 1;
            }
        }
    }
    assert_eq!((within, square), (2, 2), "{:?}", h.joins);
}

/// Two boxes touching at one corner, each less the face at it, and a third far off less
/// its top: holes 0 (the two meeting at the corner) and 1.
fn bow_tie(d: &Document) -> Brep {
    let m = made::block(&Frame::WORLD, [10.0, 10.0, 10.0].map(Length::from_mm), d).unwrap();
    let (top, bottom) = (m.faces.top, m.faces.bottom);
    without(
        &[
            (&m.body, &[top], Vec3::new(0.0, 0.0, 0.0)),
            (&m.body, &[bottom], Vec3::new(10.0, 10.0, 10.0)),
            (&m.body, &[top], Vec3::new(100.0, 0.0, 0.0)),
        ],
        d,
    )
}

#[test]
fn holes_meeting_at_a_vertex_are_not_a_loop_by_mode() {
    let d = doc();
    let b = bow_tie(&d);
    assert_eq!(open_edges(&b).len(), 12);
    match run(&b, OnItemFailure::Stop).unwrap_err() {
        RepairError::Cause(RepairCause::Patch(PatchCause::NotALoop { edges, .. })) => {
            assert_eq!(edges.len(), 8);
        }
        e => panic!("{e:?}"),
    }
    match run(&b, OnItemFailure::Collect).unwrap_err() {
        RepairError::Items(items) => {
            assert_eq!(items.len(), 1);
            assert_eq!((items[0].item, items[0].round), (0, 1));
        }
        e => panic!("{e:?}"),
    }
    let p = run(&b, OnItemFailure::Skip).unwrap();
    assert_eq!(p.done.report.skipped.len(), 1);
    assert_eq!(p.holes.len(), 1);
    assert_eq!((p.holes[0].item, p.holes[0].fill), (1, Fill::Plane));
    assert_eq!(open_edges(&p.done.body).len(), 8);
}

#[test]
fn a_closed_body_is_returned_as_it_is() {
    let d = doc();
    let m = block(&d);
    let p = run(&m.body, OnItemFailure::Stop).unwrap();
    assert!(p.holes.is_empty());
    assert_eq!(p.done.report.work, 0);
    assert_eq!(p.done.body.faces().count(), 6);
}

#[test]
fn a_body_of_another_document_is_refused() {
    let b = open_box(&doc());
    assert_eq!(
        with_cx(&Document::default(), |cx| patch_holes(
            &b,
            OnItemFailure::Stop,
            cx
        ))
        .unwrap_err(),
        RepairError::Cause(RepairCause::OtherDocument)
    );
}

#[test]
fn a_short_budget_is_exhausted_and_a_stop_cancels() {
    let d = doc();
    let (solid, corner) = rounded(&d);
    let b = without(&[(&solid, &[corner], Vec3::new(0.0, 0.0, 0.0))], &d);
    let settings = Settings::new().with_budget(1);
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    assert!(matches!(
        patch_holes(&b, OnItemFailure::Stop, &mut cx).unwrap_err(),
        RepairError::Exhausted { item: 0, .. }
    ));
    let settings = Settings::new();
    stop.set();
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    assert_eq!(
        patch_holes(&b, OnItemFailure::Stop, &mut cx).unwrap_err(),
        RepairError::Cancelled
    );
}

/// At every budget a patch comes out as it does with work to spare, or says that the work ran
/// out: a distance the budget cut short is no patch off its edges or its support (row `PF9063`).
#[test]
fn work_that_runs_out_is_never_a_fault_of_the_hole() {
    type Ask<'a> = Box<dyn Fn(&mut Cx<'_>) -> Result<Patched, RepairError> + 'a>;
    let d = doc();
    let (solid, corner) = rounded(&d);
    let b = without(&[(&solid, &[corner], Vec3::new(0.0, 0.0, 0.0))], &d);
    // off its support by 1e-4, within the 1.2e-4 allowed
    let near = without(&[(&solid, &[corner], Vec3::new(1e-4, 0.0, 0.0))], &d);
    let near_open = open_edges(&near);
    let within = Length::from_mm(1.2e-4);
    let asks: [Ask<'_>; 2] = [
        Box::new(|cx| patch_holes(&b, OnItemFailure::Stop, cx)),
        Box::new(|cx| patch_on_face(&near, &near_open, &solid, corner, within, cx)),
    ];
    for (i, ask) in asks.iter().enumerate() {
        let at = |limit: u64| {
            let settings = Settings::new().with_budget(limit);
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            ask(&mut Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace))
        };
        let whole = at(u64::MAX).unwrap().done.report.work;
        assert!(whole > 0, "{i}");
        for k in 0..=48 {
            let limit = whole * k / 48;
            if let Err(e) = at(limit) {
                let out = matches!(e, RepairError::Exhausted { .. });
                assert!(out, "{i} at {limit} of {whole}: {e:?}");
            }
        }
    }
}

#[test]
fn patching_is_deterministic() {
    let d = doc();
    let (solid, corner) = rounded(&d);
    let b = without(&[(&solid, &[corner], Vec3::new(0.0, 0.0, 0.0))], &d);
    let one = run(&b, OnItemFailure::Stop).unwrap();
    let two = run(&b, OnItemFailure::Stop).unwrap();
    assert_eq!(one.holes, two.holes);
    assert_eq!(one.done.report.work, two.done.report.work);
}

#[test]
fn a_patch_step_is_the_entry_run_by_hand() {
    let d = doc();
    let b = open_box(&d);
    let by_hand = run(&b, OnItemFailure::Stop).unwrap().done;
    let listed = with_cx(&d, |cx| repair(&b, &[Step::Patch], OnItemFailure::Stop, cx)).unwrap();
    assert_eq!(format!("{:?}", listed.body), format!("{:?}", by_hand.body));
    assert_eq!(listed.changes, by_hand.changes);
    assert_eq!(listed.report.work, by_hand.report.work);
    let closed = by_hand.body;
    let err = with_cx(&d, |cx| {
        repair(&closed, &[Step::Patch], OnItemFailure::Stop, cx)
    });
    assert!(matches!(
        err,
        Err(RepairError::Cause(RepairCause::NothingToRepair))
    ));
}

fn picked(b: &Brep, edges: &[EdgeId], c: Continuity) -> Result<Patched, RepairError> {
    let d = Document::with_resolution(b.resolution());
    with_cx(&d, |cx| patch_loop(b, edges, c, &[], 0.0, cx))
}

/// A crown out of the pin's range, or asked at G0 through points, is refused before the
/// loop is read (row PF1848): the pin's "a patch's crown must be between -0.9 and 3" and
/// "not supported yet: a crown on a patch through points with no g1 or higher edge". At G0
/// with no points the box's planar top is its plane whatever the crown, as the pin's
/// `patch_edges_crowned` makes it.
#[test]
fn a_crown_out_of_range_or_at_g0_through_points_is_refused() {
    let d = doc();
    let b = open_box(&d);
    let open = open_edges(&b);
    let crowned = |c, points: &[Point3], crown| match with_cx(&d, |cx| {
        patch_loop(&b, &open, c, points, crown, cx)
    })
    .unwrap_err()
    {
        RepairError::Cause(RepairCause::Patch(c)) => c,
        e => panic!("{e:?}"),
    };
    for crown in [3.01, -0.91, f64::INFINITY] {
        let c = crowned(Continuity::G1, &[], crown);
        assert_eq!(c, PatchCause::Crown { crown });
        assert_eq!(c.kind(), scx_num::error::ErrorKind::Refused);
    }
    assert!(matches!(
        crowned(Continuity::G1, &[], f64::NAN),
        PatchCause::Crown { .. }
    ));
    let point = [Point3::new(5.0, 5.0, 3.0)];
    let c = crowned(Continuity::G0, &point, 0.5);
    assert_eq!(
        c,
        PatchCause::CrownAtG0 {
            crown: 0.5,
            points: 1
        }
    );
    assert_eq!(c.kind(), scx_num::error::ErrorKind::Unsupported);
    let p = with_cx(&d, |cx| patch_loop(&b, &open, Continuity::G0, &[], 0.5, cx)).unwrap();
    assert_eq!(p.holes[0].fill, Fill::Plane);
}

#[test]
fn picks_that_are_not_one_open_loop_are_refused() {
    let d = doc();
    let b = open_box(&d);
    let open = open_edges(&b);
    let cause = |r: Result<Patched, RepairError>| match r.unwrap_err() {
        RepairError::Cause(RepairCause::Patch(c)) => c,
        e => panic!("{e:?}"),
    };
    assert_eq!(cause(picked(&b, &[], Continuity::G0)), PatchCause::NoEdges);
    let closed = b
        .edges()
        .map(scx_brep::Edge::id)
        .find(|e| !open.contains(e))
        .unwrap();
    // Picks not all open are a rim (row PF2701); these two are no loop.
    assert!(matches!(
        cause(picked(&b, &[open[0], closed], Continuity::G0)),
        PatchCause::NotALoop { .. }
    ));
    // The bottom's rim, between two faces each, is patched alone only at G0 (the pin's "an
    // edge of the loop lies between two faces: g1 and up need the one face beside it").
    let bottom: Vec<EdgeId> = b
        .faces()
        .map(|f| {
            f.record()
                .loops
                .iter()
                .flat_map(|l| &l.uses)
                .map(|u| u.edge)
                .collect::<Vec<_>>()
        })
        .find(|es| es.iter().all(|e| !open.contains(e)))
        .unwrap();
    let lowest = *bottom.iter().min().unwrap();
    for g in [Continuity::G1, Continuity::G2] {
        assert_eq!(
            cause(picked(&b, &bottom, g)),
            PatchCause::NotOpen { edge: lowest }
        );
    }
    let gone = EdgeId::from_raw(10_000);
    assert_eq!(
        cause(picked(&b, &[open[0], gone], Continuity::G0)),
        PatchCause::NotOpen { edge: gone }
    );
    assert!(matches!(
        cause(picked(&b, &open[..2], Continuity::G0)),
        PatchCause::NotALoop { .. }
    ));
    let two = bow_tie(&d);
    let all = open_edges(&two);
    let several = cause(picked(&two, &all, Continuity::G0));
    assert!(matches!(several, PatchCause::NotOneLoop { .. }));
    // one patch asked of two holes: the caller's picks (row PF3739)
    assert_eq!(several.kind(), scx_num::error::ErrorKind::Refused);
    // The box's top picked is patched back as patch_holes patches it.
    let p = picked(&b, &open, Continuity::G0).unwrap();
    assert_eq!(p.holes, run(&b, OnItemFailure::Stop).unwrap().holes);
    assert_eq!(
        with_cx(&Document::default(), |cx| patch_loop(
            &b,
            &open,
            Continuity::G0,
            &[],
            0.0,
            cx
        ))
        .unwrap_err(),
        RepairError::Cause(RepairCause::OtherDocument)
    );
}

/// Row PF2701 (the pin's `patch_edges` on any loop, SolidCraft's Patch dialog on a solid's
/// edges): the closed box's top rim, between two faces each, is patched alone at G0: a sheet
/// of one plane face, area 10 x 20, on the rim's four edges (kept), every one open, no
/// solid; the box's faces are removed in its changes and the patch's face is new; the same
/// bytes run again.
#[test]
fn a_closed_boxs_top_rim_is_patched_alone_by_its_plane() {
    let d = doc();
    let m = block(&d);
    let rim: Vec<EdgeId> = m
        .body
        .face(m.faces.top)
        .unwrap()
        .record()
        .loops
        .iter()
        .flat_map(|l| &l.uses)
        .map(|u| u.edge)
        .collect();
    let p = picked(&m.body, &rim, Continuity::G0).unwrap();
    let again = picked(&m.body, &rim, Continuity::G0).unwrap();
    assert_eq!(
        format!("{:?}", p.done.body),
        format!("{:?}", again.done.body)
    );
    let s = &p.done.body;
    assert_eq!(p.holes.len(), 1);
    let h = &p.holes[0];
    assert_eq!(h.fill, Fill::Plane);
    let mut sorted = rim.clone();
    sorted.sort_unstable();
    let mut got = h.edges.clone();
    got.sort_unstable();
    assert_eq!(got, sorted);
    assert_eq!((s.faces().count(), s.edges().count()), (1, 4));
    assert_eq!(h.faces, s.faces().map(|f| f.id()).collect::<Vec<_>>());
    let mut open = open_edges(s);
    open.sort_unstable();
    assert_eq!(open, sorted, "the rim's own edges, each open");
    assert_eq!(s.regions().filter(|r| r.is_solid()).count(), 0);
    let findings = with_cx(&d, |cx| scx_check::check(s, cx, Scope::Import)).unwrap();
    assert!(findings.is_clean(), "{:?}", findings.list);
    let area = scx_mass::area(
        s,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    assert!((area - 200.0).abs() < 1e-9, "{area}");
    let c = &p.done.changes;
    let mut box_faces: Vec<FaceId> = m.body.faces().map(|f| f.id()).collect();
    box_faces.sort_unstable();
    assert_eq!(c.faces.removed, box_faces);
    assert!(
        c.faces.origins(h.faces[0]).is_some(),
        "the patch's face is new"
    );
    assert!(c.edges.created.is_empty() && c.edges.removed.len() == 8);
}

fn capped(b: &Brep, support: &Brep, face: FaceId, within: f64) -> Result<Patched, RepairError> {
    let d = Document::with_resolution(b.resolution());
    let open = open_edges(b);
    with_cx(&d, |cx| {
        patch_on_face(b, &open, support, face, Length::from_mm(within), cx)
    })
}

/// The 10 x 20 x 30 block with its corner at `at`.
fn block_at(at: Point3, d: &Document) -> made::Made<made::BlockFaces> {
    let frame = Frame::new(at, Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
    made::block(&frame, [10.0, 20.0, 30.0].map(Length::from_mm), d).unwrap()
}

fn patch_cause(r: Result<Patched, RepairError>) -> PatchCause {
    match r.unwrap_err() {
        RepairError::Cause(RepairCause::Patch(c)) => c,
        e => panic!("{e:?}"),
    }
}

#[test]
fn a_box_less_its_top_is_capped_on_a_second_box_s_top() {
    let d = doc();
    let b = open_box(&d);
    let support = block(&d);
    let p = capped(&b, &support.body, support.faces.top, ZONE).unwrap();
    let s = &p.done.body;
    assert_solid(s, &d);
    assert_eq!(s.faces().count(), 6);
    assert!((volume(s) - 6000.0).abs() < 1e-6, "{}", volume(s));
    let h = &p.holes[0];
    assert_eq!(
        (h.fill, h.edges.len(), h.faces.len()),
        (Fill::Support, 4, 1)
    );
    assert!(h.joins.is_empty() && h.inner.is_empty());
    assert!(p.done.report.raised.is_empty());
    let top = support.body.face(support.faces.top).unwrap().surface();
    assert_eq!(s.face(h.faces[0]).unwrap().surface(), top);
}

#[test]
fn a_cap_on_a_support_facing_the_other_way_takes_its_surface_reversed() {
    let d = doc();
    let b = open_box(&d);
    let above = block_at(Point3::new(0.0, 0.0, 30.0), &d);
    let p = capped(&b, &above.body, above.faces.bottom, ZONE).unwrap();
    let s = &p.done.body;
    assert_solid(s, &d);
    assert!((volume(s) - 6000.0).abs() < 1e-6, "{}", volume(s));
    let bottom = above.body.face(above.faces.bottom).unwrap().surface();
    let reversed = bottom.reversed(scx_nurbs_surface::ParamAxis::U).0;
    assert_eq!(s.face(p.holes[0].faces[0]).unwrap().surface(), &reversed);
}

#[test]
fn a_rounded_corner_is_capped_on_its_own_quarter_cylinder() {
    let d = doc();
    let (solid, corner) = rounded(&d);
    let truth = 5.0 * (200.0 - 16.0 + 4.0 * core::f64::consts::PI);
    let b = without(&[(&solid, &[corner], Vec3::new(0.0, 0.0, 0.0))], &d);
    let p = capped(&b, &solid, corner, ZONE).unwrap();
    let s = &p.done.body;
    assert_solid(s, &d);
    assert!(
        (volume(s) - truth).abs() < 1e-9 * truth,
        "{} {truth}",
        volume(s)
    );
    let h = &p.holes[0];
    assert_eq!(h.fill, Fill::Support);
    assert!(matches!(
        s.face(h.faces[0]).unwrap().surface(),
        scx_surface::Surface::Cylinder(_)
    ));
    assert!(p.done.report.raised.is_empty());
}

#[test]
fn a_rim_off_its_support_within_the_allowance_raises_its_edges() {
    let d = doc();
    let b = open_box(&d);
    let lifted = block_at(Point3::new(0.0, 0.0, 1e-4), &d);
    let p = capped(&b, &lifted.body, lifted.faces.top, 1e-3).unwrap();
    let s = &p.done.body;
    assert_solid(s, &d);
    let raised = &p.done.report.raised;
    assert_eq!(raised.len(), 4, "{raised:?}");
    for r in raised {
        let after = r.after.length().mm();
        assert!((1e-4..1.01e-4).contains(&after), "{r:?}");
    }
    // The cap's plane is 1e-4 above the rim: 200 x 30.0001.
    assert!((volume(s) - 6000.02).abs() < 1e-6, "{}", volume(s));
    let tight = patch_cause(capped(&b, &lifted.body, lifted.faces.top, 1e-5));
    assert!(
        matches!(tight, PatchCause::OffSupport { gap, .. } if (0.99e-4..1.01e-4).contains(&gap)),
        "{tight:?}"
    );
}

#[test]
fn caps_off_their_support_or_on_no_face_are_refused() {
    let d = doc();
    let b = open_box(&d);
    let aside = block_at(Point3::new(3.0, 3.0, 0.0), &d);
    assert!(matches!(
        patch_cause(capped(&b, &aside.body, aside.faces.top, 1e-3)),
        PatchCause::OffSupport { gap, .. } if gap > 1.0
    ));
    let support = block(&d);
    let absent = FaceId::from_raw(999);
    assert_eq!(
        patch_cause(capped(&b, &support.body, absent, 1e-3)),
        PatchCause::SupportFace { face: absent }
    );
    assert!(matches!(
        patch_cause(capped(&b, &support.body, support.faces.top, 0.0)),
        PatchCause::Within { .. }
    ));
}

/// Half a post's side (radius 5, 20 tall): the half cylinder alone, its rim of two arcs and
/// two lines open.
fn half_post_side(d: &Document) -> Brep {
    let p = Point2::new;
    let outer = vec![
        Segment::arc(p(0.0, 0.0), p(5.0, 0.0), p(-5.0, 0.0), Sense::Forward),
        Segment::line(p(-5.0, 0.0), p(5.0, 0.0)),
    ];
    let region = Region::new(outer, vec![], d.resolution()).unwrap();
    let m = extrude(
        &region,
        &Frame::WORLD,
        Span::new(Length::from_mm(0.0), Length::from_mm(20.0)),
        d,
    )
    .unwrap();
    let side = m.faces.walls[0][0];
    let leave: Vec<FaceId> = m
        .body
        .faces()
        .map(|f| f.id())
        .filter(|&f| f != side)
        .collect();
    without(&[(&m.body, &leave, Vec3::new(0.0, 0.0, 0.0))], d)
}

/// A G0 patch of half a post's side rim is the half cylinder itself (its Coons fill
/// reproduces the side's own surface), so the two close on no volume: the closing stitch
/// proves the enclosure inside ±zone × area and the patch is refused with a typed cause,
/// long before the enclosure's cell cap (row PF2313; it ran to the cap and refused the sign
/// as undecided before).
#[test]
fn a_patch_that_is_the_face_it_fills_encloses_no_volume() {
    let d = doc();
    let b = half_post_side(&d);
    let open = open_edges(&b);
    assert_eq!(open.len(), 4);
    let cause = patch_cause(picked(&b, &open, Continuity::G0));
    let PatchCause::EnclosesNoVolume { edges } = &cause else {
        panic!("{cause:?}");
    };
    let (mut got, mut want) = (edges.clone(), open.clone());
    got.sort_unstable();
    want.sort_unstable();
    assert_eq!(got, want);
    assert_eq!(cause.name(), "encloses_no_volume");
}
