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
use scx_brep::{Brep, Document, Draft, EdgeId, EdgeShape, FaceId, RegionId, ShellRecord, VertexId};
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
    // The same four non-coplanar edges picked explicitly (#2759) close the prism too.
    let restored = picked(&b, &open_edges(&b), Continuity::G0).unwrap();
    assert_eq!(restored.holes, p.holes);
    assert_solid(&restored.done.body, &d);
    assert!((volume(&restored.done.body) - truth).abs() < 1e-6 * truth);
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
    let flat = raised_square(&d, 0.);
    let rim = open_edges(&flat);
    // a rim off every plane: a crowned height field, and through a point the general fill
    let bent = net_square(&d, &[(0, 2.), (8, 2.)]);
    let bent_rim = open_edges(&bent);
    let above = [Point3::new(10., 10., 3.)];
    let crowned = |cx: &mut Cx<'_>| patch_loop(&bent, &bent_rim, Continuity::G0, &[], 0.25, cx);
    let through = |cx: &mut Cx<'_>| patch_loop(&bent, &bent_rim, Continuity::G0, &above, 0., cx);
    for (made, fill) in [
        (with_cx(&d, crowned), Fill::Matched),
        (with_cx(&d, through), Fill::Iso),
    ] {
        assert_eq!(made.unwrap().holes[0].fill, fill);
    }
    let asks: [Ask<'_>; 5] = [
        Box::new(|cx| patch_holes(&b, OnItemFailure::Stop, cx)),
        Box::new(|cx| patch_on_face(&near, &near_open, &solid, corner, within, cx)),
        Box::new(|cx| patch_loop(&flat, &rim, Continuity::G0, &[], 0., cx)),
        Box::new(crowned),
        Box::new(through),
    ];
    for (i, ask) in asks.iter().enumerate() {
        let at = |limit: u64| {
            let settings = Settings::new().with_budget(limit);
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            ask(&mut Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace))
        };
        let said = |p: &Patched| {
            (
                p.holes.clone(),
                p.done.report.work,
                format!("{:?}", p.done.body),
            )
        };
        let all = said(&at(u64::MAX).unwrap());
        let whole = all.1;
        assert!(whole > 0, "{i}");
        for k in 0..=48 {
            let limit = whole * k / 48;
            match at(limit) {
                Ok(made) => assert!(
                    said(&made) == all,
                    "{i} at {limit} of {whole}: another patch"
                ),
                Err(e) => {
                    let out = matches!(e, RepairError::Exhausted { .. });
                    assert!(out, "{i} at {limit} of {whole}: {e:?}");
                }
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

fn square(lo: f64, hi: f64) -> Vec<Segment> {
    let p = Point2::new;
    vec![
        Segment::line(p(lo, lo), p(hi, lo)),
        Segment::line(p(hi, lo), p(hi, hi)),
        Segment::line(p(hi, hi), p(lo, hi)),
        Segment::line(p(lo, hi), p(lo, lo)),
    ]
}

fn square_sheet(d: &Document, holes: Vec<Vec<Segment>>) -> Brep {
    let region = Region::new(square(0., 20.), holes, d.resolution()).unwrap();
    with_cx(d, |cx| scx_make::sheet(&[region], &Frame::WORLD, cx))
        .unwrap()
        .body
}

fn assert_square_sheet(s: &Brep, d: &Document) {
    let findings = with_cx(d, |cx| scx_check::check(s, cx, Scope::Full)).unwrap();
    assert_eq!(findings.class, scx_check::Class::Sheet);
    assert!(
        findings.is_clean() && findings.undecided.is_empty(),
        "{findings:?}"
    );
    for face in s.faces() {
        let scx_surface::Surface::Plane(plane) = face.surface() else {
            panic!("expected a plane")
        };
        assert_eq!(plane.frame().z(), Frame::WORLD.z());
    }
    let area = scx_mass::area(
        s,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    assert!((area - 400.).abs() < 1e-9, "{area}");
}

/// #2759: the patch on the whole boundary of a 20 by 20 sheet has area
/// 400, with just one face on the original four open edges.
#[test]
fn patching_the_whole_rim_of_a_flat_sheet_keeps_one_face() {
    let d = Document::default();
    let b = square_sheet(&d, vec![]);
    let edges = open_edges(&b);
    assert_eq!(edges.len(), 4);
    let patch = picked(&b, &edges, Continuity::G0).unwrap();
    let s = &patch.done.body;
    assert_eq!(patch.holes.len(), 1);
    let h = &patch.holes[0];
    assert_eq!(h.fill, Fill::Plane);
    assert_eq!(h.edges.first(), edges.iter().min());
    assert_eq!(s.faces().len(), 1);
    assert_eq!(h.faces, [s.faces().next().unwrap().id()]);
    assert_eq!(open_edges(s), edges);
    assert!(patch.done.report.raised.is_empty());
    assert_square_sheet(s, &d);
    let c = &patch.done.changes;
    assert_eq!(c.faces.removed, [b.faces().next().unwrap().id()]);
    assert!(c.faces.origins(h.faces[0]).is_some());
    assert!(c.edges.created.is_empty() && c.edges.removed.is_empty());
    let shuffled = [edges[2], edges[1], edges[2], edges[3], edges[0]];
    assert_eq!(
        picked(&b, &shuffled, Continuity::G0).unwrap().holes,
        patch.holes
    );
    assert!(matches!(
        patch_cause(picked(&b, &edges[..3], Continuity::G0)),
        PatchCause::NotALoop { .. }
    ));
}

/// One face and four picks too, but this loop borders a real hole in the sheet.
#[test]
fn patching_the_inner_square_keeps_the_surrounding_face() {
    let d = Document::default();
    let b = square_sheet(&d, vec![square(5., 15.)]);
    let face = b.faces().next().unwrap();
    let rim = |outer| {
        face.record()
            .loops
            .iter()
            .find(|l| l.is_outer(face.surface()) == Some(outer))
            .unwrap()
            .uses
            .iter()
            .map(|u| u.edge)
            .collect::<Vec<_>>()
    };
    let patch = picked(&b, &rim(false), Continuity::G0).unwrap();
    let s = &patch.done.body;
    assert!(patch.done.changes.faces.removed.is_empty());
    assert_eq!(s.faces().len(), 2);
    assert!(s.face(face.id()).is_some());
    assert_eq!(open_edges(s), rim(true));
    assert_square_sheet(s, &d);
}

/// The same square as a biquadratic, with only the middle control point lifted.
fn raised_square(d: &Document, lift: f64) -> Brep {
    net_square(d, &[(4, lift)])
}

/// The square of side 20 as a biquadratic net, its control points `lifted` by so much each.
fn net_square(d: &Document, lifted: &[(usize, f64)]) -> Brep {
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};
    let knots = KnotVector::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap();
    let mut points = Vec::new();
    for x in [0., 10., 20.] {
        for y in [0., 10., 20.] {
            points.push([x, y, 0.]);
        }
    }
    for &(k, lift) in lifted {
        points[k][2] = lift;
    }
    let net = Net::new(3, 3, points).unwrap();
    let surface = NurbsSurface::new(knots.clone(), knots, net, None).unwrap();
    with_cx(d, |cx| scx_make::nurbs_sheet(surface, None, cx))
        .unwrap()
        .body
}

/// A square rim can be flat even when its face is not. Each middle Bernstein
/// basis function integrates to 1/3, so the plane cap closes 20 * 20 * lift/9.
#[test]
fn a_flat_rim_only_replaces_a_flat_net() {
    let d = Document::default();
    let flat = raised_square(&d, 0.);
    let rim = open_edges(&flat);
    let p = picked(&flat, &rim, Continuity::G0).unwrap();
    assert_eq!(p.done.body.faces().len(), 1);
    assert_eq!(open_edges(&p.done.body), rim);
    assert_square_sheet(&p.done.body, &d);
    with_cx(&d, |cx| {
        cx.stop.set();
        assert_eq!(
            patch_loop(&flat, &rim, Continuity::G0, &[], 0., cx).unwrap_err(),
            RepairError::Cancelled
        );
    });

    // A bulge the resolution cannot tell from the plane is flat. One of exactly the resolution, a quarter
    // of what the middle point is lifted by, is a shape of its own, and so is any not proved less.
    let faces = |lift: f64| {
        let b = raised_square(&d, lift);
        let made = picked(&b, &open_edges(&b), Continuity::G0);
        made.map_or(0, |p| p.done.body.faces().len())
    };
    assert_eq!(faces(0.99e-5), 1);
    assert_ne!(faces(1e-5), 1);
    assert_eq!(faces(4e-5), 2);

    let b = raised_square(&d, 4.);
    let patch = picked(&b, &open_edges(&b), Continuity::G0).unwrap();
    let s = &patch.done.body;
    assert_eq!(patch.holes[0].fill, Fill::Plane);
    assert_eq!(s.faces().len(), 2);
    assert_solid(s, &d);
    assert!((volume(s) - 1600. / 9.).abs() < 1e-8);
}

/// The open edges of `s` whose ends all lie on the square `lo..hi` of the plane `f`.
fn rim_of(s: &Brep, f: &Frame, lo: f64, hi: f64) -> Vec<EdgeId> {
    let on = |v: VertexId| {
        let r = s.vertex(v).unwrap().point() - f.origin();
        let at = [f.x(), f.y()].map(|a| r.dot(a.as_vec()));
        let near = |x: f64, to: f64| (x - to).abs() < 1e-9;
        at.iter().any(|&x| near(x, lo) || near(x, hi))
            && at.iter().all(|&x| x > lo - 1e-9 && x < hi + 1e-9)
    };
    let mut rim = open_edges(s);
    rim.retain(|&e| s.edge(e).unwrap().ends().into_iter().all(on));
    rim
}

/// The area of a clean sheet of flat faces, all facing `z`.
fn flat_area(s: &Brep, z: Vec3, d: &Document) -> f64 {
    let findings = with_cx(d, |cx| scx_check::check(s, cx, Scope::Full)).unwrap();
    assert_eq!(findings.class, scx_check::Class::Sheet);
    assert!(
        findings.is_clean() && findings.undecided.is_empty(),
        "{findings:?}"
    );
    for f in s.faces() {
        let scx_surface::Surface::Plane(p) = f.surface() else {
            panic!("expected a plane")
        };
        assert!((p.frame().z().as_vec() - z).length() < 1e-12);
    }
    let (rel, stop) = (RelAccuracy::new(1e-10).unwrap(), Stop::new());
    let area = scx_mass::area(s, rel, &mut Scratch::new(), &mut Budget::unlimited(), &stop);
    area.unwrap().value
}

/// A 20 by 20 sheet in the plane `f` with a square hole of 10 in its middle, in one face or cut in two
/// along its middle, through the hole.
fn holed(f: &Frame, halves: bool, d: &Document) -> Brep {
    let p = Point2::new;
    let loop_of = |at: &[[f64; 2]]| {
        let next = at.iter().cycle().skip(1);
        let side = |(a, b): (&[f64; 2], &[f64; 2])| Segment::line(p(a[0], a[1]), p(b[0], b[1]));
        at.iter().zip(next).map(side).collect::<Vec<_>>()
    };
    let make = |region: Region| {
        with_cx(d, |cx| scx_make::sheet(&[region], f, cx))
            .unwrap()
            .body
    };
    if !halves {
        return make(Region::new(square(0., 20.), vec![square(5., 15.)], d.resolution()).unwrap());
    }
    let left = [
        [0., 0.],
        [10., 0.],
        [10., 5.],
        [5., 5.],
        [5., 15.],
        [10., 15.],
        [10., 20.],
        [0., 20.],
    ];
    let mut right = left.map(|[x, y]| [20. - x, y]);
    right.reverse();
    let [a, b] = [left, right]
        .map(|at| make(Region::new(loop_of(&at), Vec::new(), d.resolution()).unwrap()));
    with_cx(d, |cx| stitch(&[&a, &b], Want::Sheets, cx))
        .unwrap()
        .done
        .body
}

/// The outer rim of a sheet with a hole bounds the sheet too: the patch is the whole square of 400 in
/// one face, not a second layer of 400 on the 300 there are. The hole's own rim still is a hole. The
/// same with the sheet in two faces, which share both rims, turned over, and on a leaning plane.
#[test]
fn the_outline_of_a_sheet_with_a_hole_is_no_hole() {
    let d = Document::default();
    let lean = Frame::new(
        Point3::new(3., -7., 11.),
        Vec3::new(0.3, -0.5, 0.8),
        Vec3::new(1., 0.2, 0.1),
    )
    .unwrap();
    for f in [Frame::WORLD, lean] {
        for halves in [false, true] {
            let sheet = holed(&f, halves, &d);
            let mut over = sheet.edit();
            over.reverse_sheet(&d).unwrap();
            let over = over.finish(&d).map_err(|u| u.cause).unwrap().0;
            for (b, z) in [(&sheet, f.z().as_vec()), (&over, f.z().as_vec() * -1.)] {
                let (outer, inner) = (rim_of(b, &f, 0., 20.), rim_of(b, &f, 5., 15.));
                let sides = if halves { 6 } else { 4 };
                assert_eq!([outer.len(), inner.len()], [sides; 2]);
                let faces = b.faces().len();

                for c in [Continuity::G0, Continuity::G1, Continuity::G2] {
                    let whole = picked(b, &outer, c).unwrap();
                    assert_eq!(whole.holes[0].fill, Fill::Plane);
                    assert_eq!(whole.done.body.faces().len(), 1);
                    assert_eq!(open_edges(&whole.done.body), outer);
                    assert_eq!(whole.done.body.edges().count(), outer.len());
                    assert!((flat_area(&whole.done.body, z, &d) - 400.).abs() < 1e-7);
                    assert_eq!(whole.done.changes.faces.removed.len(), faces);
                }

                let hole = picked(b, &inner, Continuity::G0).unwrap();
                assert_eq!(hole.done.body.faces().len(), faces + 1);
                assert_eq!(open_edges(&hole.done.body), outer);
                assert!((flat_area(&hole.done.body, z, &d) - 400.).abs() < 1e-7);
            }
        }
    }
}

/// Only the sheet round the picked rim is replaced: another one, or a wall, beside it stays. A sheet that
/// a wall stands on along an inner edge is no flat sheet.
#[test]
fn a_patch_leaves_the_sheet_beside_it() {
    let d = Document::default();
    let near = square_sheet(&d, vec![]);
    let at = Frame::new(Point3::new(40., 0., 0.), Vec3::Z, Vec3::X).unwrap();
    let far = holed(&at, false, &d);
    let both = with_cx(&d, |cx| stitch(&[&near, &far], Want::Sheets, cx))
        .unwrap()
        .done
        .body;
    let outer = rim_of(&both, &Frame::WORLD, 0., 20.);
    assert_eq!(outer.len(), 4);
    let s = picked(&both, &outer, Continuity::G0).unwrap().done.body;
    assert_eq!((s.faces().len(), open_edges(&s).len()), (2, 12));
    assert!((flat_area(&s, Vec3::Z, &d) - 700.).abs() < 1e-7);
}

/// An edge that stands 1e-4 off its sheet and says so stays as it is: the patch lies on the sheet's own
/// plane, and nothing is raised.
#[test]
fn a_flat_sheet_keeps_the_accuracy_of_its_edges() {
    use scx_num::cert::Recorded;
    let d = Document::default();
    let b = square_sheet(&d, vec![]);
    let rim = open_edges(&b);
    let say = |mm: f64| Recorded::measured(Length::from_mm(mm)).map(std::sync::Arc::new);
    let mut dr = b.edit();
    for v in b.vertices() {
        dr.vertex_mut(v.id()).unwrap().accuracy = say(1.5e-4);
    }
    let off = Affine::translation(Vec3::new(0., 0., 1e-4));
    let edge = dr.edge_mut(rim[0]).unwrap();
    let EdgeShape::Curve { curve, .. } = &mut edge.shape else {
        panic!("a line")
    };
    *curve = curve.transformed(&off).unwrap().0;
    edge.accuracy = say(1.5e-4);
    let (face, within) = (b.faces().next().unwrap().id(), Length::from_mm(1.5e-4));
    let (budget, stop) = (&mut Budget::unlimited(), Stop::new());
    dr.write_pcurves_projecting(face, &d, within, budget, &stop)
        .unwrap();
    let b = dr.finish(&d).map_err(|u| u.cause).unwrap().0;
    let done = picked(&b, &rim, Continuity::G0).unwrap().done;
    assert!(done.report.raised.is_empty(), "{:?}", done.report.raised);
    assert_eq!(open_edges(&done.body), rim);
    let acc = done.body.edge(rim[0]).unwrap().accuracy().unwrap().acc;
    assert_eq!(acc.length().mm(), 1.5e-4);
    assert_eq!(
        done.body.faces().next().unwrap().surface(),
        b.faces().next().unwrap().surface()
    );
}

/// The rim is paid for before it is read: the exact grant patches it, one unit less does not, and the work
/// grows with the rim.
#[test]
fn a_flat_rim_is_paid_for_before_it_is_read() {
    let d = Document::default();
    let round = |n: usize| {
        #[allow(clippy::cast_precision_loss)]
        let at = |i: usize| {
            let a = i as f64 / n as f64 * core::f64::consts::TAU;
            Point2::new(10. * scx_num::fmath::cos(a), 10. * scx_num::fmath::sin(a))
        };
        let sides = (0..n).map(|i| Segment::line(at(i), at(i + 1 - n * usize::from(i + 1 == n))));
        let region = Region::new(sides.collect(), vec![], d.resolution()).unwrap();
        with_cx(&d, |cx| scx_make::sheet(&[region], &Frame::WORLD, cx))
            .unwrap()
            .body
    };
    let work = |b: &Brep| {
        let rim = open_edges(b);
        let at = |limit: u64| {
            let settings = Settings::new().with_budget(limit);
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let cx = &mut Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
            patch_loop(b, &rim, Continuity::G0, &[], 0., cx)
        };
        let whole = at(u64::MAX).unwrap().done.report.work;
        assert_eq!(at(whole).unwrap().done.report.work, whole);
        for short in [0, 1, whole / 2, whole - 1] {
            let e = at(short).unwrap_err();
            assert!(matches!(e, RepairError::Exhausted { .. }), "{short}: {e:?}");
        }
        whole
    };
    let (few, many) = (work(&round(8)), work(&round(800)));
    assert!(few >= 2 * 8 && many >= 2 * 800, "{few} {many}");
    let net = work(&raised_square(&d, 0.));
    assert!(net >= 9 + 4 * 3, "{net}");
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

/// `f`'s square from `lo` to `hi` as a sheet beside the 20 by 20 one with a hole from 5 to 15.
fn holed_and(lo: [f64; 2], hi: [f64; 2], f: &Frame, d: &Document) -> Brep {
    let p = Point2::new;
    let at = [
        p(lo[0], lo[1]),
        p(hi[0], lo[1]),
        p(hi[0], hi[1]),
        p(lo[0], hi[1]),
    ];
    let ends = at.iter().zip(at.iter().cycle().skip(1));
    let small = ends.map(|(a, b)| Segment::line(*a, *b)).collect();
    let small = Region::new(small, vec![], d.resolution()).unwrap();
    let large = Region::new(square(0., 20.), vec![square(5., 15.)], d.resolution()).unwrap();
    with_cx(d, |cx| scx_make::sheet(&[large, small], f, cx))
        .unwrap()
        .body
}

/// The patch fills the holes of the sheet, so what stands in one of them is in its way: that is refused by
/// name at every continuity. Beside the sheet the same piece stays as it is.
#[test]
fn a_patch_is_refused_where_something_stands_in_the_hole() {
    let d = Document::default();
    let every = [Continuity::G0, Continuity::G1, Continuity::G2];
    let lean = Frame::new(
        Point3::new(3., -7., 11.),
        Vec3::new(0.3, -0.5, 0.8),
        Vec3::new(1., 0.2, 0.1),
    )
    .unwrap();
    let p = Point2::new;
    let obstructed = |b: &Brep, f: &Frame, c: Continuity| {
        let rim = rim_of(b, f, 0., 20.);
        assert_eq!(rim.len(), 4);
        let e = picked(b, &rim, c).unwrap_err();
        let RepairError::Cause(RepairCause::Patch(cause)) = &e else {
            panic!("{c:?}: {e:?}")
        };
        let PatchCause::Obstructed { edges, face, at } = cause else {
            panic!("{c:?}: {e:?}")
        };
        assert_eq!((cause.name(), edges.len()), ("obstructed", 4));
        assert!(at.is_some(), "{c:?}: {e:?}");
        *face
    };
    for f in [Frame::WORLD, lean] {
        let inside = holed_and([7., 7.], [12., 12.], &f, &d);
        let beside = holed_and([25., 25.], [30., 30.], &f, &d);
        // Laid against the outline: it touched the sheet before as it touches the patch.
        let strip = [p(20., 3.), p(30., 3.), p(30., 9.), p(20., 9.)];
        let ends = strip.iter().zip(strip.iter().cycle().skip(1));
        let strip = ends.map(|(a, b)| Segment::line(*a, *b)).collect();
        let strip = Region::new(strip, vec![], d.resolution()).unwrap();
        let strip = with_cx(&d, |cx| scx_make::sheet(&[strip], &f, cx)).unwrap();
        let ring = holed(&f, false, &d);
        let against = scx_brep::compound(&[&ring, &strip.body], &d).unwrap().0;
        for c in every {
            let small = obstructed(&inside, &f, c);
            assert_eq!(inside.face(small).unwrap().uses().count(), 4);
            let made = picked(&beside, &rim_of(&beside, &f, 0., 20.), c).unwrap();
            let made = made.done.body;
            assert_eq!((made.faces().len(), open_edges(&made).len()), (2, 8));
            assert!((flat_area(&made, f.z().as_vec(), &d) - 425.).abs() < 1e-7);
            let mut rim = rim_of(&against, &f, 0., 20.);
            rim.retain(|&e| {
                let on = against.edge(e).unwrap().fins().next().unwrap().face;
                against.face(on).unwrap().record().loops.len() == 2
            });
            let made = picked(&against, &rim, c).unwrap().done.body;
            assert_eq!(made.faces().len(), 2, "{c:?}");
        }
    }
    // A solid: its end in the sheet's plane, the sheet halfway up it, and one that stands clear below.
    let ring = holed(&Frame::WORLD, false, &d);
    for (z, clear) in [(-3., false), (-1.5, false), (0., false), (-4., true)] {
        let at = Frame::new(Point3::new(7., 7., z), Vec3::Z, Vec3::X).unwrap();
        let size = [5., 5., 3.].map(Length::from_mm);
        let post = with_cx(&d, |cx| scx_make::block(&at, size, cx)).unwrap();
        let both = scx_brep::compound(&[&ring, &post.body], &d).unwrap().0;
        for c in every {
            if clear {
                let rim = rim_of(&both, &Frame::WORLD, 0., 20.);
                let made = picked(&both, &rim, c).unwrap().done.body;
                assert_eq!((made.faces().len(), open_edges(&made).len()), (7, 4));
                let found = with_cx(&d, |cx| scx_check::check(&made, cx, Scope::Full)).unwrap();
                assert!(found.is_clean() && found.undecided.is_empty(), "{found:?}");
            } else {
                obstructed(&both, &Frame::WORLD, c);
            }
        }
    }
}

/// The budget can run out while the patch of a flat sheet is held against what the body keeps, after the
/// patch is made. The error then tells the work done before that: with more to spend it never tells less.
#[test]
fn work_that_runs_out_beside_a_flat_sheet_is_told() {
    let d = Document::default();
    let alone = raised_square(&d, 0.);
    let beside = holed_and([25., 25.], [30., 30.], &Frame::WORLD, &d);
    for (b, rim) in [
        (&alone, open_edges(&alone)),
        (&beside, rim_of(&beside, &Frame::WORLD, 0., 20.)),
    ] {
        let at = |limit: u64| {
            let settings = Settings::new().with_budget(limit);
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let cx = &mut Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
            patch_loop(b, &rim, Continuity::G0, &[], 0., cx)
        };
        let whole = at(u64::MAX).unwrap().done.report.work;
        assert_eq!(at(whole).unwrap().done.report.work, whole);
        let mut told = Vec::new();
        for limit in 0..whole {
            let RepairError::Exhausted { item: 0, work } = at(limit).unwrap_err() else {
                panic!("{limit} of {whole}")
            };
            assert!(work <= limit, "{work} at {limit}");
            if told.last().is_none_or(|&(_, w)| w != work) {
                told.push((limit, work));
            }
        }
        assert!(
            told.windows(2).all(|w| w[0].1 < w[1].1),
            "{whole}: {told:?}"
        );
    }
}

/// A sheet that stands on the flat one goes on standing there. Where it also stands over the hole the patch
/// fills, on a foot of its own or on one that runs on over the rim, that is a new contact: refused by name.
#[test]
fn a_sheet_standing_on_the_flat_one_stays_only_where_it_stood() {
    let d = Document::default();
    let ring = holed(&Frame::WORLD, false, &d);
    let up = Frame::new(Point3::new(0., 10., 0.), -Vec3::Y, Vec3::X).unwrap();
    // On two feet, from `x[0]` to `x[1]` at height `a` and from `x[2]` to `x[3]` at height `b`.
    let feet = |x: [f64; 4], a: f64, b: f64| {
        let [k, l, m, n] = x;
        vec![
            [k, a],
            [l, a],
            [l, 3.],
            [m, 3.],
            [m, b],
            [n, b],
            [n, 5.],
            [k, 5.],
        ]
    };
    let two = [1., 2., 8., 12.];
    let cases = [
        (feet(two, 0., 0.), Some([8., 12.])),
        (feet(two, 1., 0.), Some([8., 12.])),
        (feet(two, 0., -1.), Some([8., 12.])),
        (feet(two, 0., 1.), None),
        (feet([1., 2., 16., 18.], 0., 0.), None),
        (vec![[2., 0.], [8., 0.], [8., 3.], [2., 3.]], Some([5., 8.])),
    ];
    for (at, refused) in cases {
        let at: Vec<_> = at.iter().map(|&[x, z]| Point2::new(x, z)).collect();
        let ends = at.iter().zip(at.iter().cycle().skip(1));
        let sides = ends.map(|(a, b)| Segment::line(*a, *b)).collect();
        let stand = Region::new(sides, vec![], d.resolution()).unwrap();
        let stand = with_cx(&d, |cx| scx_make::sheet(&[stand], &up, cx)).unwrap();
        let both = scx_brep::compound(&[&ring, &stand.body], &d).unwrap().0;
        let rim = rim_of(&both, &Frame::WORLD, 0., 20.);
        assert_eq!(rim.len(), 4);
        for c in [Continuity::G0, Continuity::G1, Continuity::G2] {
            let made = picked(&both, &rim, c);
            let Some([from, to]) = refused else {
                let made = made.unwrap().done.body;
                assert_eq!(made.faces().len(), 2, "{c:?} {at:?}");
                continue;
            };
            let e = made.unwrap_err();
            let RepairError::Cause(RepairCause::Patch(PatchCause::Obstructed { at: p, .. })) = &e
            else {
                panic!("{c:?} {at:?}: {e:?}")
            };
            let p = p.unwrap();
            assert!(p.x > from - 1e-5 && p.x < to + 1e-5, "{c:?} {at:?}: {p:?}");
        }
    }
}

/// A sheet that stands on the flat one and has a hole's corner as its own vertex: the patch goes over that
/// corner without the vertex, so it is refused, whether the sheet also stands on the flat one elsewhere or
/// not. The same with a vertex of its own at that place.
#[test]
fn a_sheet_held_at_a_corner_of_a_hole_is_in_the_way() {
    let d = Document::default();
    let two = square_sheet(&d, vec![square(4., 8.), square(12., 16.)]);
    let up = Frame::new(Point3::new(0., 12., 0.), -Vec3::Y, Vec3::X).unwrap();
    let corner = Point3::new(12., 12., 0.);
    for a in [0., 1.] {
        let at = [
            [1., a],
            [2., a],
            [2., 3.],
            [11., 3.],
            [12., 0.],
            [13., 5.],
            [1., 5.],
        ];
        let at = at.map(|[x, z]| Point2::new(x, z));
        let ends = at.iter().zip(at.iter().cycle().skip(1));
        let sides = ends.map(|(a, b)| Segment::line(*a, *b)).collect();
        let stand = Region::new(sides, vec![], d.resolution()).unwrap();
        let stand = with_cx(&d, |cx| scx_make::sheet(&[stand], &up, cx)).unwrap();
        let apart = scx_brep::compound(&[&two, &stand.body], &d).unwrap().0;
        let there = apart
            .vertices()
            .filter(|v| (v.point() - corner).length() < 1e-9);
        let there: Vec<VertexId> = there.map(|v| v.id()).collect();
        let [keep, gone] = there[..] else {
            panic!("{there:?}")
        };
        let mut held = apart.edit();
        for e in apart.edges().filter(|e| e.ends().contains(&gone)) {
            let ends = e.ends().map(|v| if v == gone { keep } else { v });
            held.edge_mut(e.id()).unwrap().ends = ends;
        }
        held.merge_vertex(gone, keep).unwrap();
        let held = held.finish(&d).map_err(|u| u.cause).unwrap().0;
        assert_eq!(held.vertices().len() + 1, apart.vertices().len());
        for both in [&held, &apart] {
            let rim = rim_of(both, &Frame::WORLD, 0., 20.);
            assert_eq!(rim.len(), 4);
            for c in [Continuity::G0, Continuity::G1, Continuity::G2] {
                let e = picked(both, &rim, c).unwrap_err();
                let RepairError::Cause(RepairCause::Patch(PatchCause::Obstructed { at, .. })) = &e
                else {
                    panic!("{c:?} {a}: {e:?}")
                };
                let off = (at.unwrap() - corner).length();
                assert!(off < 1e-4, "{c:?} {a}: {off}");
            }
        }
    }
}
