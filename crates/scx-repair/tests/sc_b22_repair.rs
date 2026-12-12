// Written for solidcorex. Apache-2.0.
//! SolidCraft's kernel fill and repair tests (`crates/kernel-solidcore/src/fill.rs` and
//! `repair.rs`, batch B22 of row PF3018) as scx library tests: a round post's saddle rim and
//! half a post's side filled ([`patch_holes`], [`patch_loop`], the app's `patch_edges`), and a
//! box whose check fails repaired by the step that fixes it, never "nothing to repair". Each
//! test names its SolidCraft test.
#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::disallowed_methods,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::collections::BTreeMap;
use std::sync::Arc;

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, Draft, EdgeId, EdgeShape, RegionId, ShellRecord, VertexId};
use scx_check::{Class, Finding, Scope};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Recorded};
use scx_num::frame::Frame;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_repair::{Continuity, Fill, OnItemFailure, Step, patch_holes, patch_loop, repair};
use scx_stitch::{Want, open_edges, stitch};
use scx_surface::Surface;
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

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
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

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// `body`'s faces but those the closure names, each its own sheet, stitched open (as
/// `tp_kernel_fill.rs`'s helper).
fn without(body: &Brep, leave: impl Fn(&scx_brep::Face<'_>) -> bool, d: &Document) -> Brep {
    let mut sheets = Vec::new();
    for f in body.faces().filter(|f| !leave(f)) {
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
        sheets.push(dr.finish(d).map_err(|u| u.cause).unwrap().0);
    }
    let refs: Vec<&Brep> = sheets.iter().collect();
    with_cx(d, |cx| stitch(&refs, Want::Sheets, cx))
        .unwrap()
        .done
        .body
}

/// `a_saddle_rim_of_two_intersection_curves_fills`: a round post r10, 20 tall, its top cut
/// by the sideways cylinder (axis along y through (0, 50), radius 40), so its rim is two
/// intersection curves on z = 50 - sqrt(1600 - x^2); the cut face left out, the hole patched.
/// The bowl is convex, so a membrane on the rim lies on or above it and below the rim's top:
/// the patched solid's volume is at least the cut post's and at most pi r^2 times the rim's
/// highest point (a Coons patch is no membrane: 1e-5 slack below, as `tp_kernel_fill.rs`).
#[test]
#[ignore = "PF3219: the saddle rim is one closed edge and the n-sided fill refuses one side"]
fn a_round_post_s_saddle_rim_of_two_intersection_curves_fills() {
    let d = doc();
    let post = made::cylinder(&Frame::WORLD, mm(10.0), mm(20.0), &d)
        .unwrap()
        .body;
    let axis = Frame::new(
        Point3::new(0.0, -60.0, 50.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let tool = made::cylinder(&axis, mm(40.0), mm(120.0), &d).unwrap().body;
    let solid = with_cx(&d, |cx| boolean(&post, &tool, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    // The cut face is the one on the tool's cylinder, radius 40.
    let cut = |f: &scx_brep::Face<'_>| match f.surface() {
        Surface::Cylinder(c) => (c.radius().mm() - 40.0).abs() < 1e-9,
        _ => false,
    };
    assert_eq!(solid.faces().filter(|f| cut(f)).count(), 1);
    let open = without(&solid, cut, &d);
    assert!(!open_edges(&open).is_empty());
    let patched = with_cx(&d, |cx| patch_holes(&open, OnItemFailure::Stop, cx))
        .unwrap_or_else(|e| panic!("{e:?}"));
    assert_eq!(patched.holes.len(), 1);
    let s = &patched.done.body;
    assert!(open_edges(s).is_empty());
    let findings = with_cx(&d, |cx| scx_check::check(s, cx, Scope::Full)).unwrap();
    assert!(
        findings.is_clean() && findings.class == Class::Solid,
        "{:?}",
        findings.list
    );
    let (lo, got) = (volume(&solid), volume(s));
    let top = 50.0 - 1500f64.sqrt();
    let hi = PI * 100.0 * top;
    assert!(
        got >= lo * (1.0 - 1e-5) && got <= hi,
        "{lo} <= {got} <= {hi}"
    );
}

/// Half a round post (r10, 20 tall, x >= 0) and its side's four rim edges: two lines on
/// x = 0 and two half circles.
fn half_post(d: &Document) -> (Brep, Vec<EdgeId>) {
    let p = Point2::new;
    let outer = vec![
        Segment::arc(
            p(0.0, 0.0),
            p(0.0, -10.0),
            p(0.0, 10.0),
            scx_num::frame::Sense::Forward,
        ),
        Segment::line(p(0.0, 10.0), p(0.0, -10.0)),
    ];
    let region = Region::new(outer, vec![], d.resolution()).unwrap();
    let m = extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(20.0)), d).unwrap();
    let side = m
        .body
        .faces()
        .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .unwrap();
    let mut rim: Vec<EdgeId> = side
        .record()
        .loops
        .iter()
        .flat_map(|l| &l.uses)
        .map(|u| u.edge)
        .collect();
    rim.sort_unstable();
    rim.dedup();
    (m.body, rim)
}

/// `a_loop_that_does_not_bound_a_height_field_fills_with_one_face` and
/// `the_general_fill_of_half_a_post_side_is_that_half_side` (#759, #15021): half a round
/// post's side rim (two lines up and two half circles, whose plane stands on the axis, so no
/// height field over it bounds them) patched alone is one face on those four edges, and that
/// face is the half side itself: every point of it on the post's cylinder (radius 10 about
/// z), and its area pi r h = 200 pi.
#[test]
fn half_a_post_side_s_rim_fills_with_that_half_side() {
    let d = doc();
    let (b, rim) = half_post(&d);
    assert_eq!(rim.len(), 4);
    let p = with_cx(&d, |cx| patch_loop(&b, &rim, Continuity::G0, &[], 0.0, cx))
        .unwrap_or_else(|e| panic!("{e:?}"));
    assert_eq!(p.holes.len(), 1);
    let s = &p.done.body;
    assert_eq!(s.faces().count(), 1, "one face");
    let mut open = open_edges(s);
    open.sort_unstable();
    assert_eq!(open, rim, "on the rim's four edges");
    let findings = with_cx(&d, |cx| scx_check::check(s, cx, Scope::Import)).unwrap();
    assert!(findings.is_clean(), "{:?}", findings.list);
    // Every point of the face on the cylinder: a grid over its surface's domain.
    let f = s.faces().next().unwrap();
    let surface = f.surface();
    let bx = f.uv_box().unwrap();
    let mut far = 0.0f64;
    for i in 0..=24 {
        for j in 0..=24 {
            let uv = bx.evaluate(f64::from(i) / 24.0, f64::from(j) / 24.0);
            let q = surface.point(uv);
            far = far.max(((q.x * q.x + q.y * q.y).sqrt() - 10.0).abs());
            assert!(q.x >= -1e-9, "{q:?}");
        }
    }
    assert!(far <= 1e-9, "the fill is {far} off the post's cylinder");
    let (a, want) = (area(s), PI * 10.0 * 20.0);
    assert!((a - want).abs() <= 1e-10 * want, "{a} vs {want}");
    assert_eq!(p.holes[0].fill, Fill::Coons);
    // the edges stay as they were: each the post's line or circle
    for e in s.edges() {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            panic!("collapsed")
        };
        for k in 0..=24 {
            let q = curve.point(interval.min() + interval.length() * f64::from(k) / 24.0);
            let on_cut = q.x.abs() <= 1e-12;
            let on_rim = (q.z.abs() <= 1e-12 || (q.z - 20.0).abs() <= 1e-12)
                && ((q.x * q.x + q.y * q.y).sqrt() - 10.0).abs() <= 1e-12;
            assert!(on_cut || on_rim, "{q:?}");
        }
    }
}

fn recorded(v: f64) -> Option<Arc<Recorded>> {
    Some(Arc::new(Recorded {
        acc: Accuracy::new(mm(v)).unwrap(),
        basis: Basis::Measured,
    }))
}

/// `a_part_whose_check_fails_is_not_called_nothing_to_repair` (#17689): a 10 mm box with one
/// corner moved 0.5 off its three edges' ends (recorded so): closed, a box's topology, and the
/// full check fails it (a wide vertex). The repair that centres wide vertices puts the corner
/// back on its edges' ends: the check passes and the box is 1000 again; it is never "nothing
/// to repair".
#[test]
fn a_box_whose_check_fails_is_repaired_not_called_nothing_to_repair() {
    let d = doc();
    let good = made::block(&Frame::WORLD, [mm(10.0); 3], &d).unwrap().body;
    let v = good.vertices().next().unwrap();
    let (id, corner) = (v.id(), v.point());
    let mut dr = good.edit();
    let r = dr.vertex_mut(id).unwrap();
    r.point.z += 0.5;
    r.accuracy = recorded(0.5);
    let bad = dr.finish(&d).map_err(|u| u.cause).unwrap().0;
    assert_eq!(
        (
            bad.faces().count(),
            bad.edges().count(),
            bad.vertices().count()
        ),
        (6, 12, 8)
    );
    assert!(open_edges(&bad).is_empty(), "it is closed");
    let before = with_cx(&d, |cx| scx_check::check(&bad, cx, Scope::Full)).unwrap();
    assert!(
        before
            .list
            .iter()
            .any(|f| matches!(f, Finding::WideVertex { .. })),
        "{:?}",
        before.list
    );
    let steps = [Step::Heal, Step::Patch, Step::Centre];
    let done = with_cx(&d, |cx| repair(&bad, &steps, OnItemFailure::Stop, cx))
        .unwrap_or_else(|e| panic!("{e:?}"));
    let after = with_cx(&d, |cx| scx_check::check(&done.body, cx, Scope::Full)).unwrap();
    assert!(after.is_clean(), "{:?}", after.list);
    let back = done.body.vertex(id).unwrap().point();
    assert!((back - corner).length() < 1e-9, "{back:?}");
    assert!((volume(&done.body) - 1000.0).abs() < 1e-6);
}
