// Written for solidcorex. Apache-2.0.
//! PF3018 B27: SolidCraft's edge-fill tests (`crates/kernel-solidcore/src/fill.rs`) restated
//! over [`patch_edges`] on SolidCraft's cut cup: a prism on a polygon, 20 high, its top cut
//! by a cylinder of radius 40 along y at z = 50, less the cut top; the rim's edges picked at
//! their middles. Truth: the patched body passes its exit proof (closed, Full-clean), the
//! hole's own edge count, a crown's linear and opposite bumps, a planar loop's plane, area
//! bounds of the patch and invariance of the area under pick order and a rigid move.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    missing_docs,
    clippy::disallowed_methods
)]

use core::f64::consts::TAU;

use scx_bodyq::{PointClass, classify_point};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId, RegionId};
use scx_mass::{RelAccuracy, area, face_area};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_repair::Fill;
use scx_surface::Surface;
use scx_surfacing::fill::{Patch, PatchSpec, patch_edges};

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn acc() -> RelAccuracy {
    RelAccuracy::new(1e-10).unwrap()
}

fn body_area(b: &Brep) -> f64 {
    area(
        b,
        acc(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn area_of(b: &Brep, f: FaceId) -> f64 {
    face_area(
        b.face(f).unwrap(),
        acc(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// SolidCraft's `cut_height`: the cutting cylinder's underside over `x`.
fn cut_height(x: f64) -> f64 {
    50.0 - (1600.0 - x * x).sqrt()
}

/// SolidCraft's `cup`: the cut prism less its cut top (a sheet), and a point on each rim edge
/// (the polygon sides' middles in plan, at the cut's height).
fn cup(corners: &[[f64; 2]]) -> (Brep, Vec<Point3>) {
    let d = Document::default();
    let n = corners.len();
    let q = |k: usize| Point2::new(corners[k % n][0], corners[k % n][1]);
    let outer = (0..n).map(|k| Segment::line(q(k), q(k + 1))).collect();
    let r = Region::new(outer, vec![], d.resolution()).unwrap();
    let prism = with_cx(|cx| {
        scx_make::extrude(
            &r,
            &Frame::WORLD,
            scx_make::Span::new(mm(0.0), mm(20.0)),
            cx,
        )
    })
    .unwrap()
    .body;
    let axis = Frame::new(Point3::new(0.0, -60.0, 50.0), Vec3::Y, Vec3::X).unwrap();
    let tool = with_cx(|cx| scx_make::cylinder(&axis, mm(40.0), mm(120.0), cx))
        .unwrap()
        .body;
    let solid = with_cx(|cx| boolean(&prism, &tool, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let top: Vec<FaceId> = solid
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(top.len(), 1, "one cut top");
    let open = with_cx(|cx| scx_local::remove_faces(&solid, &top, cx))
        .unwrap()
        .done
        .body;
    let rim = (0..n)
        .map(|k| {
            let (a, b) = (q(k), q(k + 1));
            let (x, y) = (0.5 * (a.x + b.x), 0.5 * (a.y + b.y));
            Point3::new(x, y, cut_height(x))
        })
        .collect();
    (open, rim)
}

fn regular(n: usize, phase: f64) -> Vec<[f64; 2]> {
    (0..n)
        .map(|k| {
            let a = phase + k as f64 * TAU / n as f64;
            [20.0 * a.cos(), 20.0 * a.sin()]
        })
        .collect()
}

fn patch(open: &Brep, rim: &[Point3], crown: f64) -> Patch {
    let spec = PatchSpec {
        crown,
        ..PatchSpec::default()
    };
    with_cx(|cx| patch_edges(open, rim, &spec, cx)).unwrap_or_else(|e| panic!("{e:?}"))
}

/// The patch's faces' total area. (The pin's G0 fill of a loop that is not planar is one
/// height-field face; scx's is the n-sided patch, a face per side, the same hole closed.)
fn patched_area(p: &Patch) -> f64 {
    assert!(!p.hole.faces.is_empty());
    let b = p.body.solid().unwrap().body.body();
    p.hole.faces.iter().map(|&f| area_of(b, f)).sum()
}

/// The height of `b`'s top over `(x, y)`: where the vertical line from inside the cup at
/// z = 1 leaves the body, by bisection on point classification (independent of the patch's
/// faces).
fn height_over(b: &Brep, x: f64, y: f64) -> f64 {
    let inside = |z: f64| {
        matches!(
            classify_point(b, Point3::new(x, y, z), &mut Budget::unlimited(), &Stop::new()).unwrap(),
            PointClass::In(r) if r != RegionId::OUTSIDE
        )
    };
    let (mut lo, mut hi) = (1.0, 60.0);
    assert!(inside(lo) && !inside(hi));
    while hi - lo > 1e-10 {
        let m = 0.5 * (lo + hi);
        if inside(m) {
            lo = m;
        } else {
            hi = m;
        }
    }
    0.5 * (lo + hi)
}

/// `b` passes the Full check as a solid with nothing found.
fn clean(b: &Brep, crown: f64) {
    let r = with_cx(|cx| scx_check::check(b, cx, scx_check::Scope::Full)).unwrap();
    assert_eq!(r.class, scx_check::Class::Solid, "crown {crown}: {r:?}");
    assert!(r.list.is_empty(), "crown {crown}: {r:?}");
}

/// SolidCraft `a_crowned_patch_fills_its_middle_and_keeps_its_edges`: crowns of +-0.1 are
/// free-form faces closing the cup Full-clean, their middles 2 x 0.1 x the loop's size apart
/// (within 10%: the loop's plane is a little tilted); a planar loop is its plane whatever the
/// crown. (SolidCraft crowns +-0.25 and checks the patch face alone:
/// the cup's middle is about 55 across, so -0.25 drops the middle about 14 below a top 10
/// high, through the floor; here the cup is closed and checked, so the crowns stay clear.)
#[test]
fn a_crowned_patch_fills_its_middle_and_keeps_its_edges() {
    let (open, rim) = cup(&regular(5, 0.3));
    let plain = patch(&open, &rim, 0.0);
    let pa = patched_area(&plain);
    let base = height_over(plain.body.solid().unwrap().body.body(), 0.0, 0.0);
    let mut bumps = Vec::new();
    for crown in [0.1, -0.1] {
        let full = patch(&open, &rim, crown);
        let a = patched_area(&full);
        let b = full.body.solid().unwrap().body.body();
        assert!(
            full.hole
                .faces
                .iter()
                .all(|&f| !matches!(b.face(f).unwrap().surface(), Surface::Plane(_)))
        );
        clean(b, crown);
        assert!((a - pa).abs() > 1e-3 * pa, "crown {crown} changed nothing");
        bumps.push(height_over(b, 0.0, 0.0) - base);
    }
    // Crowned, the fill is the loop's height field moved by crown x the size of its box (the
    // pin's; the loop's box in plan and 1% more each way, about 55 here); the plain fill is
    // scx's n-sided patch, so the two crowns are measured from each other: 2 x 0.1 x size apart.
    let corners = regular(5, 0.3);
    let span = |k: usize| {
        let v = corners.iter().map(|c| c[k]);
        v.clone().fold(f64::MIN, f64::max) - v.fold(f64::MAX, f64::min)
    };
    let size = 1.02 * span(0).hypot(span(1));
    let apart = bumps[0] - bumps[1];
    assert!(
        (apart - 0.2 * size).abs() < 0.1 * 0.2 * size,
        "{bumps:?} against 0.2 x {size}"
    );

    // A box less its top: a planar loop is its plane, crowned or not.
    let boxed = with_cx(|cx| scx_make::block(&Frame::WORLD, [mm(10.0); 3], cx))
        .unwrap()
        .body;
    let top: Vec<FaceId> = boxed
        .faces()
        .filter(|f| match f.surface() {
            Surface::Plane(p) => (p.frame().origin().z - 10.0).abs() < 1e-9,
            _ => false,
        })
        .map(scx_brep::Face::id)
        .collect();
    let lid_open = with_cx(|cx| scx_local::remove_faces(&boxed, &top, cx))
        .unwrap()
        .done
        .body;
    let picks = [
        Point3::new(5.0, 0.0, 10.0),
        Point3::new(10.0, 5.0, 10.0),
        Point3::new(5.0, 10.0, 10.0),
        Point3::new(0.0, 5.0, 10.0),
    ];
    let lid = patch(&lid_open, &picks, 1.0);
    assert_eq!(lid.hole.fill, Fill::Plane, "a planar loop is a plane");
}

/// SolidCraft `a_flat_corner_between_two_edges_is_kept`: a rim of five straight-in-plan edges,
/// two of them in line (a 180 degree corner between them), the corners at different heights.
/// SolidCraft hangs ruled walls from a rim of lines; here the same plan is SolidCraft's cut cup
/// (the rim on the cylinder). The patch takes all five edges, its area between the
/// 28 x 28 plan's and 5% more.
#[test]
fn a_flat_corner_between_two_edges_is_kept() {
    let corners = [
        [-14.0, -14.0],
        [0.0, -14.0],
        [14.0, -14.0],
        [14.0, 14.0],
        [-14.0, 14.0],
    ];
    let (open, rim) = cup(&corners);
    let p = patch(&open, &rim, 0.0);
    assert_eq!(
        p.hole.edges.len(),
        5,
        "all five edges, the flat corner kept"
    );
    let a = patched_area(&p);
    let plan = 28.0 * 28.0;
    assert!(a > plan * 0.99 && a < plan * 1.05, "{a}");
}

/// SolidCraft `the_fill_does_not_depend_on_pick_order_or_where_the_body_is`: picks shuffled
/// give the same patch (the same area to 1e-9), and the cup moved and turned the same area to
/// 1e-6.
#[test]
fn the_fill_does_not_depend_on_pick_order_or_where_the_body_is() {
    let (open, rim) = cup(&regular(5, 0.3));
    let a = patch(&open, &rim, 0.0);
    let mut shuffled = rim.clone();
    shuffled.rotate_left(3);
    shuffled.swap(0, 1);
    let b = patch(&open, &shuffled, 0.0);
    let area_a = patched_area(&a);
    let area_b = patched_area(&b);
    assert!(
        (area_a - area_b).abs() < area_a * 1e-9,
        "{area_a} vs {area_b}"
    );
    assert!(
        (body_area(a.body.solid().unwrap().body.body())
            - body_area(b.body.solid().unwrap().body.body()))
        .abs()
            < area_a * 1e-9
    );

    // Turned by 0.7 about (1, 2, 3) through the origin, then moved by (130, -70, 40).
    let axis = Vec3::new(1.0, 2.0, 3.0);
    let turn = Affine::rotation(Point3::ORIGIN, axis, 0.7).unwrap();
    let shift = Affine::translation(Vec3::new(130.0, -70.0, 40.0));
    let doc = Document::default();
    let mut d = open.edit();
    d.transform(&turn, &doc).unwrap();
    d.transform(&shift, &doc).unwrap();
    let moved = d.finish(&doc).unwrap().0;
    let moved_rim: Vec<Point3> = rim.iter().map(|p| shift.apply(turn.apply(*p))).collect();
    let c = patch(&moved, &moved_rim, 0.0);
    let area_c = patched_area(&c);
    assert!(
        (area_a - area_c).abs() < area_a * 1e-6,
        "{area_a} vs moved {area_c}"
    );
}
