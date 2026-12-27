// Written for solidcorex. Apache-2.0.
//! Blends that consume a support face (row `BL33`), against closed forms. Each round (or
//! chamfer) takes one of its supports whole: two rounds meet tangent where the face between
//! them was, so their rails coincide (a slab's top rounded into a half cylinder, a hole's
//! wall rounded away from both rims, a boss's side rounded away from its rim and root), or a
//! rail lands on the face's far edge (an L-block's inside corner rounded or chamfered to its
//! faces' full width). The consumed face is removed and the coincident edges are one edge.
//!
//! Truths (the brep-bench cases of the same names, each checked against the manifest's
//! value): the slab `10 (16 + 2π)`; the hole `800 - 18π - 4π (3 + d) (1 - π/4)` with
//! `d = (10 - 3π) / (12 - 3π)` the corner section's centroid's distance from its corner
//! (Pappus, `r = 1`); the boss `6400 + 100π + (8π/3)(10 - 3π)` (Pappus, `r = 2`); the
//! L-block `10 (100 - 49π/4)` rounded and `10 (51 + 49/2)` chamfered. Areas likewise.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;
use scx_brep::op::PlainCx;

use scx_blend::{BlendAsk, Blended, Chamfer, InsertError, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Contacts, Scope};
use scx_make::{Span, cylinder, extrude};
use scx_mass::{RelAccuracy, area, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn p2(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn extruded(segs: Vec<Segment>, frame: &Frame, z0: f64, z1: f64) -> Brep {
    let doc = Document::default();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    extrude(
        &region,
        frame,
        Span::new(mm(z0), mm(z1)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

fn polygon(pts: &[[f64; 2]]) -> Vec<Segment> {
    (0..pts.len())
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
            Segment::line(p2(a[0], a[1]), p2(b[0], b[1]))
        })
        .collect()
}

fn rect(x0: f64, y0: f64, x1: f64, y1: f64, z0: f64, z1: f64) -> Brep {
    extruded(
        polygon(&[[x0, y0], [x1, y0], [x1, y1], [x0, y1]]),
        &Frame::WORLD,
        z0,
        z1,
    )
}

/// The cylinder of radius `r` on the z axis from `z0` to `z1`.
fn cyl(r: f64, z0: f64, z1: f64) -> Brep {
    let frame = Frame::new(
        Point3::new(0.0, 0.0, z0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    cylinder(
        &frame,
        mm(r),
        mm(z1 - z0),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

fn combine(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, op, &mut cx).unwrap().body
}

/// The L-block: the xz profile through (0,0), (10,0), (10,3), (3,3), (3,10), (0,10), run
/// from y = 0 to y = 10.
fn l_block() -> Brep {
    let pts = [
        [0.0, 0.0],
        [10.0, 0.0],
        [10.0, 3.0],
        [3.0, 3.0],
        [3.0, 10.0],
        [0.0, 10.0],
    ];
    // local x along x, local y along z, the run (local z) along -y
    let frame = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    extruded(polygon(&pts), &frame, -10.0, 0.0)
}

/// The edges every point of which (ends and middle) `on` takes.
fn edges_where(body: &Brep, on: impl Fn(Point3) -> bool) -> Vec<EdgeId> {
    body.edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            [interval.min(), interval.mid(), interval.max()]
                .iter()
                .all(|t| on(curve.point(*t)))
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// The circle edges of radius `r` at heights `zs` about the z axis.
fn rims(body: &Brep, r: f64, zs: &[f64]) -> Vec<EdgeId> {
    edges_where(body, |q| {
        (fmath::hypot(q.x, q.y) - r).abs() < 1e-9 && zs.iter().any(|z| (q.z - z).abs() < 1e-9)
    })
}

fn ask(edges: Vec<EdgeId>, size: &Size, section: Section) -> BlendAsk {
    BlendAsk {
        edges,
        size: size.clone(),
        section,
    }
}

fn round(edges: Vec<EdgeId>, r: f64) -> BlendAsk {
    ask(edges, &Size::Radius(mm(r)), Section::Circle)
}

fn run(body: &Brep, asks: &[BlendAsk]) -> Blended {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend(body, asks, &mut cx).unwrap()
}

fn rel() -> RelAccuracy {
    RelAccuracy::new(1e-12).unwrap()
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        rel(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn surface_area(b: &Brep) -> f64 {
    area(
        b,
        rel(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The body passes the check as a solid, and its contract.
fn sound(b: &Brep) {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(b, &mut cx, Scope::Import).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    scx_check::contract(b, &mut cx, Contacts::Refused).unwrap();
}

fn close(a: f64, b: f64) {
    assert!((a - b).abs() <= 1e-9 * b.abs().max(1.0), "{a} != {b}");
}

/// Built, sound, of the volume and area given, with `faces` faces, and bit-equal on a
/// repeat.
fn check(body: &Brep, asks: &[BlendAsk], v: f64, a: f64, faces: usize) -> Brep {
    let got = run(body, asks);
    let b = got.done.body;
    sound(&b);
    close(vol(&b), v);
    close(surface_area(&b), a);
    assert_eq!(b.faces().len(), faces);
    let again = run(body, asks);
    assert_eq!(
        scx_record::encode(&b).unwrap(),
        scx_record::encode(&again.done.body).unwrap()
    );
    b
}

/// The hole's and boss's corner section's centroid distance from its corner, per unit
/// radius.
fn d() -> f64 {
    (10.0 - 3.0 * PI) / (12.0 - 3.0 * PI)
}

#[test]
fn the_closed_forms_are_the_manifest_values() {
    close(160.0 + 20.0 * PI, 222.831_853_071_795_88);
    close(152.0 + 24.0 * PI, 227.398_223_686_155_03);
    close(
        800.0 - 18.0 * PI - 4.0 * PI * (3.0 + d()) * (1.0 - PI / 4.0),
        734.758_662_484_697_7,
    );
    close(960.0 - 36.0 * PI + 8.0 * PI * PI, 925.859_499_679_482_4);
    close(
        6400.0 + 100.0 * PI + (8.0 * PI / 3.0) * (10.0 - 3.0 * PI),
        6_718.978_234_245_993,
    );
    close(3840.0 - 40.0 * PI + 20.0 * PI * PI, 3_911.728_381_878_195_3);
    close(10.0 * (100.0 - 49.0 * PI / 4.0), 615.154_899_935_250_3);
    close(460.0 + 21.0 * PI / 2.0, 492.986_722_862_692_83);
    close(10.0 * (51.0 + 24.5), 755.0);
    close(411.0 + 70.0 * 2.0_f64.sqrt(), 509.994_949_366_116_66);
}

#[test]
fn a_slab_top_rounded_from_both_sides_is_a_half_cylinder() {
    let body = rect(0.0, 0.0, 10.0, 4.0, 0.0, 6.0);
    let edges = edges_where(&body, |q| {
        (q.z - 6.0).abs() < 1e-9 && (q.y * (q.y - 4.0)).abs() < 1e-9
    });
    assert_eq!(edges.len(), 2);
    let b = check(
        &body,
        &[round(edges, 2.0)],
        160.0 + 20.0 * PI,
        152.0 + 24.0 * PI,
        7,
    );
    // the top is gone: no plane at z = 6, and the two rounds share the line y = 2, z = 6
    assert!(b.faces().all(|f| match f.surface() {
        Surface::Plane(pl) =>
            (pl.frame().origin().z - 6.0).abs() > 1e-9 || Vec3::from(pl.frame().z()).z.abs() < 0.5,
        _ => true,
    }));
    let ridge = edges_where(&b, |q| (q.y - 2.0).abs() < 1e-9 && (q.z - 6.0).abs() < 1e-9);
    assert_eq!(ridge.len(), 1);
}

#[test]
fn a_hole_rounded_from_both_rims_to_its_waist() {
    let body = combine(
        &rect(-10.0, -10.0, 10.0, 10.0, 0.0, 2.0),
        &cyl(3.0, -1.0, 3.0),
        BooleanOp::Subtract,
    );
    let edges = rims(&body, 3.0, &[0.0, 2.0]);
    check(
        &body,
        &[round(edges, 1.0)],
        800.0 - 18.0 * PI - 4.0 * PI * (3.0 + d()) * (1.0 - PI / 4.0),
        960.0 - 36.0 * PI + 8.0 * PI * PI,
        8,
    );
}

#[test]
fn a_boss_rounded_at_rim_and_root_is_an_s() {
    let body = combine(
        &rect(-20.0, -20.0, 20.0, 20.0, 0.0, 4.0),
        &cyl(5.0, 4.0, 8.0),
        BooleanOp::Union,
    );
    let edges = rims(&body, 5.0, &[4.0, 8.0]);
    check(
        &body,
        &[round(edges, 2.0)],
        6400.0 + 100.0 * PI + (8.0 * PI / 3.0) * (10.0 - 3.0 * PI),
        3840.0 - 40.0 * PI + 20.0 * PI * PI,
        9,
    );
}

fn inside(body: &Brep) -> Vec<EdgeId> {
    edges_where(body, |q| {
        (q.x - 3.0).abs() < 1e-9 && (q.z - 3.0).abs() < 1e-9
    })
}

#[test]
fn an_l_block_inside_corner_rounded_to_its_faces_full_width() {
    let body = l_block();
    close(vol(&body), 510.0);
    let b = check(
        &body,
        &[round(inside(&body), 7.0)],
        10.0 * (100.0 - 49.0 * PI / 4.0),
        460.0 + 21.0 * PI / 2.0,
        7,
    );
    // the round meets x = 10 and z = 10 along the faces' old far edges
    assert_eq!(
        edges_where(&b, |q| (q.x - 10.0).abs() < 1e-9
            && (q.z - 3.0).abs() < 1e-9)
        .len(),
        1
    );
}

#[test]
fn an_l_block_inside_corner_chamfered_to_its_faces_full_width() {
    let body = l_block();
    check(
        &body,
        &[ask(
            inside(&body),
            &Size::Chamfer(Chamfer::Equal(mm(7.0))),
            Section::Chord,
        )],
        10.0 * (51.0 + 24.5),
        411.0 + 70.0 * 2.0_f64.sqrt(),
        7,
    );
}

/// The cylinder of radius `r` from `o` along `d`, `h` long.
fn drill(o: [f64; 3], d: Vec3, r: f64, h: f64) -> Brep {
    let x = if d.z.abs() > 0.5 {
        Vec3::new(1.0, 0.0, 0.0)
    } else {
        Vec3::new(0.0, 0.0, 1.0)
    };
    let frame = Frame::new(Point3::new(o[0], o[1], o[2]), d, x).unwrap();
    cylinder(
        &frame,
        mm(r),
        mm(h),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

/// The edges of a body a case rounds.
type On<'a> = &'a dyn Fn(&Brep) -> Vec<EdgeId>;

/// A hole whose mouth lies whole in the strip a round takes off its face (row `PF677`): no
/// rail meets the mouth, and the trimmed face kept its loop outside itself, a body that passed
/// the check with the hole's volume wrong. Where the mouth lies strictly inside the band the
/// round opens the hole, as drilling after it does (the blend keeps the cut, row `PT202`;
/// row `PF809`), and so where it touches the contact line (row `PF7372`) and where the hole goes
/// through the block (row `PF8643`). A hole across the rail and one
/// clear of the strip build, to the body drilled after the round.
#[test]
fn a_hole_in_the_strip_a_round_takes_is_not_lost() {
    let (y, z) = (Vec3::new(0.0, 1.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
    let shaft = cyl(20.0, 0.0, 60.0);
    let block = rect(0.0, 0.0, 30.0, 20.0, 0.0, 10.0);
    let rim = |b: &Brep| rims(b, 20.0, &[60.0]);
    let side = |b: &Brep| edges_where(b, |q| q.y.abs() < 1e-9 && (q.z - 10.0).abs() < 1e-9);
    let cases: [(&str, &Brep, On<'_>, Brep, bool); 10] = [
        (
            "side",
            &shaft,
            &rim,
            drill([0.0, 10.0, 59.0], y, 0.5, 20.0),
            true,
        ),
        (
            "side, small",
            &shaft,
            &rim,
            drill([0.0, 10.0, 59.2], y, 0.3, 20.0),
            true,
        ),
        (
            "at the rail",
            &shaft,
            &rim,
            drill([0.0, 10.0, 58.5], y, 0.5, 20.0),
            true,
        ),
        (
            "top",
            &shaft,
            &rim,
            drill([16.6, 9.6, 50.0], z, 0.3, 30.0),
            true,
        ),
        (
            "across the side's rail",
            &shaft,
            &rim,
            drill([0.0, 10.0, 58.0], y, 0.5, 20.0),
            true,
        ),
        (
            "across the top's rail",
            &shaft,
            &rim,
            drill([0.0, 17.0, 50.0], z, 2.0, 30.0),
            true,
        ),
        (
            "below the rail",
            &shaft,
            &rim,
            drill([0.0, 10.0, 55.0], y, 0.5, 20.0),
            true,
        ),
        (
            "block",
            &block,
            &side,
            drill([9.0, 1.0, -5.0], z, 0.4, 30.0),
            true,
        ),
        (
            "block, across",
            &block,
            &side,
            drill([9.0, 2.0, -5.0], z, 0.4, 30.0),
            true,
        ),
        (
            "block, clear",
            &block,
            &side,
            drill([9.0, 5.0, -5.0], z, 0.4, 30.0),
            true,
        ),
    ];
    for (what, whole, on, tool, builds) in cases {
        let rounded = run(whole, &[round(on(whole), 2.0)]).done.body;
        let want = vol(&combine(&rounded, &tool, BooleanOp::Subtract));
        let body = combine(whole, &tool, BooleanOp::Subtract);
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        match blend(&body, &[round(on(&body), 2.0)], &mut cx) {
            Ok(b) => close(vol(&b.done.body), want),
            Err(e) => {
                assert!(!builds, "{what}: {e:?}");
                assert!(matches!(e, InsertError::Consumed { .. }), "{what}: {e:?}");
            }
        }
    }
}

/// Simpson's rule on `f` over `[a, b]`, 4000 spans.
fn simpson(a: f64, b: f64, f: impl Fn(f64) -> f64) -> f64 {
    let n = 4000_u32;
    let h = (b - a) / f64::from(n);
    let mid: f64 = (1..n)
        .map(|i| if i % 2 == 1 { 4.0 } else { 2.0 } * f(a + h * f64::from(i)))
        .sum();
    (f(a) + mid + f(b)) * h / 3.0
}

/// The integral over the disc of radius `r` about `c` of `f(s, w)`, `s` across the contact line
/// at `s = contact` and `w` the disc's half-width there, cut at the contact line, where the
/// round's section has a jump of curvature.
fn over_disc(c: f64, r: f64, contact: f64, f: impl Fn(f64, f64) -> f64) -> f64 {
    let g = |t: f64| {
        let w = r * fmath::cos(t);
        f(c + r * fmath::sin(t), w) * w
    };
    let cut = fmath::asin(((contact - c) / r).clamp(-1.0, 1.0));
    simpson(-0.5 * PI, cut, g) + simpson(cut, 0.5 * PI, g)
}

/// The shaft r 20 x 60 with its top rim rounded r 2, less a drill of radius `r` along y from
/// y = 10 outward at height `zc`: the round's radius at height z is `18 + sqrt(4 - (z - 58)^2)`
/// above 58, and the void at height z is `sqrt(R^2 - x^2) - 10` deep, integrated across the
/// drill's width in closed form.
fn drilled_shaft(zc: f64, r: f64) -> f64 {
    let radius = |z: f64| {
        let h = (z - 58.0).max(0.0);
        18.0 + (4.0 - h * h).sqrt()
    };
    let rounded = PI * 400.0 * 58.0 + PI * (2.0 * 324.0 + 36.0 * PI + 16.0 / 3.0);
    rounded
        - over_disc(zc, r, 58.0, |z, w| {
            let q = radius(z);
            w * (q * q - w * w).sqrt() + q * q * fmath::asin(w / q) - 20.0 * w
        })
}

/// The block 30 x 20 x 10 with its top edge along x (at y = 0) rounded r 2, less a blind hole of
/// radius `r` from z = 5 up at `y = yc`: the round is `2 - sqrt(4 - (2 - y)^2)` deep at y < 2.
fn drilled_block(yc: f64, r: f64) -> f64 {
    6000.0
        - 30.0 * (4.0 - PI)
        - over_disc(yc, r, 2.0, |y, w| {
            let h = (2.0 - y).max(0.0);
            2.0 * w * (3.0 + (4.0 - h * h).sqrt())
        })
}

/// A blind drill from `o` along y (`up` false) or z, its start vertex `turn` about its axis.
fn turned_drill(o: [f64; 3], up: bool, r: f64, turn: f64) -> Brep {
    let (x, y, z) = (
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    );
    let (axis, a, b) = if up { (z, x, y) } else { (y, z, x) };
    let seam = a * fmath::cos(turn) + b * fmath::sin(turn);
    let frame = Frame::new(Point3::new(o[0], o[1], o[2]), axis, seam).unwrap();
    let mut plain = PlainCx::new();
    let doc = Document::default();
    cylinder(&frame, mm(r), mm(20.0), &mut plain.cx(&doc))
        .unwrap()
        .body
}

/// The block 40 x 20 x 10 less a hole of radius `rh` through it at `y = yc`, its `n` edges along x at
/// y = 20 rounded `r`: each round is `r - sqrt(r^2 - (y - (20 - r))^2)` deep past `y = 20 - r`.
fn holed_block(yc: f64, rh: f64, r: f64, n: u32) -> f64 {
    let n = f64::from(n);
    8000.0
        - n * 40.0 * r * r * (1.0 - 0.25 * PI)
        - over_disc(yc, rh, 20.0 - r, |y, w| {
            let h = (y - 20.0 + r).max(0.0);
            2.0 * w * (10.0 - n * (r - (r * r - h * h).sqrt()))
        })
}

/// Row `PF8643`: a hole through the block whose mouth lies in the strip a round takes opens into
/// the round, as a blind one does, on the block and on its NURBS twin (row `PF8157`): the hole r 3 at
/// (20, 14.5) under one round, whose contact line crosses the mouth at r 8.4, touches it at 8.5 and
/// leaves it whole in the strip from there on; and a hole r 1 between two rounds, each mouth in a
/// strip. The pin builds r 9.2 (7017.324665).
#[test]
fn a_hole_through_the_block_in_the_strip_a_round_takes_opens() {
    assert!((holed_block(14.5, 3.0, 9.2, 1) - 7_017.324_67).abs() < 1e-5);
    let block = rect(0.0, 0.0, 40.0, 20.0, 0.0, 10.0);
    let z = Vec3::new(0.0, 0.0, 1.0);
    for (yc, rh, r, tops) in [
        (14.5, 3.0, 8.4, [10.0].as_slice()),
        (14.5, 3.0, 8.5, &[10.0]),
        (14.5, 3.0, 8.6, &[10.0]),
        (14.5, 3.0, 9.2, &[10.0]),
        (14.5, 3.0, 10.0, &[10.0]),
        (17.5, 1.0, 4.5, &[0.0, 10.0]),
    ] {
        let tool = drill([20.0, yc, -5.0], z, rh, 30.0);
        let body = combine(&block, &tool, BooleanOp::Subtract);
        let twin = scx_bodyq::nurbs_twin(&body, &[]).unwrap().body;
        let want = holed_block(yc, rh, r, u32::try_from(tops.len()).unwrap());
        for (what, b) in [("planes", &body), ("nets", &twin)] {
            let on = edges_where(b, |q| {
                (q.y - 20.0).abs() < 1e-9 && tops.iter().any(|t| (q.z - t).abs() < 1e-9)
            });
            assert_eq!(on.len(), tops.len());
            let doc = Document::default();
            let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let out = blend(b, &[round(on, r)], &mut cx)
                .unwrap_or_else(|e| panic!("{what}, r {r}: {e:?}"))
                .done
                .body;
            let v = vol(&out);
            assert!((v - want).abs() < 1e-5, "{what}, r {r}: {v} for {want}");
            full(&out);
        }
    }
}

/// The places of a mouth's start vertex: at the touch, across from it, and between.
const TURNS: [f64; 7] = [0.0, 1.0, 0.5 * PI, 2.0, 3.0, PI, 1.5 * PI];

/// `body`'s rim or edge `edges` rounded r 2 opens the drilled hole: `want`, Full-clean. The
/// volume is asked to 1e-11: at 1e-12 the integrator gives up (`StepControl`) on the shaft with
/// the hole r 0.3 at a quarter turn, 1e-5 short, also where it is rounded first and then drilled.
fn opens(body: &Brep, edges: Vec<EdgeId>, want: f64, what: &str) {
    let out = run(body, &[round(edges, 2.0)]).done.body;
    let v = volume(
        &out,
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    assert!((v - want).abs() < 1e-6, "{what}: {v} for {want}");
    full(&out);
}

/// Row `PF7372`: a hole whose mouth touches the round's contact line from the strip the round
/// takes opens into the round, wherever the drill's start vertex lies, just past the line, on
/// it and just short of it (`off` along the wall, towards the rim), as it does clear of the line
/// either way. From 1.5e-5 past the line to 1e-5 short of it the hole's wall was left standing
/// through the round at most turns (0.0636 mm3 short for r 0.5), and refused at the others. The
/// pin refuses the touching mouth; its shaft rounded first and then drilled has the volume
/// 75284.973326143 at r 0.5.
#[test]
fn a_mouth_touching_a_rim_round_s_contact_opens_at_every_turn() {
    assert!((drilled_shaft(58.5, 0.5) - 75_284.973_326_143).abs() < 1e-7);
    let shaft = cyl(20.0, 0.0, 60.0);
    for (r, offs) in [
        (0.5, [-1.5e-5, 0.0, 1e-5].as_slice()),
        (0.3, &[-4e-5, -1.5e-5, 0.0, 1e-5, 4e-5]),
    ] {
        for (turn, off) in TURNS
            .iter()
            .flat_map(|t| offs.iter().map(move |o| (*t, *o)))
        {
            let zc = 58.0 + r + off;
            let tool = turned_drill([0.0, 10.0, zc], false, r, turn);
            let body = combine(&shaft, &tool, BooleanOp::Subtract);
            let what = format!("r {r}, turn {turn}, off {off:e}");
            opens(
                &body,
                rims(&body, 20.0, &[60.0]),
                drilled_shaft(zc, r),
                &what,
            );
        }
    }
}

/// The same beside a straight round on a block, a blind hole r 0.4 (0.026 mm3 short on main).
#[test]
fn a_mouth_touching_a_straight_round_s_contact_opens_at_every_turn() {
    let block = rect(0.0, 0.0, 30.0, 20.0, 0.0, 10.0);
    for turn in TURNS {
        for off in [-4e-5, -1.5e-5, 0.0, 1e-5, 4e-5] {
            let yc = 1.6 - off;
            let tool = turned_drill([9.0, yc, 5.0], true, 0.4, turn);
            let body = combine(&block, &tool, BooleanOp::Subtract);
            let on = edges_where(&body, |q| q.y.abs() < 1e-9 && (q.z - 10.0).abs() < 1e-9);
            let what = format!("turn {turn}, off {off:e}");
            opens(&body, on, drilled_block(yc, 0.4), &what);
        }
    }
}

/// The solid of the profile `pts` (y, z) run along x from 0 to 30.
fn run_along_x(pts: &[[f64; 2]]) -> Brep {
    let frame = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    )
    .unwrap();
    extruded(polygon(pts), &frame, 0.0, 30.0)
}

/// The drill of radius `r` at `at` (x, y) up from z = 5 to `top`.
fn drill_to(at: [f64; 2], r: f64, top: f64) -> Brep {
    let frame = Frame::new(
        Point3::new(at[0], at[1], 5.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let doc = Document::default();
    cylinder(&frame, mm(r), mm(top - 5.0), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

/// The block's edge along x at y = 0, z = 10.
fn front_edge(body: &Brep) -> Vec<EdgeId> {
    edges_where(body, |q| q.y.abs() < 1e-9 && (q.z - 10.0).abs() < 1e-9)
}

/// Row `PF7372` (review 1231J): a shelf over a kept hole's mouth, joined to the block away from
/// the round or a solid of its own, is not drilled: 32 zones of air above the mouth, less than
/// a kept cut's void is run out by, under a shelf thicker than that run and one thinner than
/// what is left of it, and 100 zones, past the run. The hole touches the contact line, or lies
/// whole in the band. The block's own closed form and the shelf's boxes; a run left in the
/// shelf took 0.000161 mm3 of it.
#[test]
fn a_shelf_over_a_kept_hole_s_mouth_is_not_drilled() {
    for (gap, thick) in [(32e-5, 2.0), (32e-5, 16e-5), (100e-5, 2.0)] {
        let (low, high) = (10.0 + gap, 10.0 + gap + thick);
        let joined = run_along_x(&[
            [0.0, 0.0],
            [20.0, 0.0],
            [20.0, high],
            [1.0, high],
            [1.0, low],
            [10.0, low],
            [10.0, 10.0],
            [0.0, 10.0],
        ]);
        let apart = combine(
            &rect(0.0, 0.0, 30.0, 20.0, 0.0, 10.0),
            &rect(0.0, 1.0, 30.0, 20.0, low, high),
            BooleanOp::Union,
        );
        let shelf = 30.0 * 19.0 * thick;
        for (part, more, name) in [
            (&joined, shelf + 30.0 * 10.0 * gap, "joined"),
            (&apart, shelf, "apart"),
        ] {
            for yc in [1.6, 1.5] {
                let tool = drill_to([9.0, yc], 0.4, 10.0 + 0.5 * gap);
                let body = combine(part, &tool, BooleanOp::Subtract);
                let what = format!("{name}, gap {gap:e}, shelf {thick:e}, hole at {yc}");
                opens(
                    &body,
                    front_edge(&body),
                    drilled_block(yc, 0.4) + more,
                    &what,
                );
            }
        }
    }
}

/// The same of a mouth whose walls lean out (a countersink r 0.4 at the mouth, 4 across to 1 up),
/// touching the contact line, with a wall 32 zones past it: run out past the mouth the cut would
/// notch the wall's foot. The wall is the part's own, or the face of a chamfer the same call puts
/// in the corner at its foot. And under a shelf. Against the part rounded first and drilled
/// after with one tool, ending in the air before it reaches either: volume and counts.
#[test]
fn a_leaning_mouth_beside_a_wall_or_under_a_shelf_cuts_only_itself() {
    let gap = 32e-5;
    let above = 4e-5;
    let cone = |z0: f64, top: f64| {
        let r = |z: f64| 0.4 + 4.0 * (z - 10.0);
        let frame = Frame::new(
            Point3::new(9.0, 1.6, z0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let doc = Document::default();
        scx_make::cone(
            &frame,
            [mm(r(z0)), mm(r(top))],
            mm(top - z0),
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body
    };
    let wall = |y: f64| {
        run_along_x(&[
            [0.0, 0.0],
            [20.0, 0.0],
            [20.0, 14.0],
            [y, 14.0],
            [y, 10.0],
            [0.0, 10.0],
        ])
    };
    let shelf = run_along_x(&[
        [0.0, 0.0],
        [20.0, 0.0],
        [20.0, 12.0],
        [1.0, 12.0],
        [1.0, 10.0 + gap],
        [10.0, 10.0 + gap],
        [10.0, 10.0],
        [0.0, 10.0],
    ]);
    for (part, foot, name) in [
        (wall(2.0 + gap), None, "wall"),
        (wall(3.0 + gap), Some(3.0 + gap), "chamfer"),
        (shelf, None, "shelf"),
    ] {
        let asks = |b: &Brep| {
            let mut asks = vec![round(front_edge(b), 2.0)];
            if let Some(y) = foot {
                let on = edges_where(b, |q| (q.y - y).abs() < 1e-9 && (q.z - 10.0).abs() < 1e-9);
                asks.push(ask(
                    on,
                    &Size::Chamfer(Chamfer::Equal(mm(1.0))),
                    Section::Chord,
                ));
            }
            asks
        };
        let tool = cone(9.95, 10.0 + above);
        let after = combine(
            &run(&part, &asks(&part)).done.body,
            &tool,
            BooleanOp::Subtract,
        );
        let body = combine(&part, &tool, BooleanOp::Subtract);
        let got = run(&body, &asks(&body)).done.body;
        let (v, want) = (vol(&got), vol(&after));
        assert!((v - want).abs() < 1e-8, "{name}: {v} for {want}");
        let counts = |b: &Brep| (b.faces().len(), b.edges().len(), b.vertices().len());
        assert_eq!(counts(&got), counts(&after), "{name}");
        full(&got);
    }
}

/// Several cuts kept in one call: two touching on the top, under a shelf, and one touching on the
/// front, each run out at its own mouth.
#[test]
fn several_kept_cuts_open_each_at_its_own_mouth() {
    let gap = 32e-5;
    let holed = drilled_block(1.6, 0.4);
    let plain = 6000.0 - 30.0 * (4.0 - PI);
    let shelf = run_along_x(&[
        [0.0, 0.0],
        [20.0, 0.0],
        [20.0, 12.0],
        [1.0, 12.0],
        [1.0, 10.0 + gap],
        [10.0, 10.0 + gap],
        [10.0, 10.0],
        [0.0, 10.0],
    ]);
    let mut body = shelf;
    for x in [9.0, 13.0] {
        let tool = drill_to([x, 1.6], 0.4, 10.0 + 0.5 * gap);
        body = combine(&body, &tool, BooleanOp::Subtract);
    }
    // the front's: the top's mirrored in the edge's bisector, 5 deep
    let frame = Frame::new(
        Point3::new(21.0, 5.0, 8.4),
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let doc = Document::default();
    let front = cylinder(&frame, mm(0.4), mm(6.0), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    body = combine(&body, &front, BooleanOp::Subtract);
    let over = 30.0 * (10.0 * gap + 19.0 * (2.0 - gap));
    opens(
        &body,
        front_edge(&body),
        plain + 3.0 * (holed - plain) + over,
        "three under a shelf",
    );
}

/// A kept blind cut, whole in the band or touching the contact line, beside a concave round of
/// the same call, whose fill stays, and beside a hole through the block under that fill, whose
/// plug is no blind cut's void to run out.
#[test]
fn a_kept_cut_leaves_a_concave_round_of_its_call_its_fill() {
    let step = run_along_x(&[
        [0.0, 0.0],
        [20.0, 0.0],
        [20.0, 20.0],
        [10.0, 20.0],
        [10.0, 10.0],
        [0.0, 10.0],
    ]);
    let fill = 30.0 * (4.0 - PI);
    let edges = |b: &Brep| {
        let foot = edges_where(b, |q| {
            (q.y - 10.0).abs() < 1e-9 && (q.z - 10.0).abs() < 1e-9
        });
        [front_edge(b), foot].concat()
    };
    let through = cylinder(
        &Frame::new(
            Point3::new(20.0, 9.0, -1.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap(),
        mm(0.4),
        mm(12.0),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    // the fill over the bore, `s` from the wall
    let bored = over_disc(1.0, 0.4, 2.0, |s, w| {
        2.0 * w * (2.0 - (4.0 - (2.0 - s) * (2.0 - s)).sqrt())
    });
    for yc in [1.5, 1.6] {
        let want = drilled_block(yc, 0.4) + 3000.0 + fill;
        let tool = drill_to([9.0, yc], 0.4, 11.0);
        let blind = combine(&step, &tool, BooleanOp::Subtract);
        let what = format!("hole at {yc}, beside a fill");
        opens(&blind, edges(&blind), want, &what);
        let both = combine(&blind, &through, BooleanOp::Subtract);
        let what = format!("hole at {yc}, beside a bore through a fill");
        opens(&both, edges(&both), want - PI * 0.16 * 10.0 - bored, &what);
    }
}

/// A rim rounded over a mouth of several walls, two or three holes that overlap (row `PF676`):
/// the rail leaves the top over one wall and comes back to it from another, and the round is
/// cut at each, to the body drilled after it.
#[test]
fn a_rail_comes_back_from_another_wall_of_the_hole_it_leaves_over() {
    let shaft = cyl(20.0, 0.0, 60.0);
    let hole = |a: f64, rho: f64, r: f64| {
        let o = [rho * fmath::cos(a), rho * fmath::sin(a), 50.0];
        drill(o, Vec3::new(0.0, 0.0, 1.0), r, 30.0)
    };
    for (what, holes) in [
        ("two", vec![hole(0.2, 17.0, 2.0), hole(0.37, 17.0, 2.0)]),
        (
            "far round",
            vec![hole(4.0, 17.0, 2.0), hole(4.17, 17.0, 2.0)],
        ),
        (
            "of two sizes",
            vec![hole(0.2, 17.0, 2.0), hole(0.35, 16.8, 1.5)],
        ),
        (
            "three",
            vec![
                hole(0.2, 17.0, 2.0),
                hole(0.37, 17.0, 2.0),
                hole(0.54, 17.0, 2.0),
            ],
        ),
    ] {
        let cut = |b: &Brep| {
            holes
                .iter()
                .fold(b.clone(), |b, h| combine(&b, h, BooleanOp::Subtract))
        };
        let ask = |b: &Brep| [round(rims(b, 20.0, &[60.0]), 2.0)];
        let want = vol(&cut(&run(&shaft, &ask(&shaft)).done.body));
        let body = cut(&shaft);
        let got = run(&body, &ask(&body)).done.body;
        sound(&got);
        assert!((vol(&got) - want).abs() <= 1e-9 * want, "{what}");
    }
}

/// The R21 round on the x edge at the origin of the cube [0, 20]^3: its section, the square
/// less what lies outside the circle of radius 21 about (y, z) = (21, 21), and its area of
/// faces (the two end sections, the two strips the circle leaves on y = 20 and z = 20, the
/// arc between them, all 20 long). The circle meets y = 20 and z = 20 at `21 - sqrt(440)`.
fn r21_corner() -> (f64, f64) {
    let w = 440.0_f64.sqrt();
    let f = |u: f64| 0.5 * (u * (441.0 - u * u).sqrt() + 441.0 * fmath::asin(u / 21.0));
    let section = f(w) - f(1.0) - (w - 1.0);
    let arc = 21.0 * fmath::acos(2.0 * w / 441.0);
    (
        20.0 * section,
        2.0 * section + 20.0 * (2.0 * (w - 1.0) + arc),
    )
}

/// The cube [0, 20]^3 and its edges at the origin along x, y and z.
fn cube_corner() -> (Brep, [Vec<EdgeId>; 3]) {
    let cube = rect(0.0, 0.0, 20.0, 20.0, 0.0, 20.0);
    let x = edges_where(&cube, |q| q.y.abs() < 1e-9 && q.z.abs() < 1e-9);
    let y = edges_where(&cube, |q| q.x.abs() < 1e-9 && q.z.abs() < 1e-9);
    let z = edges_where(&cube, |q| q.x.abs() < 1e-9 && q.y.abs() < 1e-9);
    (cube, [x, y, z])
}

/// The cube corner's R21 with its y and z edges asked at `rs` as well (row `PF2798`): the
/// volume of the intersection of the three single rounds, `ys` the uprights asked (1 or 2).
/// Each upright's round takes `x < xb(z) = rs - sqrt(rs^2 - (rs - z)^2)` for `z < rs` (the y
/// edge; the z edge alike in `y`) from what the R21 leaves, the strip of `y` from
/// `21 - sqrt(441 - (21 - z)^2)` to 20 at height `z`. For `rs` under `21 - sqrt(220.5)`
/// (about 6.15) the two uprights' rounds meet only where the R21 took everything (`y, z <
/// rs` lies outside its circle), so each takes its own part: the R21's volume less `n`
/// times `int xb(z) (sqrt(441 - (21 - z)^2) - 1) dz` from where the circle meets `y = 20`,
/// `z0 = 21 - sqrt(440)`, to `rs`; with `z = z0 + u^2` the square root's end is smooth.
fn carried(rs: f64, ys: f64) -> f64 {
    assert!(rs < 21.0 - 220.5_f64.sqrt());
    let z0 = 21.0 - 440.0_f64.sqrt();
    let xb = |z: f64| rs - (rs * rs - (rs - z) * (rs - z)).max(0.0).sqrt();
    let strip = |z: f64| (441.0 - (21.0 - z) * (21.0 - z)).max(0.0).sqrt() - 1.0;
    let f = |u: f64| {
        let z = z0 + u * u;
        xb(z) * strip(z) * 2.0 * u
    };
    let (nodes, panels) = (crate::knife_tip_loop::gauss_legendre(24), 64);
    let (a, b) = (0.0, (rs - z0).sqrt());
    let step = (b - a) / f64::from(panels);
    let taken: f64 = (0..panels)
        .map(|k| {
            let mid = a + step * (f64::from(k) + 0.5);
            nodes
                .iter()
                .map(|&(t, w)| 0.5 * step * w * f(mid + 0.5 * step * t))
                .sum::<f64>()
        })
        .sum();
    r21_corner().0 - ys * taken
}

/// Clean under the full check, as well as [`sound`].
fn full(b: &Brep) {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(b, &mut cx, Scope::Full).unwrap();
    assert!(report.list.is_empty(), "{:?}", report.list);
}

/// Rows `PF1271` and `PF2798` (docs/07 §12, the owner's selection-intent ruling): R21 on the
/// x edge is wider than both its faces all across, so it goes first and takes them whole,
/// and with them the y edge (on z = 0) and the z edge (on y = 0), asked at R5 or R3. The pin
/// drops those two (its `dropped`, `[false, true, true]`, the pin's
/// `overflow_goes_first_on_a_cube_corner_matches_the_closed_form`, `wr634_overflow_first.rs`;
/// docs/12 `overflowed-round-drops-an-asked-edge`). They are carried instead: each
/// upright's round alone, intersected with the R21's, to the intersection of the single
/// rounds ([`carried`]), Full-clean, its faces named by its ask. Asked in either order, and
/// with one upright alone. Before PF2798 scx built the R21 alone here and listed both
/// uprights removed.
#[test]
fn a_round_wider_than_its_faces_goes_first_and_the_edges_it_takes_are_carried() {
    let (cube, [x, y, z]) = cube_corner();
    let (v, a) = r21_corner();
    check(&cube, &[round(x.clone(), 21.0)], v, a, 5);
    for rs in [5.0, 3.0] {
        let asks = [
            round(x.clone(), 21.0),
            round(y.clone(), rs),
            round(z.clone(), rs),
        ];
        let got = run(&cube, &asks);
        let out = &got.done.body;
        sound(out);
        full(out);
        close(vol(out), carried(rs, 2.0));
        assert_eq!(out.faces().len(), 7, "rs {rs}");
        for ask in 0..3 {
            assert!(got.made.iter().any(|m| m.ask() == ask), "rs {rs} ask {ask}");
        }
        let again = run(&cube, &asks);
        assert_eq!(
            scx_record::encode(out).unwrap(),
            scx_record::encode(&again.done.body).unwrap()
        );
        // the uprights asked first: the same body, the faces named by their places
        let asks = [
            round(z.clone(), rs),
            round(x.clone(), 21.0),
            round(y.clone(), rs),
        ];
        let got = run(&cube, &asks);
        sound(&got.done.body);
        close(vol(&got.done.body), carried(rs, 2.0));
        assert!(got.made.iter().any(|m| m.ask() == 0 && m.edge() == z[0]));
        assert!(got.made.iter().any(|m| m.ask() == 2 && m.edge() == y[0]));
        // one upright
        let got = run(&cube, &[round(x.clone(), 21.0), round(y.clone(), rs)]);
        full(&got.done.body);
        close(vol(&got.done.body), carried(rs, 1.0));
        assert_eq!(got.done.body.faces().len(), 6, "rs {rs}");
    }
}

/// Row `PF3045`, the two choices for an asked edge a wider round takes away whole on the
/// cube corner of [`a_round_wider_than_its_faces_goes_first_and_the_edges_it_takes_are_carried`]
/// (R21 on x, R5 on the y and z uprights): carried (the default, row `PF2798`) to the
/// intersection of the single rounds, or left out to R21 alone, the pin's body and
/// SolidCraft's expectation (6107.529). Carried, each upright's round still takes its part
/// (54.41 between them), so nothing is said of them; left out, each is named by a warning, taken by
/// the R21 on x. Either way the R21 says that it goes past the far edges (row PF9129).
#[test]
fn edges_a_wider_round_takes_whole_are_carried_or_left_out_and_named() {
    use scx_blend::{BlendOptions, TakenWhole};
    use scx_brep::Entity;
    use scx_brep::op::{NotHonoured, Warning, WarningKind};
    let (cube, [x, y, z]) = cube_corner();
    let asks = [
        round(x.clone(), 21.0),
        round(y.clone(), 5.0),
        round(z.clone(), 5.0),
    ];
    let mut want: Vec<Warning> = [&y, &z]
        .iter()
        .map(|e| Warning {
            entity: Entity::Edge(e[0]),
            kind: WarningKind::PickNotHonoured {
                why: NotHonoured::TakenByRound { by: Some(x[0]) },
            },
        })
        .collect();
    let past = Warning {
        entity: Entity::Edge(x[0]),
        kind: WarningKind::PickNotHonoured {
            why: NotHonoured::EdgeRolledPast,
        },
    };
    want.push(past);
    want.sort();
    for (taken, v, n, named) in [
        (TakenWhole::Carry, carried(5.0, 2.0), 7, vec![past]),
        (TakenWhole::Drop, r21_corner().0, 5, want.clone()),
    ] {
        let opts = BlendOptions {
            taken_whole: taken,
            ..BlendOptions::default()
        };
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let got = scx_blend::blend_with(&cube, &asks, &opts, &mut cx).unwrap();
        let out = &got.done.body;
        sound(out);
        full(out);
        close(vol(out), v);
        assert_eq!(out.faces().len(), n, "{taken:?}");
        assert_eq!(got.done.report.warnings, named, "{taken:?}");
    }
}

/// Row `PF1271`, what is left blended after: the pin's
/// `a_seam_piece_joined_beside_an_overflowing_corner_drops_the_asked_edges`, its notch left
/// out. A boss r4 stands on the cube's top at (12, 12), 3 tall, its top rim asked at r0.3
/// beside the corner's R21 and R5s. The R21 goes first; the boss lies inside its circle (its
/// farthest point, (y, z) = (8, 23), is 13.2 from (21, 21)), so its rim is left whole and
/// rounded in the second pass. The y and z edges, which the pin drops, are carried (row
/// `PF2798`). The volume is the carried corner's ([`carried`]) plus what the boss adds with
/// its round, the same boss rounded on the plain cube less the cube's 8000 (the blends are
/// apart). The boss's root (a concave r0.3, which adds material far from what the uprights
/// take away) in place of the rim: the uprights are carried by taking their regions from the
/// passes' body (ib-review-1's F1 route; an intersection would cut the root's material away).
#[test]
fn what_the_lead_leaves_is_rounded_after_it() {
    let boss = combine(
        &rect(0.0, 0.0, 20.0, 20.0, 0.0, 20.0),
        &{
            let frame = Frame::new(
                Point3::new(12.0, 12.0, 20.0),
                Vec3::new(0.0, 0.0, 1.0),
                Vec3::new(1.0, 0.0, 0.0),
            )
            .unwrap();
            cylinder(
                &frame,
                mm(4.0),
                mm(3.0),
                &mut PlainCx::new().cx(&Document::default()),
            )
            .unwrap()
            .body
        },
        BooleanOp::Union,
    );
    let ring = |z: f64| {
        edges_where(&boss, move |q| {
            (fmath::hypot(q.x - 12.0, q.y - 12.0) - 4.0).abs() < 1e-9 && (q.z - z).abs() < 1e-9
        })
    };
    let x = edges_where(&boss, |q| q.y.abs() < 1e-9 && q.z.abs() < 1e-9);
    let y = edges_where(&boss, |q| q.x.abs() < 1e-9 && q.z.abs() < 1e-9);
    let z = edges_where(&boss, |q| q.x.abs() < 1e-9 && q.y.abs() < 1e-9);
    for (name, ring) in [("rim", ring(23.0)), ("root", ring(20.0))] {
        let alone = run(&boss, &[round(ring.clone(), 0.3)]);
        let boss_adds = vol(&alone.done.body) - 8000.0;
        let asks = [
            round(ring, 0.3),
            round(x.clone(), 21.0),
            round(y.clone(), 5.0),
            round(z.clone(), 5.0),
        ];
        let got = run(&boss, &asks);
        sound(&got.done.body);
        full(&got.done.body);
        close(vol(&got.done.body), carried(5.0, 2.0) + boss_adds);
        for ask in 0..4 {
            assert!(got.made.iter().any(|m| m.ask() == ask), "{name} ask {ask}");
        }
    }
}

/// The plate [0, 10]^2 x [0, 3] with its top front edge (y = 0, z = 3) rounded 3.5 (over the
/// plate's 3, so off its front face) and then the edge that round leaves on the bottom,
/// `3.5 - sqrt(12)` behind the front, rounded 1: the pin's build one round after the other
/// (`blend` twice, its volume at 1e-11).
const PLATE_ONE_AFTER_THE_OTHER: f64 = 267.868_319_281;

/// The plate of [`PLATE_ONE_AFTER_THE_OTHER`] with a boss r1.5, 1 tall, at (5, 7) on its top.
fn plate_boss() -> Brep {
    let frame = Frame::new(
        Point3::new(5.0, 7.0, 3.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let boss = cylinder(
        &frame,
        mm(1.5),
        mm(1.0),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    combine(
        &rect(0.0, 0.0, 10.0, 10.0, 0.0, 3.0),
        &boss,
        BooleanOp::Union,
    )
}

/// Rows `PF2798` and `PF3186` (ruled 12-12, the selection-intent rule): the plate's top
/// front R3.5 goes first (it is wider than the plate is thick) and takes the bottom front r1
/// whole; the bottom keeps a line edge the R3.5 made along it, `3.5 - sqrt(12)` behind it,
/// and the r1 ask goes to that edge: the body one round after the other
/// ([`PLATE_ONE_AFTER_THE_OTHER`]), as the 50 x 50 x 20 block's floor front past its height
/// with the top front (`short_edge_mitre.rs`). The boss's root is asked at r0.3 too (a
/// concave round, ib-review-1's F1), or its rim (convex), each far from the front: the volume
/// adds the boss (`2.25 pi`) and the root's or rim's section `0.09 (1 - pi/4)` swept about the
/// axis at `1.5 -+ 0.3 d` (Pappus). Before PF3186 the r1 was carried as its round alone, the
/// two front rounds' `A ∩ B` (272.263590873 for the plate, 4.395 above this body); main
/// before PF2798 dropped it (281.029729583 with the root).
#[test]
fn a_concave_round_away_from_the_carried_one_keeps_it() {
    let b = plate_boss();
    let top = edges_where(&b, |q| q.y.abs() < 1e-9 && (q.z - 3.0).abs() < 1e-9);
    let bot = edges_where(&b, |q| q.y.abs() < 1e-9 && q.z.abs() < 1e-9);
    let ring = |z: f64| {
        edges_where(&b, move |q| {
            (fmath::hypot(q.x - 5.0, q.y - 7.0) - 1.5).abs() < 1e-9 && (q.z - z).abs() < 1e-9
        })
    };
    let section = 0.09 * (1.0 - 0.25 * PI);
    let base = PLATE_ONE_AFTER_THE_OTHER + 2.25 * PI;
    for (name, edges, v) in [
        (
            "root",
            ring(3.0),
            base + 2.0 * PI * (1.5 + 0.3 * d()) * section,
        ),
        (
            "rim",
            ring(4.0),
            base - 2.0 * PI * (1.5 - 0.3 * d()) * section,
        ),
    ] {
        let asks = [
            round(edges, 0.3),
            round(top.clone(), 3.5),
            round(bot.clone(), 1.0),
        ];
        let got = run(&b, &asks);
        let out = &got.done.body;
        sound(out);
        full(out);
        close(vol(out), v);
        for ask in 0..3 {
            assert!(got.made.iter().any(|m| m.ask() == ask), "{name} ask {ask}");
        }
        let again = run(&b, &asks);
        assert_eq!(
            scx_record::encode(out).unwrap(),
            scx_record::encode(&again.done.body).unwrap(),
            "{name}"
        );
    }
    // the plate alone, both orders: the pin's one after the other
    let plate = rect(0.0, 0.0, 10.0, 10.0, 0.0, 3.0);
    let top = edges_where(&plate, |q| q.y.abs() < 1e-9 && (q.z - 3.0).abs() < 1e-9);
    let bot = edges_where(&plate, |q| q.y.abs() < 1e-9 && q.z.abs() < 1e-9);
    for asks in [
        [round(top.clone(), 3.5), round(bot.clone(), 1.0)],
        [round(bot.clone(), 1.0), round(top.clone(), 3.5)],
    ] {
        let out = run(&plate, &asks).done.body;
        full(&out);
        close(vol(&out), PLATE_ONE_AFTER_THE_OTHER);
    }
}
