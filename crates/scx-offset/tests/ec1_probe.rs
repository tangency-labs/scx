// Written for solidcorex. Apache-2.0.
//! Edge-case probe (row EC1): shapes rebuilt in our own geometry from a list of shapes that
//! produced a wrong or invalid body in another kernel, each run through the scx operation that has
//! it. Each test asserts what scx does today: a volume held to a closed form with the check and
//! the contract passing (`truth`), or a refusal by its name (`refused`). A case scx answers
//! wrongly asserts the right answer and is `#[ignore]`d with its cause; a case that ends in an
//! unnamed `Defect` asserts the defect, with an `#[ignore]`d twin that asserts the right answer.
#![allow(
    clippy::disallowed_methods,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::many_single_char_names,
    clippy::similar_names,
    clippy::too_many_lines,
    clippy::float_cmp
)]

use core::f64::consts::PI;
use scx_brep::op::PlainCx;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Contacts, Scope};
use scx_make::{Span, Turn, extrude};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, shell};
use scx_planar::{Region, Segment};

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn doc() -> Document {
    Document::default()
}

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = doc();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

fn at(o: [f64; 3]) -> Frame {
    frame(o, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0])
}

fn blk(o: [f64; 3], size: [f64; 3]) -> Brep {
    scx_make::block(&at(o), size.map(mm), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

fn cyl_on(f: &Frame, r: f64, h: f64) -> Brep {
    scx_make::cylinder(f, mm(r), mm(h), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

fn cyl(base: [f64; 3], r: f64, h: f64) -> Brep {
    cyl_on(&at(base), r, h)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The check's class and whether the contract holds, as one line.
fn verdict(b: &Brep) -> String {
    with_cx(|cx| {
        let class = scx_check::check(b, cx, Scope::Import).map(|r| r.class);
        let contract = scx_check::contract(b, cx, Contacts::Refused);
        format!("{class:?} contract={}", contract.is_ok())
    })
}

fn valid(b: &Brep) -> bool {
    with_cx(|cx| {
        scx_check::check(b, cx, Scope::Import).is_ok_and(|r| r.class == Class::Solid)
            && scx_check::contract(b, cx, Contacts::Refused).is_ok()
    })
}

fn close(got: f64, want: f64, rel: f64) {
    assert!(
        (got - want).abs() <= rel * want.abs().max(1.0),
        "got {got}, want {want}"
    );
}

fn run(a: &Brep, b: &Brep, op: BooleanOp) -> Result<Brep, String> {
    with_cx(|cx| {
        boolean(a, b, op, cx)
            .map(|d| d.body)
            .map_err(|e| format!("{e:?}"))
    })
}

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn polygon(pts: &[[f64; 2]]) -> Vec<Segment> {
    (0..pts.len())
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
            Segment::line(p(a[0], a[1]), p(b[0], b[1]))
        })
        .collect()
}

fn region(outer: Vec<Segment>, holes: Vec<Vec<Segment>>) -> Region {
    Region::new(outer, holes, doc().resolution()).unwrap()
}

fn prism(outer: Vec<Segment>, z0: f64, z1: f64) -> Brep {
    extrude(
        &region(outer, vec![]),
        &Frame::WORLD,
        Span::new(mm(z0), mm(z1)),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body
}

fn tol() -> f64 {
    doc().resolution().zone().mm()
}

fn summary(r: &Result<Brep, String>) -> String {
    match r {
        Ok(b) => format!("body vol={:.9} {}", vol(b), verdict(b)),
        Err(e) => format!("ERR {}", e.chars().take(160).collect::<String>()),
    }
}

fn truth(r: &Result<Brep, String>, want: f64, rel: f64) {
    let b = r.as_ref().unwrap_or_else(|e| panic!("refused: {e}"));
    assert!(valid(b), "not a valid solid: {}", verdict(b));
    close(vol(b), want, rel);
}

fn refused(r: &Result<Brep, String>, name: &str) {
    match r {
        Err(e) => assert!(e.contains(name), "refused as {e}, want {name}"),
        Ok(b) => panic!("answered: {}", summary(&Ok(b.clone()))),
    }
}

fn is_empty(b: &Brep) -> bool {
    with_cx(|cx| scx_check::check(b, cx, Scope::Import).is_ok_and(|r| r.class == Class::Empty))
}

// ---------------------------------------------------------------------------------------------
// Booleans

fn cone_of(f: &Frame, r0: f64, r1: f64, h: f64) -> Brep {
    scx_make::cone(f, [mm(r0), mm(r1)], mm(h), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

/// A cone frustum (radius 10 to 4, height 10) and a short round tool whose side overlaps the
/// cone's seam line by 1e-5, the default zone: the overlap is within the coincidence, so the
/// walls touch at the tool's foot (PF31's parallel walls) and each operation is exact: the
/// cut leaves the cone, the join adds the tool, the common part is empty.
#[test]
fn cone_seam_touched_by_a_round_tool_within_the_zone() {
    let cone = cone_of(&at([0.0; 3]), 10.0, 4.0, 10.0);
    let v_cone = PI * 10.0 / 3.0 * (100.0 + 40.0 + 16.0);
    close(vol(&cone), v_cone, 1e-12);
    let tool = cyl([5.2 + 2.0 - 1e-5, 0.0, 8.0], 2.0, 2.0);
    let v_tool = PI * 4.0 * 2.0;
    truth(&run(&cone, &tool, BooleanOp::Subtract), v_cone, 1e-9);
    truth(&run(&cone, &tool, BooleanOp::Union), v_cone + v_tool, 1e-9);
    let common = run(&cone, &tool, BooleanOp::Intersect).expect("the common part is answered");
    assert!(is_empty(&common), "common part: {}", verdict(&common));
}

/// The same tool overlapping the seam line by 1e-4, ten times the zone: the cut takes a
/// notch from the cone's wall at the tool's foot, a sliver of the tool's side 1.7e-4 tall
/// over 0.034 of arc. Its volume, at 1e-11, once gave up (`StepControl`) on that side: the
/// strip closing its recorded pcurve onto the edge is noise at the coordinates' size there,
/// which halving cannot resolve (88 `PF99`). Truth: the notch is the cone's wall above
/// `z = 8` within the tool, `∫∫ ((10 - r) / 0.6 - 8) r dr dphi` from the tool's circle
/// `r = c cos phi - sqrt(c^2 cos^2 phi - (c^2 - 4))` (`c = 7.1999`) out to the wall's
/// `r = 5.2`, by mpmath quadrature at 40 digits: 1.510814981749e-10, against the cone's
/// `1560 pi / 3`.
#[test]
fn cone_seam_notched_by_a_round_tool_past_the_zone() {
    let cone = cone_of(&at([0.0; 3]), 10.0, 4.0, 10.0);
    let tool = cyl([5.2 + 2.0 - 1e-4, 0.0, 8.0], 2.0, 2.0);
    let cut = run(&cone, &tool, BooleanOp::Subtract).expect("the cut is answered");
    assert!(valid(&cut), "cut: {}", verdict(&cut));
    let want = PI * 10.0 / 3.0 * 156.0 - 1.510_814_981_749e-10;
    let got = volume(
        &cut,
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .expect("the cut's volume holds 1e-11");
    assert!(got.error <= 1e-11 * want, "stated error {}", got.error);
    assert!(
        (got.value - want).abs() <= got.error,
        "got {} ± {}, want {want}",
        got.value,
        got.error
    );
}

/// A rectangle touching the axis, turned three quarters of a turn: a block joined flush on
/// each flat cap adds exactly its volume.
#[test]
fn turned_body_joins_a_block_flush_on_each_cap() {
    let rect = region(
        polygon(&[[0.0, 0.0], [3.0, 0.0], [3.0, 2.0], [0.0, 2.0]]),
        vec![],
    );
    let turned = scx_make::revolve(
        &rect,
        &Frame::WORLD,
        Turn::Partial {
            from: 0.0,
            to: 1.5 * PI,
        },
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    close(vol(&turned), 13.5 * PI, 1e-12);
    // the start cap lies in z = 0 facing +z, the end cap in x = 0 facing +x
    let on_start = blk([0.0, 0.0, 0.0], [3.0, 2.0, 2.0]);
    truth(
        &run(&turned, &on_start, BooleanOp::Union),
        13.5 * PI + 12.0,
        1e-9,
    );
    let on_end = blk([0.0, 0.0, 0.0], [2.0, 2.0, 3.0]);
    truth(
        &run(&turned, &on_end, BooleanOp::Union),
        13.5 * PI + 12.0,
        1e-9,
    );
}

/// A block whose corner is the single point where it touches a cylinder's rim circle.
#[test]
fn block_touching_a_cylinder_rim_at_one_point() {
    let c = cyl([0.0; 3], 5.0, 10.0);
    let b = blk([5.0, 0.0, 10.0], [3.0, 3.0, 3.0]);
    assert!(is_empty(&run(&c, &b, BooleanOp::Intersect).unwrap()));
    truth(&run(&c, &b, BooleanOp::Subtract), PI * 250.0, 1e-9);
    truth(&run(&c, &b, BooleanOp::Union), PI * 250.0 + 27.0, 1e-9);
}

fn equal_bore_cross(offset: f64) -> Result<Brep, String> {
    let plate = blk([-10.0, -10.0, -10.0], [20.0, 20.0, 20.0]);
    let bore = run(
        &plate,
        &cyl([0.0, 0.0, -11.0], 3.0, 22.0),
        BooleanOp::Subtract,
    )?;
    let f = frame([-11.0, offset, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    run(&bore, &cyl_on(&f, 3.0, 22.0), BooleanOp::Subtract)
}

/// The volume two bores of radius 3 at right angles share, their axes `d` apart: the slice at
/// `y` is a rectangle of sides `2 sqrt(9 - y^2)` and `2 sqrt(9 - (y - d)^2)`, over
/// `y = m - h cos t` between `d - 3` and `3`, by Simpson's rule.
fn crossed_bores(d: f64) -> f64 {
    let (m, h) = (0.5 * d, 3.0 - 0.5 * d);
    let f = |t: f64| {
        let y = m - h * t.cos();
        let p = (9.0 - y * y).max(0.0) * (9.0 - (y - d) * (y - d)).max(0.0);
        4.0 * p.sqrt() * h * t.sin()
    };
    let n = 65536;
    let dt = PI / f64::from(n);
    let inner: f64 = (1..n)
        .map(|k| if k % 2 == 1 { 4.0 } else { 2.0 } * f(dt * f64::from(k)))
        .sum();
    (f(0.0) + f(PI) + inner) * dt / 3.0
}

/// A bore crossed by an equal-radius cylinder whose axis misses the bore's by 1e-5: the Steinmetz
/// solid of the two bores, to within the miss. At the tolerance itself the axes are no longer
/// snapped to meet (the snap must now clear the tolerance by the rounding); the general path
/// stalls at the near-meeting points and the tangent curve pass answers them as nodes.
#[test]
fn equal_bore_crossed_by_a_cylinder_missing_by_a_hair_builds() {
    let want = 8000.0 - 2.0 * PI * 9.0 * 20.0 + 16.0 * 27.0 / 3.0;
    truth(&equal_bore_cross(1e-5), want, 1e-9);
    // At 1e-3 a section piece's angle on a bore swings by half a turn or more and back; its
    // pcurve is fitted on one copy of the angle, and the crossing builds.
    let apart = 8000.0 - 2.0 * PI * 9.0 * 20.0 + crossed_bores(1e-3);
    truth(&equal_bore_cross(1e-3), apart, 1e-9);
    // exactly crossing, and a miss far inside the tolerance, both build
    truth(&equal_bore_cross(0.0), want, 1e-9);
    truth(&equal_bore_cross(1e-7), want, 1e-9);
}

/// Two equal cylinders overlapping by the document's tolerance.
#[test]
fn cylinders_overlapping_by_the_tolerance() {
    let t = tol();
    let a = cyl([0.0; 3], 3.0, 10.0);
    // end to end along the axis
    let stacked = cyl([0.0, 0.0, 10.0 - t], 3.0, 10.0);
    truth(
        &run(&a, &stacked, BooleanOp::Union),
        PI * 9.0 * (20.0 - t),
        1e-9,
    );
    // side by side: at the tolerance the lens is the zone deep, a true crossing (the 12-12
    // depth rule, PF6232; the pin's #23685 and PF46 touched along a line, counting the lens
    // twice): one solid less the lens, as at twice it (the coincident pieces now placed by
    // the face's exact test)
    truth(
        &run(&a, &cyl([6.0 - t, 0.0, 0.0], 3.0, 10.0), BooleanOp::Union),
        (2.0 * PI * 9.0 - lens(3.0, t)) * 10.0,
        1e-9,
    );
    truth(
        &run(
            &a,
            &cyl([6.0 - 2.0 * t, 0.0, 0.0], 3.0, 10.0),
            BooleanOp::Union,
        ),
        (2.0 * PI * 9.0 - lens(3.0, 2.0 * t)) * 10.0,
        1e-9,
    );
}

fn lens(r: f64, w: f64) -> f64 {
    let d = 2.0 * r - w;
    2.0 * r * r * (d / (2.0 * r)).acos() - 0.5 * d * (4.0 * r * r - d * d).sqrt()
}

#[test]
#[ignore = "EC1: unnamed Defect (Classify) joining equal cylinders side by side overlapping by twice the tolerance"]
fn cylinders_side_by_side_overlapping_by_twice_the_tolerance_join() {
    let t = tol();
    let a = cyl([0.0; 3], 3.0, 10.0);
    let b = cyl([6.0 - 2.0 * t, 0.0, 0.0], 3.0, 10.0);
    truth(
        &run(&a, &b, BooleanOp::Union),
        2.0 * PI * 9.0 * 10.0 - lens(3.0, 2.0 * t) * 10.0,
        1e-9,
    );
}

/// A slot tool whose corner edge lies on a cylinder's wall at its rim, and tools that touch the
/// cylinder only along a line or at a point.
#[test]
fn tool_corner_on_a_cylinder_rim() {
    let c = cyl([0.0; 3], 5.0, 10.0);
    let cv = PI * 25.0 * 10.0;
    let seg = 25.0 * (4.0f64 / 5.0).acos() - 12.0;
    let slot = blk([-7.0, 4.0, 8.0], [10.0, 4.0, 4.0]);
    truth(&run(&c, &slot, BooleanOp::Subtract), cv - 2.0 * seg, 1e-9);
    truth(
        &run(
            &c,
            &blk([3.0, 4.0, 10.0], [4.0, 4.0, 4.0]),
            BooleanOp::Subtract,
        ),
        cv,
        1e-9,
    );
    truth(
        &run(
            &c,
            &blk([3.0, 4.0, 8.0], [4.0, 4.0, 4.0]),
            BooleanOp::Subtract,
        ),
        cv,
        1e-9,
    );
}

/// A body of two separate blocks, and a box joined flush onto one of them.
#[test]
fn box_joined_flush_onto_one_of_two_pieces() {
    let a = blk([0.0; 3], [4.0, 4.0, 4.0]);
    let two = run(
        &a,
        &blk([10.0, 0.0, 0.0], [4.0, 4.0, 4.0]),
        BooleanOp::Union,
    );
    truth(&two, 128.0, 1e-12);
    let r = run(
        &two.unwrap(),
        &blk([0.0, 0.0, 4.0], [4.0, 4.0, 2.0]),
        BooleanOp::Union,
    );
    truth(&r, 160.0, 1e-12);
}

/// A pointed cone far from the origin.
#[test]
fn pointed_cone_far_from_the_origin_is_valid() {
    for o in [[0.0; 3], [1e5, 1e5, 1e5], [1e7, -1e7, 1e6]] {
        let c = cone_of(&at(o), 3.0, 0.0, 5.0);
        assert!(valid(&c), "{o:?}");
        close(vol(&c), PI * 15.0, 1e-9);
    }
}

// ---------------------------------------------------------------------------------------------
// Shell, offset

fn shelled(b: &Brep, t: f64) -> Result<Brep, String> {
    with_cx(|cx| {
        shell(b, &[], mm(-t), Join::Extend, cx)
            .map(|d| d.body)
            .map_err(|e| format!("{e:?}"))
    })
}

fn union(a: &Brep, b: &Brep) -> Brep {
    run(a, b, BooleanOp::Union).unwrap()
}

/// A round boss whose side is tangent to the plate's outer edge, shelled closed: the cavity is
/// the plate's core and the boss's.
#[test]
fn closed_shell_of_a_plate_with_a_boss_tangent_to_its_edge() {
    let (a, b, h, r, hb, t) = (20.0, 12.0, 4.0, 3.0, 5.0, 0.8);
    let body = union(&blk([0.0; 3], [a, b, h]), &cyl([r, 6.0, h], r, hb));
    let cavity = (a - 2.0 * t) * (b - 2.0 * t) * (h - 2.0 * t) + PI * (r - t) * (r - t) * hb;
    truth(&shelled(&body, t), vol(&body) - cavity, 1e-9);
}

/// A square pad on a thick plate, closed shell, wall 1: a pad exactly twice the wall wide, and
/// one narrower (turned or not), have no cavity of their own, so the shell is the plate's wall
/// with the pad solid.
#[test]
fn closed_shell_of_a_plate_with_a_pad_as_wide_as_two_walls() {
    let plate = blk([0.0; 3], [30.0, 30.0, 10.0]);
    let core = 28.0 * 28.0 * 8.0;
    let pad = union(&plate, &blk([10.0, 10.0, 10.0], [2.0, 2.0, 4.0]));
    truth(&shelled(&pad, 1.0), 9000.0 + 16.0 - core, 1e-9);
    let pad = union(&plate, &blk([10.0, 10.0, 10.0], [1.5, 1.5, 4.0]));
    truth(&shelled(&pad, 1.0), 9000.0 + 9.0 - core, 1e-9);
    let f = frame(
        [20.0, 20.0, 10.0],
        [0.0, 0.0, 1.0],
        [0.866_025_403_784, 0.5, 0.0],
    );
    let sq = scx_make::block(
        &f,
        [mm(1.5), mm(1.5), mm(4.0)],
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    truth(
        &shelled(&union(&plate, &sq), 1.0),
        9000.0 + 9.0 - core,
        1e-9,
    );
    // a pad wider than two walls has a core of its own
    let pad = union(&plate, &blk([10.0, 10.0, 10.0], [3.0, 3.0, 4.0]));
    truth(&shelled(&pad, 1.0), 9000.0 + 36.0 - core - 4.0, 1e-9);
}

/// A hemispherical dome on a thick plate: a wall as thick as the dome's radius leaves it solid
/// over the plate's cavity (research 80 `PM1-3ac as built`, the pin's #23036); a thinner one, from
/// half the radius on, has one hollow under both, rounded about the rim (D218).
#[test]
fn closed_shell_of_a_plate_with_a_dome_keeps_it_solid_at_its_radius() {
    let plate = blk([-15.0, -15.0, 0.0], [30.0, 30.0, 14.0]);
    let ball = scx_make::sphere(
        &at([0.0, 0.0, 14.0]),
        mm(5.0),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let body = union(&plate, &ball);
    let dome = 2.0 / 3.0 * PI * 125.0;
    truth(
        &shelled(&body, 5.0),
        12_600.0 + dome - 20.0 * 20.0 * 4.0,
        1e-9,
    );
    for w in [4.9, 4.0] {
        let plate = (30.0 - 2.0 * w) * (30.0 - 2.0 * w) * (14.0 - 2.0 * w);
        let ball = PI * (25.0 * w - 2.5 * PI * w * w + 2.0 / 3.0 * w * w * w)
            + 2.0 / 3.0 * PI * (5.0 - w) * (5.0 - w) * (5.0 - w);
        truth(&shelled(&body, w), 12_600.0 + dome - plate - ball, 1e-9);
    }
}

/// A stepped block (low floor z = 3 for x < 10, high floor z = 5 beyond): the high floor moved
/// down, and each floor moved past the other.
#[test]
fn stepped_block_floor_moved_down() {
    let step = prism(
        polygon(&[[0.0, 0.0], [20.0, 0.0], [20.0, 8.0], [0.0, 8.0]]),
        0.0,
        3.0,
    );
    let body = union(&step, &blk([10.0, 0.0, 3.0], [10.0, 8.0, 2.0]));
    close(vol(&body), 640.0, 1e-12);
    let face_at = |o: [f64; 3]| {
        scx_bodyq::pick(
            &body,
            Point3::new(o[0], o[1], o[2]),
            Vec3::new(0.0, 0.0, -1.0),
            scx_brep::EntityKind::Face,
            mm(0.0),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .iter()
        .find_map(|h| match h.entity {
            scx_brep::Entity::Face(f) => Some(f),
            _ => None,
        })
        .unwrap()
    };
    let (low, high) = (face_at([5.0, 4.0, 10.0]), face_at([15.0, 4.0, 10.0]));
    let off = |asks: &[(scx_brep::FaceId, f64)]| {
        let asks: Vec<_> = asks.iter().map(|&(f, d)| (f, mm(d))).collect();
        with_cx(|cx| {
            scx_offset::offset_faces(&body, &asks, Join::Extend, cx)
                .map(|d| d.body)
                .map_err(|e| format!("{e:?}"))
        })
    };
    truth(&off(&[(high, -1.0)]), 560.0, 1e-9);
    truth(&off(&[(high, -4.0)]), 320.0, 1e-9);
    // each floor moved past the other: the step turns over, the volume stays
    truth(&off(&[(low, 3.0), (high, -3.0)]), 640.0, 1e-9);
}

// ---------------------------------------------------------------------------------------------
// Fillet, chamfer

use scx_blend::{BlendAsk, Chamfer, Size, blend};
use scx_brep::{EdgeId, EdgeShape};
use scx_surface::blend::Section;

fn edges_where(b: &Brep, keep: impl Fn([f64; 3]) -> bool) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            [interval.min(), interval.mid(), interval.max()]
                .iter()
                .all(|t| {
                    let p = curve.point(*t);
                    keep([p.x, p.y, p.z])
                })
        })
        .map(scx_brep::Edge::id)
        .collect()
}

fn round(b: &Brep, edges: Vec<EdgeId>, r: f64) -> Result<Brep, String> {
    let asks = [BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }];
    with_cx(|cx| {
        blend(b, &asks, cx)
            .map(|x| x.done.body)
            .map_err(|e| format!("{e:?}"))
    })
}

fn chamfer(b: &Brep, edges: Vec<EdgeId>, d: f64) -> Result<Brep, String> {
    let asks = [BlendAsk {
        edges,
        size: Size::Chamfer(Chamfer::Equal(mm(d))),
        section: Section::Chord,
    }];
    with_cx(|cx| {
        blend(b, &asks, cx)
            .map(|x| x.done.body)
            .map_err(|e| format!("{e:?}"))
    })
}

/// The top rim of a cylinder rounded, its seam turned to seven places: Pappus' volume at each.
#[test]
fn cylinder_rim_round_is_the_same_wherever_the_seam_falls() {
    let (rad, h, r) = (5.0, 4.0, 1.0);
    let area = r * r * (1.0 - PI / 4.0);
    let c = r * (10.0 - 3.0 * PI) / (3.0 * (4.0 - PI));
    let want = PI * rad * rad * h - area * (2.0 * PI * rad - 2.0 * PI * c);
    for turn in [0.0f64, 0.3, 1.0, 2.5, 3.0, 4.0, 6.0] {
        let (s, k) = turn.sin_cos();
        let b = cyl_on(&frame([0.0; 3], [0.0, 0.0, 1.0], [k, s, 0.0]), rad, h);
        let e = edges_where(&b, |p| (p[2] - h).abs() < 1e-9);
        truth(&round(&b, e, r), want, 1e-9);
    }
}

/// A ball of radius 5 cut by the plane z = 2, the rim between sphere and plane rounded (radius
/// 0.5): the section's removed corner is integrated by Green's theorem about the axis.
#[test]
fn ball_cut_by_a_plane_rim_round() {
    let ball = scx_make::sphere(&at([0.0; 3]), mm(5.0), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    let half = run(
        &ball,
        &blk([-8.0, -8.0, -8.0], [16.0, 16.0, 10.0]),
        BooleanOp::Intersect,
    )
    .unwrap();
    let r = 0.5;
    let (rr, hz) = (5.0f64, 2.0f64);
    let cz = hz - r;
    let rc = ((rr - r) * (rr - r) - cz * cz).sqrt();
    let t2 = [rc * rr / (rr - r), cz * rr / (rr - r)];
    let rim = (rr * rr - hz * hz).sqrt();
    let n = 20000;
    let mut pts: Vec<[f64; 2]> = vec![[rc, hz], [rim, hz]];
    let (a2, a1) = (t2[1].atan2(t2[0]), hz.atan2(rim));
    for i in 0..=n {
        let a = a1 + (a2 - a1) * f64::from(i) / f64::from(n);
        pts.push([rr * a.cos(), rr * a.sin()]);
    }
    let (b2, b1) = ((t2[1] - cz).atan2(t2[0] - rc), core::f64::consts::FRAC_PI_2);
    for i in 0..=n {
        let a = b2 + (b1 - b2) * f64::from(i) / f64::from(n);
        pts.push([rc + r * a.cos(), cz + r * a.sin()]);
    }
    let mut g = 0.0;
    for i in 0..pts.len() {
        let (p0, p1) = (pts[i], pts[(i + 1) % pts.len()]);
        g += 0.5 * (p0[0] * p0[0] + p0[0] * p1[0] + p1[0] * p1[0]) / 3.0 * (p1[1] - p0[1]);
    }
    let removed = 2.0 * PI * g.abs();
    let e = edges_where(&half, |p| (p[2] - hz).abs() < 1e-9);
    assert_eq!(e.len(), 1);
    truth(&round(&half, e, r), vol(&half) - removed, 1e-9);
}

/// A sealed box pocket inside a block, its twelve edges rounded: the void becomes the rounded box.
#[test]
fn sealed_pocket_edges_round() {
    let hollow = run(
        &blk([0.0; 3], [20.0; 3]),
        &blk([5.0; 3], [10.0; 3]),
        BooleanOp::Subtract,
    )
    .unwrap();
    close(vol(&hollow), 7000.0, 1e-12);
    let e = edges_where(&hollow, |p| p.iter().all(|c| *c > 4.9 && *c < 15.1));
    assert_eq!(e.len(), 12);
    let r = 1.0;
    let void =
        8.0f64.powi(3) + 2.0 * r * 3.0 * 64.0 + PI * r * r * 3.0 * 8.0 + 4.0 / 3.0 * PI * r.powi(3);
    truth(&round(&hollow, e, r), 8000.0 - void, 1e-9);
}

/// A post whose foot circle touches the disk's rim circle at a point, chamfered at the rim, the
/// foot, or both. The rim alone leaves the top face no width between it and the foot there,
/// and runs into the post's wall: since the pin's `round_into_wall` (#3466, row PF5313) it is cut
/// off by the wall carried down through the top, the chamfer's triangle turned about the disk's
/// axis over the angles outside the post's circle taken off (r = 10 - u^2 midpoints, 800000:
/// 7.3867218398699, to 1e-11 between 400000 and 800000); both make a convex and a concave blend at a
/// vertex of four edges, refused as the pin refuses it (`MIXED_CORNER_OF_FOUR_EDGES`, #10876):
/// the pin's tangent cliff takes only a rim not blended. The foot alone builds since the pin's #33487 (row PF4852): its
/// chamfer runs through the touch, trimmed by the disk's wall continued up. Its added volume is
/// the chamfer's triangle turned about the post's axis over the angles inside the disk's
/// circle (the pinched floor's integral, 400000 midpoints: 2.9146659664; the pin's 22d4cd3e4c
/// adds 2.914665967).
#[test]
fn chamfer_where_a_posts_foot_touches_the_rim() {
    let both = union(&cyl([0.0; 3], 10.0, 3.0), &cyl([6.0, 0.0, 3.0], 4.0, 5.0));
    truth(&Ok(both.clone()), PI * (300.0 + 80.0), 1e-9);
    let rim = edges_where(&both, |p| {
        (p[2] - 3.0).abs() < 1e-9 && ((p[0] * p[0] + p[1] * p[1]).sqrt() - 10.0).abs() < 1e-6
    });
    let foot = edges_where(&both, |p| {
        (p[2] - 3.0).abs() < 1e-9
            && (((p[0] - 6.0).powi(2) + p[1] * p[1]).sqrt() - 4.0).abs() < 1e-6
    });
    assert_eq!((rim.len(), foot.len()), (1, 1));
    let mut all = rim.clone();
    all.extend(foot.iter().copied());
    refused(&chamfer(&both, all, 0.5), "MixedOfFourEdges");
    truth(
        &chamfer(&both, rim, 0.5),
        PI * (300.0 + 80.0) - 7.386_721_839_869_9,
        1e-9,
    );
    truth(
        &chamfer(&both, foot, 0.5),
        PI * (300.0 + 80.0) + 2.914_665_966_392_565,
        1e-9,
    );
}

/// A turned profile whose quarter arc is given as two eighth arcs, then its top rim rounded.
#[test]
fn turned_profile_with_a_split_arc_then_rim_round() {
    let c = p(4.0, 2.0);
    let mid = p(4.0 + 2.0 * (PI / 4.0).sin(), 2.0 - 2.0 * (PI / 4.0).cos());
    let outer = vec![
        Segment::line(p(0.0, 0.0), p(4.0, 0.0)),
        Segment::arc(c, p(4.0, 0.0), mid, Sense::Forward),
        Segment::arc(c, mid, p(6.0, 2.0), Sense::Forward),
        Segment::line(p(6.0, 2.0), p(6.0, 6.0)),
        Segment::line(p(6.0, 6.0), p(0.0, 6.0)),
        Segment::line(p(0.0, 6.0), p(0.0, 0.0)),
    ];
    let reg = Region::new(outer, vec![], doc().resolution()).unwrap();
    let m = scx_make::revolve(
        &reg,
        &Frame::WORLD,
        Turn::Full,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let removed_x = 20.0 - 4.0 * PI - 8.0 / 3.0;
    let v = 2.0 * PI * (108.0 - removed_x);
    truth(&Ok(m.clone()), v, 1e-9);
    // the split arcs turn to one torus face, as the pin's Revolve joins them (#18538):
    // bottom, torus, wall, top
    assert_eq!(m.faces().len(), 4);
    let e = edges_where(&m, |p| (p[1] - 6.0).abs() < 1e-9);
    assert_eq!(e.len(), 1);
    let (r, rad) = (0.5, 6.0);
    let area = r * r * (1.0 - PI / 4.0);
    let c = r * (10.0 - 3.0 * PI) / (3.0 * (4.0 - PI));
    truth(
        &round(&m, e, r),
        v - area * (2.0 * PI * rad - 2.0 * PI * c),
        1e-9,
    );
}

// ---------------------------------------------------------------------------------------------
// Sweep, coil, revolve

use scx_make::{Path, PathFrame, Piece, Screw, Shape, sweep};
use scx_num::vector3d::UnitVec3;

fn p3(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn zaxis() -> UnitVec3 {
    Vec3::new(0.0, 0.0, 1.0).normalized().unwrap()
}

/// A counter-clockwise rounded rectangle in the z = 0 plane, from the middle of its bottom side
/// heading +x; the pieces and the path's length.
fn rounded_path(a: f64, b: f64, rho: f64) -> (Vec<Piece>, f64) {
    let (hx, y1) = (a / 2.0, b);
    let ln = |p: Point3, q: Point3| Piece::Line { from: p, to: q };
    let arc = |c: Point3, s: Point3| Piece::Arc {
        centre: c,
        axis: zaxis(),
        start: s,
        angle: PI / 2.0,
    };
    let pieces = vec![
        ln(p3(0.0, 0.0, 0.0), p3(hx - rho, 0.0, 0.0)),
        arc(p3(hx - rho, rho, 0.0), p3(hx - rho, 0.0, 0.0)),
        ln(p3(hx, rho, 0.0), p3(hx, y1 - rho, 0.0)),
        arc(p3(hx - rho, y1 - rho, 0.0), p3(hx, y1 - rho, 0.0)),
        ln(p3(hx - rho, y1, 0.0), p3(-hx + rho, y1, 0.0)),
        arc(p3(-hx + rho, y1 - rho, 0.0), p3(-hx + rho, y1, 0.0)),
        ln(p3(-hx, y1 - rho, 0.0), p3(-hx, rho, 0.0)),
        arc(p3(-hx + rho, rho, 0.0), p3(-hx, rho, 0.0)),
        ln(p3(-hx + rho, 0.0, 0.0), p3(0.0, 0.0, 0.0)),
    ];
    let len = 2.0 * (a - 2.0 * rho) + 2.0 * (b - 2.0 * rho) + 2.0 * PI * rho;
    (pieces, len)
}

/// The profile plane at the path's start: z along +x, the profile's x along +y (inward).
fn start_plane() -> Frame {
    frame([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0])
}

fn swept(profile: &Region, pieces: &[Piece]) -> Result<Brep, String> {
    let path = Path::new(pieces, doc().resolution()).map_err(|e| format!("{e:?}"))?;
    sweep(
        profile,
        &start_plane(),
        &path,
        &PathFrame::Shaped(Shape::PLAIN),
        &mut PlainCx::new().cx(&doc()),
    )
    .map(|m| m.body)
    .map_err(|e| format!("{e:?}"))
}

fn rect_region(u0: f64, u1: f64, v0: f64, v1: f64) -> Region {
    region(polygon(&[[u0, v0], [u1, v0], [u1, v1], [u0, v1]]), vec![])
}

/// A rectangle swept round a closed rounded-rectangle path (corner radius 1) whose inner edge is
/// clear of the corner centres, or on one to within 1e-7 either side (it turns in place there,
/// PF19-a1; 1e-7 is under the resolution). Pappus: A (L - 2 pi c).
#[test]
fn closed_rounded_path_with_profile_edge_at_a_corner_centre() {
    let (pieces, len) = rounded_path(10.0, 6.0, 1.0);
    let want = |u1: f64| (u1 - 0.3) * (len - 2.0 * PI * 0.5 * (0.3 + u1));
    for u1 in [0.8, 1.0 - 1e-7, 1.0, 1.0 + 1e-7] {
        truth(
            &swept(&rect_region(0.3, u1, -0.5, 0.5), &pieces),
            want(u1),
            1e-9,
        );
    }
}

/// A square profile with a round hole, centred on a closed path: V = (area - hole) * length.
#[test]
fn profile_with_a_hole_swept_round_a_closed_path() {
    let (pieces, len) = rounded_path(16.0, 12.0, 3.0);
    let outer = polygon(&[[-1.0, -1.0], [1.0, -1.0], [1.0, 1.0], [-1.0, 1.0]]);
    let hole = vec![Segment::circle(p(0.0, 0.0), 0.4, Sense::Forward)];
    let reg = Region::new(outer, vec![hole], doc().resolution()).unwrap();
    truth(&swept(&reg, &pieces), (4.0 - PI * 0.16) * len, 1e-9);
}

/// A screw of a rectangle beside the axis (Pappus: turns * 2 pi * centroid radius * area), and a
/// profile that crosses the axis.
#[test]
fn screw_of_a_profile_beside_and_across_the_axis() {
    let motion = Screw {
        pitch: 2.0,
        turns: 3.0,
        law: vec![],
    };
    let beside = region(
        polygon(&[[2.0, 0.0], [3.0, 0.0], [3.0, 1.0], [2.0, 1.0]]),
        vec![],
    );
    let m = scx_make::screw(
        &beside,
        &Frame::WORLD,
        scx_make::ScrewAxis::of(&Frame::WORLD),
        &motion,
        &mut PlainCx::new().cx(&doc()),
    )
    .map(|m| m.body)
    .map_err(|e| format!("{e:?}"));
    truth(&m, 15.0 * PI, 1e-9);
    let across = region(
        polygon(&[[-1.0, 0.0], [1.0, 0.0], [1.0, 1.0], [-1.0, 1.0]]),
        vec![],
    );
    let m = scx_make::screw(
        &across,
        &Frame::WORLD,
        scx_make::ScrewAxis::of(&Frame::WORLD),
        &motion,
        &mut PlainCx::new().cx(&doc()),
    )
    .map(|m| m.body)
    .map_err(|e| format!("{e:?}"));
    refused(&m, "Axis");
}

/// A round wire coiled six turns (pitch 1.5, radius 3, wire radius 0.5) ending tangent to a
/// shaft's end face, or centred on it, then cut from the shaft: the wire builds (Pappus). The
/// tangent wire touches both end faces at a point, built as the pin builds a curved NURBS edge's
/// touch (80 `BO41` as built): the wire lies wholly inside, so what is left is the shaft less
/// the wire. The centred one cuts through the top face. What is left of
/// the shaft is then the shaft less the wire less the wire's part above the face: at turn angle
/// `a` before the end, the wire's section stands `c = 1.5 a / 2pi` below the face, and the part
/// of it above has centroid radius 3, so by Pappus that part is
/// `3 (2pi / 1.5) int_0^0.5 A(c) dc = 4pi (2/3) 0.5^3 = pi/3`, with `A(c)` the circle's segment
/// beyond `c`. The body is the shaft's three faces with the wire's three (its tube, the start cap,
/// what is left of the end cap). Its edges are the shaft's three, the wire's rail and start cap
/// circle, and three where the end meets the face: the end cap's lower half circle, the cap's
/// trace on the face (a radial segment), and the tube's trace on it.
#[test]
fn coiled_wire_cut_from_a_shaft_end_starting_at_minus_9_5() {
    coiled_wire_cut_from_a_shaft_end(-9.5);
}

#[test]
fn coiled_wire_cut_from_a_shaft_end_starting_at_minus_9() {
    coiled_wire_cut_from_a_shaft_end(-9.0);
}

/// The test above for the wire circle's start `yc0` (a test each since TB7, one test for both
/// before).
fn coiled_wire_cut_from_a_shaft_end(yc0: f64) {
    let shaft = cyl([0.0, 0.0, -10.0], 4.0, 10.0);
    let f = frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    let want = 6.0 * 2.0 * PI * 3.0 * PI * 0.25;
    {
        let reg = Region::new(
            vec![Segment::circle(p(3.0, yc0), 0.5, Sense::Forward)],
            vec![],
            doc().resolution(),
        )
        .unwrap();
        let motion = Screw {
            pitch: 1.5,
            turns: 6.0,
            law: vec![],
        };
        let tube = scx_make::screw(
            &reg,
            &f,
            scx_make::ScrewAxis::of(&f),
            &motion,
            &mut PlainCx::new().cx(&doc()),
        )
        .unwrap()
        .body;
        truth(&Ok(tube.clone()), want, 1e-9);
        let cut = run(&shaft, &tube, BooleanOp::Subtract);
        if yc0 == -9.5 {
            truth(&cut, 160.0 * PI - want, 1e-9);
        } else {
            truth(&cut, 160.0 * PI - want + PI / 3.0, 1e-9);
            let b = cut.as_ref().unwrap_or_else(|e| panic!("refused: {e}"));
            assert_eq!((b.faces().count(), b.edges().count()), (6, 8));
        }
    }
}

/// A plate turned a whole turn about an axis normal to its own plane: the annulus it fills.
#[test]
fn plate_turned_a_whole_turn_in_its_own_plane() {
    use scx_make::{Motion, sweep_solid};
    let plate = blk([3.0, -1.0, 0.0], [2.0, 2.0, 1.5]);
    let r = with_cx(|cx| {
        sweep_solid(
            &plate,
            &Motion::Turn {
                origin: Point3::ORIGIN,
                axis: Vec3::new(0.0, 0.0, 1.0),
                angle: 2.0 * PI,
            },
            cx,
        )
        .map(|s| s.body)
        .map_err(|e| format!("{e:?}"))
    });
    truth(&r, PI * (26.0 - 9.0) * 1.5, 1e-9);
}

// ---------------------------------------------------------------------------------------------
// Queries, extrusions

/// A loft through circles of radius 3, 5, 3 (a quadratic skin, widest exactly 5 at the middle
/// section): the certified box is the same along x and y and holds the bulge within 1e-4.
#[test]
fn loft_box_holds_the_bulge_along_the_seam() {
    use scx_make::loft::{Loft, LoftRules, Section as LSection, loft};
    let secs: Vec<LSection> = [(0.0, 3.0), (5.0, 5.0), (10.0, 3.0)]
        .iter()
        .map(|&(z, r)| {
            LSection::new(
                at([0.0, 0.0, z]),
                vec![Segment::circle(p(0.0, 0.0), r, Sense::Forward)],
            )
        })
        .collect();
    let b = loft(
        &secs,
        &Loft::new(LoftRules::as_saved()),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    assert!(valid(&b));
    let bx = with_cx(|cx| scx_bodyq::tight_body_box(&b, cx)).unwrap();
    for (lo, hi) in [(bx.min().x, bx.max().x), (bx.min().y, bx.max().y)] {
        assert!((-5.0 - 1e-4..=-5.0).contains(&lo), "{lo}");
        assert!((5.0..=5.0 + 1e-4).contains(&hi), "{hi}");
    }
    assert!(
        bx.min().z <= 0.0 && bx.min().z > -1e-4 && bx.max().z >= 10.0 && bx.max().z < 10.0 + 1e-4
    );
}

fn depths(b: &Brep, o: Point3, d: Vec3) -> Vec<f64> {
    scx_bodyq::pick(
        b,
        o,
        d,
        scx_brep::EntityKind::Face,
        mm(0.0),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .iter()
    .map(|h| h.depth)
    .collect()
}

/// Rays at a sphere of radius 5: a clear shallow chord gives both crossings; a ray within the
/// coincidence zone of tangent gives one touch at its closest point.
#[test]
fn rays_tangent_and_shallow_to_a_sphere() {
    let ball = scx_make::sphere(&at([0.0; 3]), mm(5.0), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    let d = Vec3::new(1.0, 0.0, 0.0);
    let two = depths(&ball, p3(-10.0, 5.0 - 1e-3, 0.0), d);
    let half = (25.0f64 - (5.0 - 1e-3) * (5.0 - 1e-3)).sqrt();
    assert_eq!(two.len(), 2);
    assert!(
        (two[0] - (10.0 - half)).abs() < 1e-9 && (two[1] - (10.0 + half)).abs() < 1e-9,
        "{two:?}"
    );
    for y0 in [5.0, 5.0 - 1e-9, 5.0 - 1e-6, 5.0 + 1e-9] {
        let one = depths(&ball, p3(-10.0, y0, 0.0), d);
        assert_eq!(one.len(), 1, "{y0}: {one:?}");
        assert!((one[0] - 10.0).abs() < 1e-9, "{y0}: {one:?}");
    }
}

/// A ray nearly along a tall cylinder's axis, entering the base and leaving through the wall at
/// the seam.
#[test]
fn near_axial_ray_through_a_cylinder_seam() {
    let tall = cyl([0.0; 3], 5.0, 200.0);
    let d = depths(&tall, p3(4.9, 0.0, -1.0), Vec3::new(0.001, 0.0, 1.0));
    assert_eq!(d.len(), 2);
    let k = (1.0f64 + 1e-6).sqrt();
    assert!(
        (d[0] - k).abs() < 1e-9 && (d[1] - 100.0 * k).abs() < 1e-9,
        "{d:?}"
    );
}

/// A very short arc (a lens of radius 100 over a chord of 1) extruded, and an arc a hair short of
/// a whole turn.
#[test]
fn short_arc_extruded_and_arc_short_of_a_turn() {
    let (r, th) = (100.0f64, 0.01f64);
    let (pa, pb) = (
        p(r * (-th / 2.0).cos(), r * (-th / 2.0).sin()),
        p(r * (th / 2.0).cos(), r * (th / 2.0).sin()),
    );
    let segs = vec![
        Segment::arc(p(0.0, 0.0), pa, pb, Sense::Forward),
        Segment::line(pb, pa),
    ];
    let reg = Region::new(segs, vec![], doc().resolution()).unwrap();
    let m = extrude(
        &reg,
        &Frame::WORLD,
        Span::new(mm(0.0), mm(5.0)),
        &mut PlainCx::new().cx(&doc()),
    )
    .map(|m| m.body)
    .map_err(|e| format!("{e:?}"));
    truth(&m, r * r * (th - th.sin()) / 2.0 * 5.0, 1e-6);
    let eps = 1e-7f64;
    let (a, b) = (
        p(3.0, 0.0),
        p(3.0 * (2.0 * PI - eps).cos(), 3.0 * (2.0 * PI - eps).sin()),
    );
    let near = vec![
        Segment::arc(p(0.0, 0.0), a, b, Sense::Forward),
        Segment::line(b, a),
    ];
    let e = Region::new(near, vec![], doc().resolution()).unwrap_err();
    assert!(format!("{e:?}").contains("Short"), "{e:?}");
}
