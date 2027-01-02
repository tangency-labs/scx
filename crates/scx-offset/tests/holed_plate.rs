// Written for solidcorex. Apache-2.0.
//! The pin's whole offsets of a holed plate and its shells whose offset loops cross
//! (`issue_865_whole_offset_of_holed_plate.rs`, `fork_1b016ca_cavity_floor_under_opening.rs`),
//! each against its closed form:
//!
//! - #865: the 30 x 20 x 6 plate with an r 1.5 hole 1 from its front side, offset whole 1.5
//!   in: the hole's offset crosses the front's; with a second hole clear of everything.
//! - solidcraft#18278: a cylinder with a ring of three blind holes, shelled closed 0.95: the
//!   holes' offsets close round an island on the void's ceiling (r 5), or cover the ceiling's
//!   outer loop so that only the island stands (r 2.15).
//! - solidcore#3329: a round boss off a cylinder's axis, its foot rounded past the cylinder's
//!   moved side, shelled 0.5 open at the boss's top.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{acos, asin, hypot, powi, sin};
use scx_num::frame::Frame;
use scx_num::math::SQRT3;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, OffsetError, OffsetUnsupported, offset_faces, offset_sheet, shell};
use scx_surface::Surface;
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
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

fn class(b: &Brep) -> Class {
    with_cx(|cx| scx_check::check(b, cx, Scope::Import).unwrap().class)
}

fn up(o: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn block(o: [f64; 3], s: [f64; 3]) -> Brep {
    scx_make::block(
        &up(o),
        s.map(mm),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

fn cylinder(o: [f64; 3], r: f64, h: f64) -> Brep {
    scx_make::cylinder(
        &up(o),
        mm(r),
        mm(h),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

fn op(a: &Brep, b: &Brep, o: BooleanOp) -> Brep {
    with_cx(|cx| boolean(a, b, o, cx)).unwrap().body
}

fn edge_at(body: &Brep, q: [f64; 3]) -> EdgeId {
    let q = Point3::new(q[0], q[1], q[2]);
    let (d, e) = body
        .edges()
        .filter_map(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let d = (0..=64)
                    .map(|i| {
                        let t = interval.min()
                            + (interval.max() - interval.min()) * f64::from(i) / 64.0;
                        (curve.point(t) - q).length()
                    })
                    .fold(f64::INFINITY, f64::min);
                Some((d, e.id()))
            }
            EdgeShape::Collapsed => None,
        })
        .min_by(|a, b| a.0.total_cmp(&b.0))
        .unwrap();
    assert!(d < 1e-6, "no edge at {q:?}");
    e
}

fn floor_at(b: &Brep, z: f64) -> FaceId {
    b.faces()
        .find(|f| match f.surface() {
            Surface::Plane(s) => {
                s.frame().z().as_vec().z.abs() > 1.0 - 1e-12
                    && (s.frame().origin().z - z).abs() < 1e-9
            }
            _ => false,
        })
        .map(scx_brep::Face::id)
        .unwrap()
}

fn plate() -> Brep {
    op(
        &block([0.0; 3], [30.0, 20.0, 6.0]),
        &cylinder([15.0, 2.5, -1.0], 1.5, 8.0),
        BooleanOp::Subtract,
    )
}

/// The plate shrunk by 1.5 (27 x 17 x 3) less the hole's offset disc (r 3 about (15, 2.5))
/// where it lies inside the front's offset (y = 1.5).
fn plate_want() -> f64 {
    let t: f64 = 1.5;
    let r = 1.5 + t;
    let d = 2.5 - t;
    let segment = r * r * acos(d / r) - d * (r * r - d * d).sqrt();
    let disc_inside = PI * r * r - segment;
    ((30.0 - 2.0 * t) * (20.0 - 2.0 * t) - disc_inside) * (6.0 - 2.0 * t)
}

fn near(case: &str, got: f64, want: f64, rel: f64) {
    assert!(
        (got - want).abs() <= rel * want.abs(),
        "{case}: {got} vs {want}"
    );
}

/// #865: the whole offset 1.5 in; and (`an_uncut_hole_beside_a_crossing_is_kept_whole`) with
/// an r 1 hole about (15, 12), whose offset crosses no loop, less its offset disc (r 2.5).
#[test]
fn a_holed_plate_offset_whole_is_its_closed_form() {
    let b = plate();
    let done = with_cx(|cx| offset_sheet(&b, mm(-1.5), Join::Extend, cx)).unwrap();
    assert_eq!(class(&done.body), Class::Solid);
    near("one hole", vol(&done.body), plate_want(), 1e-9);
    let b = op(
        &b,
        &cylinder([15.0, 12.0, -1.0], 1.0, 8.0),
        BooleanOp::Subtract,
    );
    let done = with_cx(|cx| offset_sheet(&b, mm(-1.5), Join::Extend, cx)).unwrap();
    assert_eq!(class(&done.body), Class::Solid);
    near(
        "two holes",
        vol(&done.body),
        plate_want() - PI * 2.5 * 2.5 * 3.0,
        1e-9,
    );
}

/// A Ø`2 big` x 10 cylinder with three Ø1 x 4 blind holes in its top on a circle of radius 1.5.
fn ringed(big: f64) -> Brep {
    let mut b = cylinder([0.0; 3], big, 10.0);
    for (x, y) in [
        (1.5, 0.0),
        (-0.75, 1.299_038_105_676_658),
        (-0.75, -1.299_038_105_676_658),
    ] {
        b = op(&b, &cylinder([x, y, 6.0], 0.5, 4.5), BooleanOp::Subtract);
    }
    b
}

/// The holes' offset radius and the distance between two hole centres.
const R: f64 = 1.45;
const D: f64 = 1.5 * SQRT3;

/// solidcraft#18278: shelled closed 0.95 on the Ø10 cylinder, the holes' offsets (r 1.45)
/// overlap but do not reach the middle, and close round an island on the void's ceiling.
/// Closed form: the body less the void, a cylinder r 4.05 from z = 0.95 to 9.05 less the three
/// offset discs (pairwise lenses only) from z = 5.05 up.
#[test]
fn a_ring_of_holes_whose_offsets_close_round_an_island_shells_closed() {
    let b = ringed(5.0);
    let done = with_cx(|cx| shell(&b, &[], mm(-0.95), Join::Extend, cx)).unwrap();
    assert_eq!(class(&done.body), Class::Solid);
    let lens = 2.0 * R * R * acos(D / (2.0 * R)) - 0.5 * D * (4.0 * R * R - D * D).sqrt();
    let discs = 3.0 * PI * R * R - 3.0 * lens;
    let void = PI * 4.05 * 4.05 * 8.1 - discs * 4.0;
    let body = PI * 25.0 * 10.0 - 3.0 * PI * 0.25 * 4.0;
    near("r 5", vol(&done.body), body - void, 1e-9);
}

/// solidcraft#18278 on the Ø4.3 cylinder: the holes' offsets now cover the whole of the
/// ceiling's outer loop (r 1.2), and only the island stands. The offset of every face is the
/// pin's temporary, its loops crossing: it is refused at the loop gate, never returned (nor a
/// defect of its orientation), and the shell is built.
///
/// Closed form: the body less the void, a cylinder r 1.2 from z = 0.95 to 5.05 and, from there
/// to 9.05, the island: the triangle of the three offsets' inner crossings less the segment
/// each offset cuts off it.
#[test]
fn a_ring_of_holes_whose_offsets_cover_the_outer_loop_keeps_the_island() {
    let b = ringed(2.15);
    let e = with_cx(|cx| offset_sheet(&b, mm(-0.95), Join::Extend, cx)).unwrap_err();
    assert!(
        matches!(
            e,
            OffsetError::Unsupported(OffsetUnsupported::TopologyChanges { .. })
        ),
        "{e:?}"
    );
    let done = with_cx(|cx| shell(&b, &[], mm(-0.95), Join::Extend, cx)).unwrap();
    assert_eq!(class(&done.body), Class::Solid);
    let tip = 0.75 - (R * R - 0.25 * D * D).sqrt();
    let side = tip * SQRT3;
    let angle = 2.0 * asin(0.5 * side / R);
    let island = 0.25 * SQRT3 * side * side - 1.5 * R * R * (angle - sin(angle));
    let void = PI * 1.2 * 1.2 * 4.1 + island * 4.0;
    let body = PI * 2.15 * 2.15 * 10.0 - 3.0 * PI * 0.25 * 4.0;
    near("r 2.15", vol(&done.body), body - void, 1e-9);
}

/// Simpson's rule over `[a, b]` in `n` (even) steps.
fn simpson(f: impl Fn(f64) -> f64, a: f64, b: f64, n: u32) -> f64 {
    let h = (b - a) / f64::from(n);
    let mut sum = f(a) + f(b);
    for i in 1..n {
        let weight = if i % 2 == 1 { 4.0 } else { 2.0 };
        sum += weight * f(a + f64::from(i) * h);
    }
    sum * h / 3.0
}

/// solidcore#3329 as reported: a cylinder r 5 (z -10..0) with a round boss r 1.2 at (2.5, 0)
/// on its top (z 0..10), its foot rounded r 1.2, shelled 0.5 in open at the boss's top. The
/// round's offset (tube r 1.7) meets the floor's (z = -0.5) on a circle of r 2.4 about the
/// boss's axis, out to 4.9 from the cylinder's axis, past its moved side (r 4.5): the floor's
/// loops cross, and the side's wall and the round's, tangent to the floor, are cut where they
/// meet. The volumes in rho about the boss's axis, as the pin's test integrates them.
#[test]
fn a_round_past_a_curved_wall_meets_it() {
    let part = op(
        &cylinder([0.0, 0.0, -10.0], 5.0, 10.0),
        &cylinder([2.5, 0.0, 0.0], 1.2, 10.0),
        BooleanOp::Union,
    );
    let foot = edge_at(&part, [2.5 - 1.2, 0.0, 0.0]);
    let ask = BlendAsk {
        edges: vec![foot],
        size: Size::Radius(mm(1.2)),
        section: Section::Circle,
    };
    let rounded = with_cx(|cx| blend(&part, &[ask], cx)).unwrap().done.body;
    let top = floor_at(&rounded, 10.0);
    let done = with_cx(|cx| shell(&rounded, &[top], mm(-0.5), Join::Extend, cx)).unwrap();
    assert_eq!(class(&done.body), Class::Solid);
    // No vertex below the top lies inside the side's wall (the sliver's corners stood on the
    // floor at z = -0.5 out to 4.9 from the axis).
    for v in done.body.vertices() {
        let p = v.point();
        let r = hypot(p.x, p.y);
        assert!(
            p.z >= -1e-6 || r <= 4.5 + 1e-6 || r >= 5.0 - 1e-6,
            "a vertex inside the wall: {p:?}"
        );
    }
    let n = 200_000;
    let ring = simpson(
        |rho| 2.0 * PI * rho * (1.2 - (1.44 - powi(rho - 2.4, 2)).max(0.0).sqrt()),
        1.2,
        2.4,
        n,
    );
    let body = PI * 25.0 * 10.0 + PI * 1.44 * 10.0 + ring;
    let around = |rho: f64| {
        let c = (4.5 * 4.5 - 2.5 * 2.5 - rho * rho) / (2.0 * 2.5 * rho);
        if c >= 1.0 {
            2.0 * PI
        } else {
            2.0 * PI - 2.0 * acos(c)
        }
    };
    let moved_ring = simpson(
        |rho| rho * around(rho) * (1.7 - (2.89 - powi(rho - 2.4, 2)).max(0.0).sqrt()),
        0.7,
        2.4,
        n,
    );
    let cavity = PI * 4.5 * 4.5 * 9.0 + PI * 0.49 * 10.5 + moved_ring;
    near("#3329", vol(&done.body), body - cavity, 1e-8);
}

/// Two holes moved `d`, then cut: the helper of the two tests below.
///
/// Two holes grown until they merge are cut together (the pin's #34986
/// `two_holes_grown_until_they_merge_are_cut_by_their_rings_together`): a 40 x 30 x 8 plate
/// with holes of radius 3 at (15, 15) and (25, 15), their walls moved 3 into the material,
/// is one solid with one through-hole, the union of two discs of radius 6 whose centres are
/// 10 apart: `72 (π - a) + 10 √11` with `cos a = 5 / 6` (each disc less its half of the
/// lens, plus the lens's chord triangles). Moved 1 either way (radius 4 and 2) they stay apart,
/// `8 (1200 - 2 π r^2)`.
fn two_holes_moved(d: f64, want: f64) {
    let plate = || {
        let mut b = block([0.0; 3], [40.0, 30.0, 8.0]);
        for x in [15.0, 25.0] {
            b = op(
                &b,
                &cylinder([x, 15.0, -1.0], 3.0, 10.0),
                BooleanOp::Subtract,
            );
        }
        b
    };
    let walls = |b: &Brep| -> Vec<FaceId> {
        let ids: Vec<FaceId> = b
            .faces()
            .filter(|f| matches!(f.surface(), Surface::Cylinder(_)))
            .map(scx_brep::Face::id)
            .collect();
        assert!(ids.len() >= 2, "the two hole walls: {}", ids.len());
        ids
    };
    let b = plate();
    let asks: Vec<_> = walls(&b).into_iter().map(|f| (f, mm(d))).collect();
    let done = with_cx(|cx| offset_faces(&b, &asks, Join::Extend, cx))
        .unwrap_or_else(|e| panic!("{d}: {e:?}"));
    assert_eq!(class(&done.body), Class::Solid, "{d}");
    near(&format!("two holes moved {d}"), vol(&done.body), want, 1e-9);
}

/// The merging case: the walls moved 3 into the material.
#[test]
fn two_holes_grown_until_they_merge_are_cut_together() {
    let a = acos(5.0 / 6.0);
    let union = 72.0 * (PI - a) + 10.0 * 11.0_f64.sqrt();
    two_holes_moved(-3.0, 8.0 * (1200.0 - union));
}

/// Moved 1 either way the holes stay apart: `8 (1200 - 2 π r^2)`, r 4 and 2.
#[test]
fn two_holes_moved_1_either_way_stay_apart() {
    two_holes_moved(-1.0, 8.0 * (1200.0 - 2.0 * PI * 16.0));
    two_holes_moved(1.0, 8.0 * (1200.0 - 2.0 * PI * 4.0));
}
