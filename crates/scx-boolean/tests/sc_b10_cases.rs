// Written for solidcorex. Apache-2.0.
//! SolidCraft's kernel boolean tests (`crates/kernel-solidcore/src/tests.rs`, PF3018 batch
//! B10), restated as the scx booleans they call. Each is judged against a closed form (a
//! volume, an exact count, a point's side), never a recorded output, and the full check where
//! SolidCraft read `validity()`. A test that also asked SolidCraft's own edge grouping
//! (`whole_edge`, `running_on_vertices`: one edge to the user) keeps only its kernel half
//! here: that grouping is the app's.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;

use scx_bodyq::{PointClass, classify_point, tangent_face_chain_ordered};
use scx_boolean::{Tool, split, split_faces};
use scx_brep::{Brep, EdgeShape, Entity, FaceId, RegionId};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Segment, Sense};
use scx_surface::{Plane, Surface};

use crate::sc::b10::{
    box_solid, circle, cut, cylinder, extrude_in, extrude_xy, frame, intersect, moved, p2, p3,
    polygon, rel, shells, sound, sphere, union, vol, with_cx,
};

/// `f` over `[a, b]` by Simpson's rule on `n` panels (`n` even).
fn simpson(f: impl Fn(f64) -> f64, a: f64, b: f64, n: u32) -> f64 {
    let h = (b - a) / f64::from(n);
    let mut s = f(a) + f(b);
    for i in 1..n {
        s += f(a + h * f64::from(i)) * if i % 2 == 1 { 4.0 } else { 2.0 };
    }
    s * h / 3.0
}

/// The area of the disc of radius `r` about the origin within the strip `|x| <= w`.
fn disc_in_strip(r: f64, w: f64) -> f64 {
    if r <= w {
        PI * r * r
    } else {
        2.0 * (w * (r * r - w * w).sqrt() + r * r * fmath::asin(w / r))
    }
}

/// Whether `p` is outside `b` (not in a solid region, not on it).
fn outside(b: &Brep, p: [f64; 3]) -> bool {
    let c = classify_point(b, p3(p), &mut Budget::unlimited(), &Stop::new()).unwrap();
    matches!(c, PointClass::In(r) if r == RegionId::OUTSIDE)
}

/// Whether `b` has a vertex within `1e-6` of `p`.
fn has_vertex(b: &Brep, p: [f64; 3]) -> bool {
    b.vertices().any(|v| (v.point() - p3(p)).length() < 1e-6)
}

/// SolidCraft's `boolean_of_a_body_in_pieces`: a body in two pieces cut by one cylinder
/// through both; booleans go a piece at a time, so it stays two shells, sound, and loses the
/// cylinder's two runs of 10 through the boxes.
#[test]
fn boolean_of_a_body_in_pieces() {
    let a = box_solid([0.0; 3], [10.0; 3]);
    let b = box_solid([20.0, 0.0, 0.0], [30.0, 10.0, 10.0]);
    let two = union(&a, &b);
    assert_eq!(shells(&two), 2);
    let tool = cylinder([-5.0, 5.0, 5.0], [1.0, 0.0, 0.0], 2.0, 40.0);
    let c = cut(&two, &tool);
    assert_eq!(shells(&c), 2);
    sound("two pieces cut", &c);
    let want = 2000.0 - 2.0 * PI * 4.0 * 10.0;
    assert!(rel(vol(&c), want) < 1e-8, "{} vs {want}", vol(&c));
}

/// SolidCraft's `booleans_found_by_the_survey`: a box wholly inside a ball cut out of it (a
/// void, the ball keeping an inner shell), a ball clipping a box's corner, and a cylinder and a
/// box sharing an end plane with the box's side near-tangent to the cylinder. The second is
/// held to SolidCraft's bounds and inclusion-exclusion; the first and third to closed forms
/// (the third's overlap the rectangle-disc area integrated along the axis).
#[test]
fn booleans_found_by_the_survey() {
    let r = 8.869;
    let sp = sphere([-2.894, 7.008, 8.081], r);
    let slab = box_solid([-5.0, 0.0, 5.0], [-2.5, 5.0, 6.5]);
    let c = cut(&sp, &slab);
    let want = 4.0 / 3.0 * PI * r * r * r - 18.75;
    assert!(rel(vol(&c), want) < 1e-8, "{} vs {want}", vol(&c));
    assert_eq!(shells(&c), 2, "the ball keeps an inner shell");
    sound("void", &c);

    let sp = sphere([-8.226, 9.539, -1.251], 11.8435);
    let bx = box_solid([0.0, -5.0, -5.0], [15.0, 7.0, 4.0]);
    let c = cut(&bx, &sp);
    let v = vol(&c);
    assert!(v > 1400.0 && v < 1620.0, "{v}");
    let i = intersect(&bx, &sp);
    assert!(
        rel(v + vol(&i), 1620.0) < 1e-8,
        "cut {v} + common {}",
        vol(&i)
    );
    sound("corner clipped", &c);

    let cy = cylinder([-5.0, 0.0, 0.0], [1.0, 0.0, 0.0], 8.0, 20.0);
    let bx = box_solid([0.0, -5.0, -5.0], [15.0, 7.0, 4.0]);
    let u = union(&cy, &bx);
    // The box's section y in [-5, 7], z in [-5, 4] within the disc of radius 8, over 15 of x;
    // the chord is cut by z = 4 for |y| < sqrt 48 and by z = -5 for |y| < sqrt 39.
    let chord = |y: f64| {
        let h = (64.0 - y * y).max(0.0).sqrt();
        h.min(4.0) + h.min(5.0)
    };
    let (k5, k4) = (39f64.sqrt(), 48f64.sqrt());
    let cuts = [-5.0, k5, k4, 7.0];
    let area: f64 = cuts
        .windows(2)
        .map(|w| simpson(chord, w[0], w[1], 20_000))
        .sum();
    let want = PI * 64.0 * 20.0 + 1620.0 - 15.0 * area;
    let vu = vol(&u);
    assert!(rel(vu, want) < 1e-7, "{vu} vs {want}");
    sound("near-tangent side", &u);
}

/// SolidCraft's `coplanar_curved_booleans`: a box and a cylinder standing on one plane, the
/// cylinder's axis on the box's side; then a cylinder through the middle of a box, its caps
/// flush with the box's top or bottom or past them.
#[test]
fn coplanar_curved_booleans() {
    let a = box_solid([0.0; 3], [40.0, 40.0, 20.0]);
    let c = cylinder([40.0, 20.0, 0.0], [0.0, 0.0, 1.0], 12.0, 40.0);
    let half = PI * 144.0 / 2.0;
    let u = union(&a, &c);
    assert!(
        rel(vol(&u), 32000.0 + half * 40.0 + half * 20.0) < 1e-8,
        "{}",
        vol(&u)
    );
    sound("union", &u);
    let k = cut(&a, &c);
    assert!(rel(vol(&k), 32000.0 - half * 20.0) < 1e-8, "{}", vol(&k));
    let i = intersect(&a, &c);
    assert!(rel(vol(&i), half * 20.0) < 1e-8, "{}", vol(&i));
    let b = box_solid([0.0; 3], [40.0, 30.0, 20.0]);
    let disc = PI * 25.0;
    for (z0, z1, inside, outside) in [
        (0.0, 20.0, 20.0, 0.0),
        (-5.0, 20.0, 20.0, 5.0),
        (0.0, 25.0, 20.0, 5.0),
        (-5.0, 25.0, 20.0, 10.0),
        (5.0, 20.0, 15.0, 0.0),
        (5.0, 25.0, 15.0, 5.0),
    ] {
        let c = cylinder([20.0, 15.0, z0], [0.0, 0.0, 1.0], 5.0, z1 - z0);
        let k = vol(&cut(&b, &c));
        assert!(
            rel(k, 24000.0 - disc * inside) < 1e-8,
            "cut z {z0}..{z1}: {k}"
        );
        let u = vol(&union(&b, &c));
        assert!(
            rel(u, 24000.0 + disc * outside) < 1e-8,
            "union z {z0}..{z1}: {u}"
        );
    }
}

/// SolidCraft's `cylinder_cut_into_nearly_axial_extruded_wall_passes_decoded_check` (#27978): a
/// blind cylinder cut into an extruded wall tilted about `2.7e-7` from its axis meets the
/// wall's plane in a very eccentric ellipse. The cut is sound under the full check (the
/// decoded check's place) and its volume is the slab's less the cylinder's segment beyond
/// the plane `x = 4`, `3.99` from its axis, through the slab's depth.
#[test]
fn cylinder_cut_into_nearly_axial_extruded_wall_is_sound() {
    let p0 = [4.000_000_344_917_806, -15.0];
    let (p1, p2_, p3_) = ([4.0, -16.282_48], [10.0, -16.282_48], [10.0, -15.0]);
    let slab = extrude_xy(polygon(&[p0, p1, p2_, p3_]), Vec::new(), -200.0, 200.0);
    let cyl = cylinder([0.01, -26.0, 174.99], [0.0, 1.0, 0.0], 4.5, 15.0);
    let body = cut(&slab, &cyl);
    sound("nearly axial wall", &body);
    let dy = 16.282_48 - 15.0;
    let slab_vol = 400.0 * dy * (6.0 - 0.5 * (p0[0] - p1[0]));
    let (r, d) = (4.5f64, 3.99f64);
    let seg = r * r * fmath::acos(d / r) - d * (r * r - d * d).sqrt();
    let want = slab_vol - seg * dy;
    let v = vol(&body);
    assert!((v - want).abs() < 1e-6, "volume {v} vs {want}");
}

/// SolidCraft's `drain_pads_flush_under_a_floor_with_a_hole`: a floor 100 x 80 whose top slopes
/// 1 degree, with a hole of radius 10 through it at (50, 40); a ring whose bore is the hole's
/// wall joined flush under it, the same ring 2 into the floor, a disc across the hole, and a
/// boss ring standing on the slope. The floor's volume is its mean height (at x = 50) times its
/// area; each pad adds its own part outside the floor.
#[test]
fn drain_pads_flush_under_a_floor_with_a_hole() {
    let t = fmath::tan(1f64.to_radians());
    // The slab's side profile in x and z, swept along y from 0 to 80.
    let side = frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    let slab = extrude_in(
        &side,
        polygon(&[
            [0.0, 0.0],
            [100.0, 0.0],
            [100.0, 10.0 + 100.0 * t],
            [0.0, 10.0],
        ]),
        Vec::new(),
        -80.0,
        0.0,
    );
    let hole = cylinder([50.0, 40.0, -5.0], [0.0, 0.0, 1.0], 10.0, 30.0);
    let floor = cut(&slab, &hole);
    let v_floor = (10.0 + t * 50.0) * (8000.0 - PI * 100.0);
    assert!(
        rel(vol(&floor), v_floor) < 1e-8,
        "{} vs {v_floor}",
        vol(&floor)
    );
    let ring = |z0: f64, z1: f64| {
        let holes = vec![vec![Segment::circle(p2(50.0, 40.0), 10.0, Sense::Reversed)]];
        extrude_xy(circle([50.0, 40.0], 20.0), holes, z0, z1)
    };
    let v_ring = PI * (400.0 - 100.0) * 5.0;
    for (z0, z1) in [(-5.0, 0.0), (-5.0, 2.0)] {
        let u = union(&floor, &ring(z0, z1));
        let v = vol(&u);
        assert!(
            rel(v, v_floor + v_ring) < 1e-8,
            "ring {z0}..{z1}: {v} vs {}",
            v_floor + v_ring
        );
        sound(&format!("ring {z0}..{z1}"), &u);
    }
    let disc = cylinder([50.0, 40.0, -5.0], [0.0, 0.0, 1.0], 20.0, 5.0);
    let u = union(&floor, &disc);
    let want = v_floor + PI * 400.0 * 5.0;
    assert!(
        rel(vol(&u), want) < 1e-8,
        "disc across the hole: {} vs {want}",
        vol(&u)
    );
    sound("disc", &u);
    let foot = 10.0 + t * 30.0 - 0.2;
    let u = union(&floor, &ring(foot, 14.0));
    let want = v_floor + PI * 300.0 * (14.0 - (10.0 + t * 50.0));
    assert!(
        rel(vol(&u), want) < 1e-8,
        "boss ring on the slope: {} vs {want}",
        vol(&u)
    );
    sound("boss ring", &u);
}

/// SolidCraft's `moving_a_body_with_an_intersection_curve_edge_ends`: a cylinder cut by a block
/// turned 0.4 about x through (0, 0, 20) keeps the ellipse where the turned plane meets it as
/// an edge; moving that body (once a hang in SolidCraft) keeps its volume. The plane passes
/// through the axis at z = 20, so what is left is the cylinder's lower 20: `500 pi`.
#[test]
fn moving_a_body_with_an_intersection_curve_edge_ends() {
    let cyl = cylinder([0.0; 3], [0.0, 0.0, 1.0], 5.0, 40.0);
    let block = box_solid([-20.0, -20.0, 20.0], [20.0, 20.0, 60.0]);
    let turn =
        Affine::rotation(Point3::new(0.0, 0.0, 20.0), Vec3::new(1.0, 0.0, 0.0), 0.4).unwrap();
    let block = moved(&block, &turn);
    let c = cut(&cyl, &block);
    assert!(
        c.edges().any(|e| matches!(
            e.shape(),
            EdgeShape::Curve { curve, .. } if !matches!(curve, Curve::Line(_) | Curve::Circle(_))
        )),
        "the ellipse is an edge"
    );
    let shift = Vec3::new(0.6911, -0.3337, -0.6127) * 2.334;
    let m = moved(&c, &Affine::translation(shift));
    let (v0, v1) = (vol(&c), vol(&m));
    assert!(rel(v0, 500.0 * PI) < 1e-8, "{v0}");
    assert!(rel(v1, v0) < 1e-9, "{v0} vs {v1}");
    sound("moved", &m);
}

/// The bracket of SolidCraft's `overlapping_holes_and_mirror_joins`: a 30 x 40 x 10 box with
/// its two upright edges at x = 30 rounded to 5 (SolidCraft's fillet of a straight edge,
/// here the extrusion of the rounded outline).
fn bracket() -> Brep {
    let f = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let outline = vec![
        Segment::line(p2(0.0, 0.0), p2(25.0, 0.0)),
        Segment::arc(p2(25.0, 5.0), p2(25.0, 0.0), p2(30.0, 5.0), Sense::Forward),
        Segment::line(p2(30.0, 5.0), p2(30.0, 35.0)),
        Segment::arc(
            p2(25.0, 35.0),
            p2(30.0, 35.0),
            p2(25.0, 40.0),
            Sense::Forward,
        ),
        Segment::line(p2(25.0, 40.0), p2(0.0, 40.0)),
        Segment::line(p2(0.0, 40.0), p2(0.0, 0.0)),
    ];
    extrude_in(&f, outline, Vec::new(), 0.0, 10.0)
}

/// SolidCraft's `overlapping_holes_and_mirror_joins`: overlapping through holes in a plate
/// (their union's area two discs less their lens), a rounded bracket joined with its mirror
/// image across the face they share (one body of the outline's 8 walls and 2 caps), and two
/// equal cylinders on one axis overlapping (one longer cylinder: 3 faces).
#[test]
fn overlapping_holes_and_mirror_joins() {
    let plate = box_solid([-50.0, -50.0, 0.0], [50.0, 50.0, 5.0]);
    let hole = |x: f64, y: f64| extrude_xy(circle([x, y], 5.0), Vec::new(), -1.0, 6.0);
    let mut cur = plate;
    for (x, y) in [(30.0, 0.0), (25.0, 0.0)] {
        cur = cut(&cur, &hole(x, y));
    }
    let lens = 50.0 * PI / 3.0 - 25.0 * 3f64.sqrt() / 2.0;
    let want = 50000.0 - (50.0 * PI - lens) * 5.0;
    assert!(rel(vol(&cur), want) < 1e-8, "{} vs {want}", vol(&cur));
    sound("holes", &cur);

    let half = bracket();
    let other = moved(
        &half,
        &Affine::reflection(Point3::new(0.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0)).unwrap(),
    );
    let both = union(&half, &other);
    let v = 10.0 * (1200.0 - 2.0 * (25.0 - 25.0 * PI / 4.0));
    assert!(rel(vol(&half), v) < 1e-9, "{}", vol(&half));
    assert!(
        rel(vol(&both), 2.0 * v) < 1e-9,
        "{} vs {}",
        vol(&both),
        2.0 * v
    );
    sound("mirror join", &both);
    assert_eq!(shells(&both), 1);
    assert_eq!(
        both.faces().count(),
        10,
        "the shared face gone, the faces either side merged"
    );

    let c1 = cylinder([0.0; 3], [0.0, 0.0, 1.0], 10.0, 30.0);
    let c2 = cylinder([0.0, 0.0, 20.0], [0.0, 0.0, 1.0], 10.0, 30.0);
    let u = union(&c1, &c2);
    assert!(rel(vol(&u), PI * 100.0 * 50.0) < 1e-9, "{}", vol(&u));
    sound("cylinders on one axis", &u);
    assert_eq!(u.faces().count(), 3, "one longer cylinder");
}

/// SolidCraft's `planar_booleans_with_coincident_faces`: an L-bracket whose wall is flush with
/// three sides of its base (8 faces: the coplanar faces merge in the body), two boxes sharing
/// a face (one box, 6 faces), and a notch flush with a side cut and kept.
#[test]
fn planar_booleans_with_coincident_faces() {
    let base = box_solid([0.0; 3], [80.0, 50.0, 8.0]);
    let wall = box_solid([0.0, 42.0, 8.0], [80.0, 50.0, 50.0]);
    let l = union(&base, &wall);
    assert!(
        rel(vol(&l), 80.0 * 50.0 * 8.0 + 80.0 * 8.0 * 42.0) < 1e-12,
        "{}",
        vol(&l)
    );
    assert_eq!(l.faces().count(), 8, "coplanar wall and base faces merge");
    sound("L-bracket", &l);
    let a = box_solid([0.0; 3], [10.0; 3]);
    let b = box_solid([10.0, 0.0, 0.0], [20.0, 10.0, 10.0]);
    let ab = union(&a, &b);
    assert!(rel(vol(&ab), 2000.0) < 1e-12);
    assert_eq!(ab.faces().count(), 6);
    sound("two boxes", &ab);
    let notch = box_solid([0.0, 0.0, 5.0], [5.0, 10.0, 10.0]);
    let c = cut(&a, &notch);
    assert!(rel(vol(&c), 750.0) < 1e-12, "{}", vol(&c));
    let i = intersect(&a, &notch);
    assert!(rel(vol(&i), 250.0) < 1e-12, "{}", vol(&i));
    sound("notched", &c);
    sound("notch kept", &i);
}

/// SolidCraft's `sphere_booleans`: a ball of radius 15 (one face) cut out of the top face of a
/// slab (oracle 14): the slab less a half ball, of 7 faces, the box's six and the ball's.
#[test]
fn sphere_booleans() {
    let s = sphere([0.0; 3], 15.0);
    assert!(rel(vol(&s), 4.0 / 3.0 * PI * 3375.0) < 1e-9, "{}", vol(&s));
    assert_eq!(s.faces().count(), 1);
    let b = box_solid([-25.0, -25.0, -20.0], [25.0, 25.0, 0.0]);
    let c = cut(&b, &s);
    let want = 50.0 * 50.0 * 20.0 - 2.0 / 3.0 * PI * 3375.0;
    assert!(rel(vol(&c), want) < 1e-9, "{} vs {want}", vol(&c));
    assert_eq!(c.faces().count(), 7);
    sound("slab less a half ball", &c);
}

/// SolidCraft's `through_cut_preserves_a_larger_blind_pocket`: a plate with a blind pocket of
/// radius 11 and depth 6 and a through hole of radius 9.5 on its axis, cut in either order:
/// the same volume, 9 faces, and a point in the pocket outside the body.
#[test]
fn through_cut_preserves_a_larger_blind_pocket() {
    let plate = box_solid([-30.0, -28.0, 0.0], [60.0, 22.0, 8.0]);
    let pocket = cylinder([0.0; 3], [0.0, 0.0, 1.0], 11.0, 6.0);
    let through = cylinder([0.0, 0.0, -1.0], [0.0, 0.0, 1.0], 9.5, 10.0);
    let want = 90.0 * 50.0 * 8.0 - PI * 121.0 * 6.0 - PI * 9.5 * 9.5 * 2.0;
    for reverse in [false, true] {
        let (first, second) = if reverse {
            (&through, &pocket)
        } else {
            (&pocket, &through)
        };
        let r = cut(&cut(&plate, first), second);
        assert!(
            rel(vol(&r), want) < 1e-8,
            "reverse {reverse}: {} vs {want}",
            vol(&r)
        );
        assert_eq!(r.faces().count(), 9, "reverse {reverse}");
        assert!(outside(&r, [10.0, 0.0, 3.0]), "reverse {reverse}");
        sound(&format!("reverse {reverse}"), &r);
    }
}

/// SolidCraft's `union_and_intersect`: two unit-10 boxes overlapping in a cube of 5.
#[test]
fn union_and_intersect() {
    let a = box_solid([0.0; 3], [10.0; 3]);
    let b = box_solid([5.0; 3], [15.0; 3]);
    assert!(rel(vol(&union(&a, &b)), 2000.0 - 125.0) < 1e-12);
    assert!(rel(vol(&intersect(&a, &b)), 125.0) < 1e-12);
}

/// The kernel half of SolidCraft's `a_half_space_keeping_all_of_a_body_reports_its_faces_as_
/// the_bodys_own`: a notched block split by a plane below it is kept whole on one side with
/// nothing on the other, and every face is the body's own (none made, split or removed).
/// SolidCraft's history of operands and origins is the app's own record of this.
#[test]
fn a_plane_missing_a_body_keeps_its_faces_as_its_own() {
    let block = box_solid([0.0; 3], [10.0, 20.0, 30.0]);
    let notch = box_solid([4.0, -1.0, 25.0], [6.0, 21.0, 31.0]);
    let body = cut(&block, &notch);
    let below = Surface::Plane(Plane::new(frame(
        [0.0, 0.0, -5.0],
        [0.0, 0.0, -1.0],
        [1.0, 0.0, 0.0],
    )));
    let sides = with_cx(|cx| split(&body, &Tool::Surface(&below), cx)).unwrap();
    assert!(sides.front.is_empty(), "{:?}", sides.front);
    assert_eq!(sides.back.len(), 1);
    let f = &sides.done.changes.faces;
    assert!(
        f.created.is_empty() && f.removed.is_empty() && f.split.is_empty(),
        "{f:?}"
    );
    let ids = |b: &Brep| b.faces().map(scx_brep::Face::id).collect::<Vec<_>>();
    assert_eq!(ids(&sides.done.body), ids(&body));
    assert!(rel(vol(&sides.done.body), vol(&body)) < 1e-12);
}

/// The volume a slot `|x| <= 5`, `z >= 15` takes from the ball of radius 12.5 resting on the
/// origin: the disc-in-strip area over the slot's heights.
fn slot_taken() -> f64 {
    let area = |z: f64| {
        let r2 = 12.5 * 12.5 - (z - 12.5) * (z - 12.5);
        disc_in_strip(r2.max(0.0).sqrt(), 5.0)
    };
    // the disc's radius is 5 at this height: the area's kink
    let knee = 12.5 + (12.5f64 * 12.5 - 25.0).sqrt();
    simpson(area, 15.0, knee, 200_000) + simpson(area, knee, 25.0, 2_000)
}

/// The kernel half of SolidCraft's `a_floor_arc_split_by_a_balls_seam_is_one_whole_edge`: the
/// ball of radius 12.5 resting on the origin with a 10 wide slot cut from its top down to
/// z = 15, the slot's walls across x or across y (the seam meets one of them), is sound with
/// the slot's closed-form volume taken. Which record edges are one to the user is the app's.
#[test]
fn a_slotted_ball_is_sound_either_way_round() {
    let ball = sphere([0.0, 0.0, 12.5], 12.5);
    let want = 4.0 / 3.0 * PI * (12.5 * 12.5 * 12.5) - slot_taken();
    for walls_x in [false, true] {
        let (a, b) = if walls_x {
            ([-5.0, -20.0, 15.0], [5.0, 20.0, 30.0])
        } else {
            ([-20.0, -5.0, 15.0], [20.0, 5.0, 30.0])
        };
        let slotted = cut(&ball, &box_solid(a, b));
        assert!(
            rel(vol(&slotted), want) < 1e-7,
            "walls across x {walls_x}: {} vs {want}",
            vol(&slotted)
        );
        sound(&format!("walls across x {walls_x}"), &slotted);
    }
}

/// The kernel half of SolidCraft's `whole_edge_keeps_corners_tangent_arcs_and_authored_splits_
/// apart`: two tangent arcs of different radii stay two edges with a vertex where they meet; a
/// face split along z = 5 divides its upright edges there; a split through a cylinder's axis
/// puts vertices where it crosses the rims; a slot across a pin and a cap cut off a ball are
/// sound with their closed-form volumes. Which edges are one to the user is the app's.
#[test]
fn tangent_arcs_splits_and_cut_rims_keep_their_vertices() {
    let f = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let outline = vec![
        Segment::arc(p2(0.0, 0.0), p2(0.0, -10.0), p2(10.0, 0.0), Sense::Forward),
        Segment::arc(
            p2(-10.0, 0.0),
            p2(10.0, 0.0),
            p2(-10.0, 20.0),
            Sense::Forward,
        ),
        Segment::line(p2(-10.0, 20.0), p2(-10.0, -10.0)),
        Segment::line(p2(-10.0, -10.0), p2(0.0, -10.0)),
    ];
    let cam = extrude_in(&f, outline, Vec::new(), 0.0, 5.0);
    for z in [0.0, 5.0] {
        assert!(
            has_vertex(&cam, [10.0, 0.0, z]),
            "the arcs meet at a vertex, z {z}"
        );
    }
    let s = 0.5f64.sqrt();
    let on_arc = |p: [f64; 3], c: [f64; 2], r: f64| {
        cam.edges()
            .filter(|e| {
                let (a, b) = (e.start().point(), e.end().point());
                let at = |q: Point3| {
                    (fmath::hypot(q.x - c[0], q.y - c[1]) - r).abs() < 1e-9
                        && (q.z - p[2]).abs() < 1e-9
                };
                at(a)
                    && at(b)
                    && matches!(
                        e.shape(),
                        EdgeShape::Curve {
                            curve: Curve::Circle(_),
                            ..
                        }
                    )
            })
            .count()
    };
    assert_eq!(
        on_arc([10.0 * s, -10.0 * s, 5.0], [0.0, 0.0], 10.0),
        1,
        "the small arc"
    );
    assert_eq!(
        on_arc([-10.0 + 20.0 * s, 20.0 * s, 5.0], [-10.0, 0.0], 20.0),
        1,
        "the large arc"
    );

    let block = box_solid([0.0; 3], [10.0; 3]);
    let side = block
        .faces()
        .find(|f| f.bounding_box().is_some_and(|b| b.min().x > 9.99))
        .unwrap()
        .id();
    let level = Surface::Plane(Plane::new(frame(
        [0.0, 0.0, 5.0],
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 0.0],
    )));
    let split = with_cx(|cx| split_faces(&block, &[side], &[Tool::Surface(&level)], cx))
        .unwrap()
        .body;
    for y in [0.0, 10.0] {
        assert!(
            has_vertex(&split, [10.0, y, 5.0]),
            "the split divides the edge at y = {y}"
        );
    }
    assert_eq!(split.faces().count(), 7);
    assert!(rel(vol(&split), 1000.0) < 1e-12);
    sound("split side", &split);

    let pin = cylinder([0.0; 3], [0.0, 0.0, 1.0], 5.0, 10.0);
    let round: Vec<_> = pin
        .faces()
        .filter(|f| !matches!(f.surface(), Surface::Plane(_)))
        .map(scx_brep::Face::id)
        .collect();
    let yz = Surface::Plane(Plane::new(frame(
        [0.0; 3],
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
    )));
    let cut_pin = with_cx(|cx| split_faces(&pin, &round, &[Tool::Surface(&yz)], cx))
        .unwrap()
        .body;
    for (y, z) in [(5.0, 0.0), (-5.0, 0.0), (5.0, 10.0), (-5.0, 10.0)] {
        assert!(
            has_vertex(&cut_pin, [0.0, y, z]),
            "the split crosses the rim at ({y}, {z})"
        );
    }
    sound("split pin", &cut_pin);

    let slotted = cut(&pin, &box_solid([-1.0, -10.0, 9.0], [1.0, 10.0, 12.0]));
    let want = PI * 250.0 - disc_in_strip(5.0, 1.0);
    assert!(
        rel(vol(&slotted), want) < 1e-9,
        "{} vs {want}",
        vol(&slotted)
    );
    sound("slotted pin", &slotted);

    let ball = sphere([0.0, 0.0, 12.5], 12.5);
    let capped = cut(&ball, &box_solid([-20.0, -20.0, 15.0], [20.0, 20.0, 30.0]));
    let want = 4.0 / 3.0 * PI * (12.5 * 12.5 * 12.5) - PI * 100.0 * (37.5 - 10.0) / 3.0;
    assert!(rel(vol(&capped), want) < 1e-9, "{} vs {want}", vol(&capped));
    sound("capped ball", &capped);
    let rim: Vec<_> = capped
        .edges()
        .filter(|e| {
            let (a, b) = (e.start().point(), e.end().point());
            (a.z - 15.0).abs() < 1e-6
                && (b.z - 15.0).abs() < 1e-6
                && !matches!(e.shape(), EdgeShape::Collapsed)
        })
        .collect();
    assert!(!rim.is_empty(), "the cap's rim");
}

/// The face of `b` that `p` lies on.
fn face_at(b: &Brep, p: [f64; 3]) -> FaceId {
    match classify_point(b, p3(p), &mut Budget::unlimited(), &Stop::new()).unwrap() {
        PointClass::On(Entity::Face(f)) => f,
        other => panic!("{p:?} is on no face: {other:?}"),
    }
}

/// SolidCraft's `a_face_chain_by_face_index_runs_round_a_slots_tangent_side` (#22845) on the
/// slot as SolidCraft builds it, a block joined with a cylinder at each end: the tangent chain
/// from one flat side (2 degrees, SolidCraft's `TANGENT_CHAIN`) runs across the tangent edges
/// onto both half cylinders and the other flat side, never onto the top or bottom it meets at
/// sharp edges. (On an extruded stadium, and a face the body does not have refused, in
/// scx-bodyq's `face_chain.rs`.)
#[test]
fn a_face_chain_runs_round_a_joined_slots_tangent_side() {
    let mut b = box_solid([-10.0, -15.0, 0.0], [10.0, 15.0, 12.0]);
    for y in [-15.0, 15.0] {
        b = union(&b, &cylinder([0.0, y, 0.0], [0.0, 0.0, 1.0], 10.0, 12.0));
    }
    sound("slot", &b);
    let side = face_at(&b, [10.0, 0.0, 6.0]);
    let angle = 2f64.to_radians();
    let chain =
        tangent_face_chain_ordered(&b, &[side], angle, &mut Budget::unlimited(), &Stop::new())
            .unwrap();
    assert!(chain.undecided.is_empty(), "{chain:?}");
    assert_eq!(chain.faces.first(), Some(&side));
    for p in [[-10.0, 0.0, 6.0], [0.0, 25.0, 6.0], [0.0, -25.0, 6.0]] {
        assert!(chain.faces.contains(&face_at(&b, p)), "{p:?} in {chain:?}");
    }
    for p in [[0.0, 0.0, 12.0], [0.0, 0.0, 0.0]] {
        assert!(
            !chain.faces.contains(&face_at(&b, p)),
            "{p:?} not in {chain:?}"
        );
    }
}
