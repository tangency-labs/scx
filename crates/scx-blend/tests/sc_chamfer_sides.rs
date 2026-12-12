// Written for solidcorex. Apache-2.0.
//! SolidCraft's two-distance and distance-angle chamfers of curved edges (row `PF3018`, batch
//! B4; SolidCraft `crates/kernel-solidcore/src/chamfer_sides_curved_tests.rs` and
//! `blend_wrong_way_tests.rs` at 3ca17ff6e4), restated on scx's blend: a circular rim between
//! a plane and a cylinder or cone, convex (a cylinder's top) and concave (a boss's foot), a
//! hole's rim, a rounded plate's top loop and a spline oval's rim. SolidCraft's
//! `chamfer_sides` is [`chamfer_sides`] (its first face the one facing up). Each chamfer's
//! section is a triangle revolved about the axis, so its volume is the triangle's area times
//! the path of its centroid (Pappus, [`ring`]).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use crate::sc::b4::base::{
    block, chain, chamfer, cut, cylinder, extrude_on, faces, frame, full_clean, mm, p2, p3,
    plane_xy, union, vol, with_cx,
};
use crate::sc::b4::{Side, chamfer_sides, chamfer_sides_of};
use scx_brep::Brep;
use scx_num::frame::Sense;
use scx_num::vector2d::UnitVec2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;

fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs().max(1e-12)
}

/// The cylinder of radius 10 and height 20 standing on XY, its seam at `seam` radians.
fn cyl(seam: f64) -> Brep {
    extrude_on(
        &plane_xy(),
        vec![Segment::circle_from(
            p2(0.0, 0.0),
            10.0,
            UnitVec2::from_angle(seam).unwrap(),
            Sense::Forward,
        )],
        vec![],
        0.0,
        20.0,
    )
}

/// The volume of the ring swept by the triangle of `(r, z)` corners about the z axis.
fn ring(t: [(f64, f64); 3]) -> f64 {
    let [(r0, z0), (r1, z1), (r2, z2)] = t;
    let area = 0.5 * ((r1 - r0) * (z2 - z0) - (r2 - r0) * (z1 - z0)).abs();
    2.0 * PI * (r0 + r1 + r2) / 3.0 * area
}

/// Clean, and one lump.
fn sound(b: &Brep) {
    full_clean(b, "chamfer");
    assert_eq!(b.regions().filter(|r| r.is_solid()).count(), 1);
}

const RIM: Point3 = Point3::new(10.0, 0.0, 20.0);

/// SolidCraft `chamfer_sides_curved_tests.rs::cylinder_rim_by_two_distances`: 2 across the
/// top, 3 down the wall removes 56π, whatever the seam; as many faces as the equal chamfer.
#[test]
fn cylinder_rim_by_two_distances() {
    for seam in [0.0, 0.6131] {
        let c = cyl(seam);
        let base = vol(&c);
        let out = chamfer_sides(&c, &[RIM], 2.0, Side::Distance(3.0), false).unwrap();
        sound(&out);
        let removed = ring([(10.0, 20.0), (8.0, 20.0), (10.0, 17.0)]);
        assert!((removed - 56.0 * PI).abs() < 1e-9);
        assert!(
            rel(vol(&out), base - removed) < 1e-5,
            "seam {seam}: {} vs {}",
            vol(&out),
            base - removed
        );
        assert_eq!(faces(&out), faces(&chamfer(&c, &[RIM], 2.0).unwrap()));
    }
}

/// SolidCraft `chamfer_sides_curved_tests.rs::cylinder_rim_by_distance_and_angle`: 2 across the
/// top at 30° from it, so 2 tan 30° down the square wall.
#[test]
fn cylinder_rim_by_distance_and_angle() {
    let c = cyl(0.0);
    let base = vol(&c);
    let out = chamfer_sides(&c, &[RIM], 2.0, Side::Angle(30f64.to_radians()), false).unwrap();
    sound(&out);
    let d2 = 2.0 * scx_num::fmath::tan(30f64.to_radians());
    let expected = base - ring([(10.0, 20.0), (8.0, 20.0), (10.0, 20.0 - d2)]);
    assert!(
        rel(vol(&out), expected) < 1e-5,
        "{} vs {expected}",
        vol(&out)
    );
}

/// SolidCraft `chamfer_sides_curved_tests.rs::cylinder_rim_flipped`: the wall first, 2 down it
/// and 3 across the top (54π); at 60° from the wall, 2 tan 60° across.
#[test]
fn cylinder_rim_flipped() {
    let c = cyl(0.0);
    let base = vol(&c);
    let out = chamfer_sides(&c, &[RIM], 2.0, Side::Distance(3.0), true).unwrap();
    sound(&out);
    let expected = base - ring([(10.0, 20.0), (7.0, 20.0), (10.0, 18.0)]);
    assert!((base - expected - 54.0 * PI).abs() < 1e-9);
    assert!(
        rel(vol(&out), expected) < 1e-5,
        "{} vs {expected}",
        vol(&out)
    );
    let out = chamfer_sides(&c, &[RIM], 2.0, Side::Angle(60f64.to_radians()), true).unwrap();
    let d2 = 2.0 * scx_num::fmath::tan(60f64.to_radians());
    let expected = base - ring([(10.0, 20.0), (10.0 - d2, 20.0), (10.0, 18.0)]);
    assert!(
        rel(vol(&out), expected) < 1e-5,
        "{} vs {expected}",
        vol(&out)
    );
}

/// SolidCraft `chamfer_sides_curved_tests.rs::cylinder_bottom_rim_takes_the_wall_first`: the
/// bottom faces down, so the wall is the first face: 2 up it, 3 across.
#[test]
fn cylinder_bottom_rim_takes_the_wall_first() {
    let c = cyl(0.0);
    let base = vol(&c);
    let out = chamfer_sides(&c, &[p3(10.0, 0.0, 0.0)], 2.0, Side::Distance(3.0), false).unwrap();
    sound(&out);
    let expected = base - ring([(10.0, 0.0), (7.0, 0.0), (10.0, 2.0)]);
    assert!(
        rel(vol(&out), expected) < 1e-5,
        "{} vs {expected}",
        vol(&out)
    );
}

/// SolidCraft `chamfer_sides_curved_tests.rs::equal_distances_are_unchanged`: two equal
/// distances, and 45° on square faces, are the equal chamfer.
#[test]
fn equal_distances_are_unchanged() {
    let c = cyl(0.0);
    let base = vol(&c);
    let equal = chamfer(&c, &[RIM], 2.0).unwrap();
    let expected = base - ring([(10.0, 20.0), (8.0, 20.0), (10.0, 18.0)]);
    assert!(
        rel(vol(&equal), expected) < 1e-5,
        "{} vs {expected}",
        vol(&equal)
    );
    for side in [Side::Distance(2.0), Side::Angle(PI / 4.0)] {
        let out = chamfer_sides(&c, &[RIM], 2.0, side, false).unwrap();
        assert!(
            rel(vol(&out), vol(&equal)) < 1e-7,
            "{side:?}: {} vs {}",
            vol(&out),
            vol(&equal)
        );
        assert_eq!(faces(&out), faces(&equal));
    }
}

/// SolidCraft `chamfer_sides_curved_tests.rs::hole_rim`: a 40 x 40 x 10 plate with an R5 hole
/// at (20, 20): 2 across the top and 3 down the hole's wall, a countersink, removes 34π;
/// flipped at 30° from the wall, 2 tan 30° across.
#[test]
fn hole_rim() {
    let p = cut(
        &block([0.0; 3], [40.0, 40.0, 10.0]),
        &cylinder([20.0, 20.0, -5.0], [0.0, 0.0, 1.0], 5.0, 20.0),
    );
    let base = vol(&p);
    // off the hole's seam, which is no edge to chamfer
    let rim = p3(20.0, 25.0, 10.0);
    let out = chamfer_sides(&p, &[rim], 2.0, Side::Distance(3.0), false).unwrap();
    sound(&out);
    let removed = ring([(5.0, 10.0), (7.0, 10.0), (5.0, 7.0)]);
    assert!((removed - 34.0 * PI).abs() < 1e-9);
    assert!(
        rel(vol(&out), base - removed) < 1e-5,
        "{} vs {}",
        vol(&out),
        base - removed
    );
    let out = chamfer_sides(&p, &[rim], 2.0, Side::Angle(30f64.to_radians()), true).unwrap();
    sound(&out);
    let d2 = 2.0 * scx_num::fmath::tan(30f64.to_radians());
    let expected = base - ring([(5.0, 10.0), (5.0 + d2, 10.0), (5.0, 8.0)]);
    assert!(
        rel(vol(&out), expected) < 1e-5,
        "{} vs {expected}",
        vol(&out)
    );
}

/// SolidCraft `blend_wrong_way_tests.rs::a_chamfer_of_a_hole_rim_still_builds`: a 1 mm chamfer
/// of an R5 hole's rim in a 40 x 30 x 10 plate takes the ring `π (5 + 1/3)` (exact by Pappus;
/// the pin's bar is 2%).
#[test]
fn a_chamfer_of_a_hole_rim_still_builds() {
    let body = cut(
        &block([0.0; 3], [40.0, 30.0, 10.0]),
        &cylinder([20.0, 15.0, -1.0], [0.0, 0.0, 1.0], 5.0, 12.0),
    );
    let out = chamfer(&body, &[p3(20.0, 20.0, 10.0)], 1.0).unwrap();
    full_clean(&out, "hole rim");
    let taken = vol(&body) - vol(&out);
    let want = PI * (5.0 + 1.0 / 3.0);
    assert!(rel(taken, want) < 1e-6, "{taken} vs {want}");
}

/// SolidCraft `chamfer_sides_curved_tests.rs::boss_foot_fills`: the concave foot of an R5 boss
/// 10 high on a 40 x 40 x 5 plate: the equal chamfer fills a ring; 2 across the plate and 3 up
/// the boss; flipped, 2 up the boss at 30° from it.
#[test]
fn boss_foot_fills() {
    let b = union(
        &block([0.0; 3], [40.0, 40.0, 5.0]),
        &cylinder([20.0, 20.0, 5.0], [0.0, 0.0, 1.0], 5.0, 10.0),
    );
    let base = vol(&b);
    let foot = p3(25.0, 20.0, 5.0);
    let equal = chamfer(&b, &[foot], 2.0).unwrap();
    let filled = ring([(5.0, 5.0), (7.0, 5.0), (5.0, 7.0)]);
    assert!(
        rel(vol(&equal), base + filled) < 1e-5,
        "{} vs {}",
        vol(&equal),
        base + filled
    );
    let out = chamfer_sides(&b, &[foot], 2.0, Side::Distance(3.0), false).unwrap();
    sound(&out);
    let filled = ring([(5.0, 5.0), (7.0, 5.0), (5.0, 8.0)]);
    assert!(
        rel(vol(&out), base + filled) < 1e-5,
        "{} vs {}",
        vol(&out),
        base + filled
    );
    let out = chamfer_sides(&b, &[foot], 2.0, Side::Angle(30f64.to_radians()), true).unwrap();
    sound(&out);
    let d2 = 2.0 * scx_num::fmath::tan(30f64.to_radians());
    let filled = ring([(5.0, 5.0), (5.0 + d2, 5.0), (5.0, 7.0)]);
    assert!(
        rel(vol(&out), base + filled) < 1e-5,
        "{} vs {}",
        vol(&out),
        base + filled
    );
}

/// SolidCraft `chamfer_sides_curved_tests.rs::cone_rim`: a frustum tapered 10° in, its top rim
/// between the top and the cone (90° + the taper): two distances, an angle (the triangle's
/// sines), and the equal chamfer each remove their ring (the pin's bar 3e-3, a mesh's error;
/// scx measures exactly, so 1e-6).
#[test]
fn cone_rim() {
    let taper = 10f64.to_radians();
    let top = 10.0 - 20.0 * scx_num::fmath::tan(taper);
    let f = with_cx(|cx| {
        scx_make::cone(
            &frame(Point3::ORIGIN, Vec3::Z, Vec3::X),
            [mm(10.0), mm(top)],
            mm(20.0),
            cx,
        )
    })
    .unwrap()
    .body;
    let base = vol(&f);
    let rim = p3(top, 0.0, 20.0);
    let down = |d: f64| {
        (
            top + d * scx_num::fmath::sin(taper),
            20.0 - d * scx_num::fmath::cos(taper),
        )
    };
    let out = chamfer_sides(&f, &[rim], 2.0, Side::Distance(3.0), false).unwrap();
    sound(&out);
    let removed = ring([(top, 20.0), (top - 2.0, 20.0), down(3.0)]);
    assert!(
        rel(base - vol(&out), removed) < 1e-6,
        "{} vs {removed}",
        base - vol(&out)
    );
    let a = 40f64.to_radians();
    let phi = PI / 2.0 + taper;
    let d2 = 2.0 * scx_num::fmath::sin(a) / scx_num::fmath::sin(phi + a);
    let out = chamfer_sides(&f, &[rim], 2.0, Side::Angle(a), false).unwrap();
    sound(&out);
    let removed = ring([(top, 20.0), (top - 2.0, 20.0), down(d2)]);
    assert!(
        rel(base - vol(&out), removed) < 1e-6,
        "{} vs {removed}",
        base - vol(&out)
    );
    let out = chamfer(&f, &[rim], 2.0).unwrap();
    let removed = ring([(top, 20.0), (top - 2.0, 20.0), down(2.0)]);
    assert!(
        rel(base - vol(&out), removed) < 1e-6,
        "{} vs {removed}",
        base - vol(&out)
    );
}

/// SolidCraft `chamfer_sides_curved_tests.rs::too_large_or_unsupported_is_refused`: a
/// cylinder's wall is smooth: its seam at (10, 0, 10), where it has one, is no edge to chamfer.
#[test]
fn too_large_or_unsupported_is_refused() {
    let c = cyl(0.0);
    if let Some(seam) = crate::sc::b4::pick(&c, p3(10.0, 0.0, 10.0), 1e-3) {
        assert!(
            crate::sc::b4::base::blend(&c, &[crate::sc::b4::base::chamfer_ask(vec![seam], 2.0)])
                .is_err()
        );
    }
}

/// SolidCraft `chamfer_sides_curved_tests.rs::rounded_plate_top_loop`: a 40 x 30 x 10 plate
/// with its uprights rounded R5, its top loop (lines and quarter circles) chamfered 2 across
/// and 3 down: 100 of straight sides with the 2 x 3 triangle and the four quarter rings; flipped
/// 3 across and 2 down; two equal distances are the equal chamfer.
#[test]
fn rounded_plate_top_loop() {
    let b = block([0.0; 3], [40.0, 30.0, 10.0]);
    let corners = [
        p3(0.0, 0.0, 5.0),
        p3(40.0, 0.0, 5.0),
        p3(40.0, 30.0, 5.0),
        p3(0.0, 30.0, 5.0),
    ];
    let b = crate::sc::b4::base::fillet(&b, &corners, 5.0).unwrap();
    let base = vol(&b);
    let k = 5.0 * (1.0 - core::f64::consts::FRAC_1_SQRT_2);
    let picks = [
        p3(20.0, 0.0, 10.0),
        p3(40.0, 15.0, 10.0),
        p3(20.0, 30.0, 10.0),
        p3(0.0, 15.0, 10.0),
        p3(k, k, 10.0),
        p3(40.0 - k, k, 10.0),
        p3(40.0 - k, 30.0 - k, 10.0),
        p3(k, 30.0 - k, 10.0),
    ];
    let out = chamfer_sides(&b, &picks, 2.0, Side::Distance(3.0), false).unwrap();
    sound(&out);
    let removed = 100.0 * 3.0 + ring([(5.0, 10.0), (3.0, 10.0), (5.0, 7.0)]);
    assert!(
        rel(base - vol(&out), removed) < 1e-6,
        "{} vs {removed}",
        base - vol(&out)
    );
    let out = chamfer_sides(&b, &picks, 2.0, Side::Distance(3.0), true).unwrap();
    sound(&out);
    let removed = 100.0 * 3.0 + ring([(5.0, 10.0), (2.0, 10.0), (5.0, 8.0)]);
    assert!(
        rel(base - vol(&out), removed) < 1e-6,
        "{} vs {removed}",
        base - vol(&out)
    );
    let equal = chamfer(&b, &picks, 2.0).unwrap();
    let out = chamfer_sides(&b, &picks, 2.0, Side::Distance(2.0), false).unwrap();
    assert!(rel(vol(&out), vol(&equal)) < 1e-9);
}

/// Five-point Gauss-Legendre nodes on [-1, 1].
const X: [f64; 5] = [
    0.0,
    -0.538_469_310_105_683_1,
    0.538_469_310_105_683_1,
    -0.906_179_845_938_664,
    0.906_179_845_938_664,
];

/// Their weights.
const W: [f64; 5] = [
    0.568_888_888_888_888_9,
    0.478_628_670_499_366_5,
    0.478_628_670_499_366_5,
    0.236_926_885_056_189_1,
    0.236_926_885_056_189_1,
];

/// SolidCraft's smooth oval of four cubic Béziers round the origin, 40 x 28, extruded 10, and
/// its outline's length (5-point Gauss on 200 steps of each piece).
fn bezier_oval() -> (Brep, f64) {
    let (a, b, k) = (20.0, 14.0, 0.5523);
    let q = p2;
    let pieces = [
        [q(a, 0.0), q(a, b * k), q(a * k, b), q(0.0, b)],
        [q(0.0, b), q(-a * k, b), q(-a, b * k), q(-a, 0.0)],
        [q(-a, 0.0), q(-a, -b * k), q(-a * k, -b), q(0.0, -b)],
        [q(0.0, -b), q(a * k, -b), q(a, -b * k), q(a, 0.0)],
    ];
    let mut length = 0.0;
    for [p0, p1, p2, p3] in pieces {
        for i in 0..200 {
            let (lo, hi) = (f64::from(i) / 200.0, f64::from(i + 1) / 200.0);
            for (x, w) in X.iter().zip(W) {
                let t = 0.5 * (lo + hi) + 0.5 * (hi - lo) * x;
                let u = 1.0 - t;
                let d = (p1 - p0) * (3.0 * u * u)
                    + (p2 - p1) * (6.0 * u * t)
                    + (p3 - p2) * (3.0 * t * t);
                length += 0.5 * (hi - lo) * w * d.length();
            }
        }
    }
    let segs = pieces
        .iter()
        .map(|&[start, c1, c2, end]| Segment::Cubic { start, c1, c2, end })
        .collect();
    (extrude_on(&plane_xy(), segs, vec![], 0.0, 10.0), length)
}

/// What a chamfer `across` the top and `down` the wall takes off a convex outline of length
/// `perimeter` extruded square: at depth h the wall moves in by w = across (1 - h/down), and
/// the strip between a convex loop and its offset by w has area perimeter w - π w².
fn rim_volume(perimeter: f64, across: f64, down: f64) -> f64 {
    perimeter * across * down / 2.0 - PI * across * across * down / 3.0
}

/// SolidCraft `chamfer_sides_curved_tests.rs::spline_outline_rim_by_two_distances`: the oval's
/// rim, the four Béziers' tangent chain, 1 across and 7 down (flipped 7 across and 1 down),
/// and 2 across at 60°, each removes [`rim_volume`].
#[test]
fn spline_outline_rim_by_two_distances() {
    let (oval, perimeter) = bezier_oval();
    let base = vol(&oval);
    // the middle of the first piece (SolidCraft picks (14.6, 10.2) by the nearest edge)
    let mid = (4.0 + 3.0 * 0.5523) / 8.0;
    let rim = chain(&oval, &[p3(20.0 * mid, 14.0 * mid, 10.0)]);
    assert_eq!(rim.len(), 4);
    for (flip, across, down) in [(false, 1.0, 7.0), (true, 7.0, 1.0)] {
        let out = chamfer_sides_of(&oval, &rim, 1.0, Side::Distance(7.0), flip).unwrap();
        sound(&out);
        let expected = base - rim_volume(perimeter, across, down);
        assert!(
            rel(vol(&out), expected) < 1e-4,
            "flip {flip}: {} vs {expected}",
            vol(&out)
        );
    }
    let out = chamfer_sides_of(&oval, &rim, 2.0, Side::Angle(60f64.to_radians()), false).unwrap();
    sound(&out);
    let expected = base
        - rim_volume(
            perimeter,
            2.0,
            2.0 * scx_num::fmath::tan(60f64.to_radians()),
        );
    assert!(
        rel(vol(&out), expected) < 1e-4,
        "{} vs {expected}",
        vol(&out)
    );
}
