// Written for solidcorex. Apache-2.0.
//! SolidCraft's `solid.revolve` tests as [`revolve`]: the sketch's profile is the region in
//! the revolve's meridian frame (region x the radius, y along the axis), the angles the
//! [`Turn`] they stand for. SolidCraft's axis-sign and angle conventions (`direction`,
//! `convention`, `to` a point or a plane) are the app's and are read here as the turn they
//! give. Truths: Pappus (`V = theta * integral r dA`, the region's first moment worked by
//! Green's theorem on its lines and arcs), the box of the turned profile, points inside and
//! outside, face counts and the Full check.

use core::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, PI, SQRT_2, TAU};

use scx_boolean::BooleanOp;
use scx_make::{RevolveFaces, Turn, Wall, revolve};
use scx_num::frame::{Frame, Sense};
use scx_planar::{Region, Segment};
use scx_surface::Surface;

use super::{
    arc3, bbox, block, centroid, circle, clean, cylinder, frame, inside, mass_of, meridian, op,
    outside, p2, p3, poly, rect, region, rel, solids, volume, with_cx, xy, yz,
};

fn turned(r: &Region, f: &Frame, turn: Turn) -> scx_make::Made<RevolveFaces> {
    with_cx(|cx| revolve(r, f, turn, cx)).unwrap_or_else(|e| panic!("revolve {turn:?}: {e:?}"))
}

fn partial(from_deg: f64, to_deg: f64) -> Turn {
    Turn::Partial {
        from: from_deg.to_radians(),
        to: to_deg.to_radians(),
    }
}

/// `integral y dA` over the region bounded counter-clockwise by `segs` (lines and arcs), by
/// Green's theorem: `-(1/2) * loop integral of y^2 dx`.
fn first_moment(segs: &[Segment]) -> f64 {
    let mut q = 0.0;
    for s in segs {
        match *s {
            Segment::Line { start: a, end: b } => {
                q -= (b.x - a.x) / 6.0 * (a.y * a.y + a.y * b.y + b.y * b.y);
            }
            Segment::Arc {
                centre: c,
                start: a,
                end: b,
                sense,
            } => {
                let r = (a - c).length();
                let t0 = (a.y - c.y).atan2(a.x - c.x);
                let mut t1 = (b.y - c.y).atan2(b.x - c.x);
                if sense == Sense::Forward {
                    while t1 <= t0 {
                        t1 += TAU;
                    }
                } else {
                    while t1 >= t0 {
                        t1 -= TAU;
                    }
                }
                // x = cx + r cos t, y = cy + r sin t: -(1/2) y^2 dx = (r/2) y^2 sin t dt.
                let f = |t: f64| {
                    let co = t.cos();
                    -c.y * c.y * co
                        + 2.0 * c.y * r * (t / 2.0 - (2.0 * t).sin() / 4.0)
                        + r * r * (-co + co * co * co / 3.0)
                };
                q += r / 2.0 * (f(t1) - f(t0));
            }
            _ => panic!("lines and arcs only"),
        }
    }
    q
}

/// SolidCraft `revolved_tube_end_accepts_an_exact_face_sketch`
/// (`crates/engine/src/cmd/features_more_tests.rs`, #8842): the rectangle 10..15 by 20 turned
/// about Z is a tube, `pi (15^2 - 10^2) 20 = 2500 pi`, whose end is one whole flat annulus (the
/// face SolidCraft attaches an exact sketch to; the attachment is the app's).
#[test]
fn revolved_tube_end_accepts_an_exact_face_sketch() {
    let m = turned(
        &region(rect([10.0, 0.0], [15.0, 20.0]), vec![]),
        &meridian(),
        Turn::Full,
    );
    clean(&m.body, "tube");
    assert!(rel(volume(&m.body), 2500.0 * PI) < 1e-9);
    // The top edge (segment 2 of the rectangle) turns to one flat face, the whole annulus.
    let Wall::Face(top) = m.faces.walls[0][2] else {
        panic!("{:?}", m.faces.walls)
    };
    let f = m.body.face(top).unwrap();
    assert!(matches!(f.surface(), Surface::Plane(_)));
    let a = scx_mass::face_area(
        f,
        scx_mass::RelAccuracy::new(1e-12).unwrap(),
        &mut scx_brep::op::Scratch::new(),
        &mut scx_num::budget::Budget::unlimited(),
        &scx_num::budget::Stop::new(),
    )
    .unwrap()
    .value;
    assert!(rel(a, PI * 125.0) < 1e-9, "{a}");
}

/// SolidCraft `a_profile_arc_almost_straight_revolves_into_a_body_that_splits`
/// (`crates/engine/src/tests.rs`, #15385): a profile arc of radius 140 over a chord of 0.01
/// (sagitta 9e-8) between a cylinder of radius 20 and a cone to an apex at 40. Its volume is
/// the cylinder's to 20.01 and the cone's above, less the arc's segment turned round the axis
/// (Pappus); cut at height 10, the lower part is the cylinder of height 10. SolidCraft's
/// figure (33518.699218625) is not used: the closed form is worked here.
#[test]
fn a_profile_arc_almost_straight_revolves_into_a_body_that_splits() {
    let (c, big) = (
        [160.0, 20.005],
        (140.0_f64.powi(2) + 0.005_f64.powi(2)).sqrt(),
    );
    let outer = vec![
        Segment::line(p2(0.0, 0.0), p2(20.0, 0.0)),
        Segment::line(p2(20.0, 0.0), p2(20.0, 20.0)),
        Segment::arc(
            p2(c[0], c[1]),
            p2(20.0, 20.0),
            p2(20.0, 20.01),
            Sense::Reversed,
        ),
        Segment::line(p2(20.0, 20.01), p2(0.0, 40.0)),
        Segment::line(p2(0.0, 40.0), p2(0.0, 0.0)),
    ];
    // The segment between the arc and its chord: area R^2 (2a - sin 2a) / 2, its centroid
    // 4 R sin^3 a / (3 (2a - sin 2a)) from the centre, toward the axis.
    let a = (0.005 / big).asin();
    let seg_area = big * big * (2.0 * a - (2.0 * a).sin()) / 2.0;
    let seg_r = c[0] - 4.0 * big * a.sin().powi(3) / (3.0 * (2.0 * a - (2.0 * a).sin()));
    let whole = PI * 400.0 * 20.01 + PI * 400.0 * 19.99 / 3.0 - TAU * seg_r * seg_area;
    let b = turned(&region(outer, vec![]), &meridian(), Turn::Full).body;
    clean(&b, "almost straight arc");
    let v = volume(&b);
    assert!(rel(v, whole) < 1e-9, "revolved: {v} vs {whole}");
    let below = block([-50.0, -50.0, -1.0], [100.0, 100.0, 11.0]);
    let low = op(&b, &below, BooleanOp::Intersect);
    let high = op(&b, &below, BooleanOp::Subtract);
    let cyl = PI * 400.0 * 10.0;
    clean(&low, "lower part");
    clean(&high, "upper part");
    assert!(rel(volume(&low), cyl) < 1e-9, "{}", volume(&low));
    assert!(rel(volume(&high), whole - cyl) < 1e-9, "{}", volume(&high));
}

/// SolidCraft `a_profile_revolved_about_its_own_edge_on_the_axis_builds`
/// (`crates/engine/src/tests.rs`, #15647): a bulb (a base line, a side line, four three-point
/// arcs to a tip on the axis, the axis line back down) turned a whole turn about its own edge
/// on the axis: one closed body of 6 faces (the base disc, the side cylinder, one per arc),
/// `V = pi * loop integral of r^2 dz`, each arc's share in closed form. SolidCraft's three
/// ways of naming the axis (a line over the edge, the same as construction, the edge) are the
/// app's; here the axis is the region's own edge.
#[test]
fn a_profile_revolved_about_its_own_edge_on_the_axis_builds() {
    let arc = |a: [f64; 2], b: [f64; 2], c: [f64; 2]| {
        let d = 2.0 * (a[0] * (b[1] - c[1]) + b[0] * (c[1] - a[1]) + c[0] * (a[1] - b[1]));
        let sq = |p: [f64; 2]| p[0] * p[0] + p[1] * p[1];
        let cx = (sq(a) * (b[1] - c[1]) + sq(b) * (c[1] - a[1]) + sq(c) * (a[1] - b[1])) / d;
        let cz = (sq(a) * (c[0] - b[0]) + sq(b) * (a[0] - c[0]) + sq(c) * (b[0] - a[0])) / d;
        let r = (a[0] - cx).hypot(a[1] - cz);
        let at = |p: [f64; 2]| (p[1] - cz).atan2(p[0] - cx);
        let (ta, tb, tc) = (at(a), at(b), at(c));
        let ccw = (tc - ta).rem_euclid(TAU);
        let sweep = if (tb - ta).rem_euclid(TAU) < ccw {
            ccw
        } else {
            ccw - TAU
        };
        let f = |t: f64| {
            cx * cx * t.sin()
                + 2.0 * cx * r * (t / 2.0 + (2.0 * t).sin() / 4.0)
                + r * r * (t.sin() - t.sin().powi(3) / 3.0)
        };
        r * (f(ta + sweep) - f(ta))
    };
    let arcs = [
        [[10., 20.], [13., 31.], [20., 40.]],
        [[20., 40.], [21., 51.], [15., 60.]],
        [[15., 60.], [11., 67.], [5., 72.]],
        [[5., 72.], [2.5, 73.5], [0., 74.]],
    ];
    let want = PI * (100.0 * 20.0 + arcs.iter().map(|[a, b, c]| arc(*a, *b, *c)).sum::<f64>());
    let mut segs = vec![
        Segment::line(p2(0.0, 0.0), p2(10.0, 0.0)),
        Segment::line(p2(10.0, 0.0), p2(10.0, 20.0)),
    ];
    segs.extend(arcs.iter().map(|[a, b, c]| arc3(*a, *b, *c)));
    segs.push(Segment::line(p2(0.0, 74.0), p2(0.0, 0.0)));
    let b = turned(&region(segs, vec![]), &meridian(), Turn::Full).body;
    clean(&b, "bulb");
    assert_eq!(solids(&b), 1);
    assert_eq!(b.faces().len(), 6);
    let v = volume(&b);
    assert!(rel(v, want) < 1e-9, "{v} vs {want}");
}

/// SolidCraft `revolve_two_sides_130_and_40_builds_like_40_and_130`
/// (`crates/engine/src/tests.rs`, #20499): a circle on YZ turned about Z two-sided, 130 one way
/// and 40 the other, or 40 and 130: a 170 degree sector of a torus, `2 pi^2 R r^2 (170/360)`,
/// for the report's three circles. The pin's check refused it ("Bad Infinite Region").
#[test]
fn revolve_two_sides_130_and_40_builds_like_40_and_130() {
    for (centre, radius) in [([30.0, 0.0], 5.0), ([25.0, 10.0], 4.0), ([40.0, 10.0], 8.0)] {
        let pappus = 2.0 * PI * PI * centre[0] * radius * radius * 170.0 / 360.0;
        for (back, on) in [(130.0, 40.0), (40.0, 130.0)] {
            let r = region(circle(centre, radius), vec![]);
            let b = turned(&r, &yz(), partial(-back, on)).body;
            clean(&b, "torus sector");
            let v = volume(&b);
            assert!(
                rel(v, pappus) < 1e-9,
                "centre {centre:?} r {radius} {back}/{on}: {v} vs {pappus}"
            );
        }
    }
}

/// SolidCraft `revolve_two_sides_symmetric_and_to_object` (`crates/engine/src/tests.rs`): the
/// ring section 10..15 by 5 turned 90 degrees is a quarter of the whole ring's
/// `pi (15^2 - 10^2) 5`; two-sided 90 and 45 is 135/360 of it; symmetric 90 (45 each way) is a
/// quarter again, split evenly about the sketch plane. Its `to` a point a quarter turn round is
/// the app's way of asking for the same 90.
#[test]
fn revolve_two_sides_symmetric_and_to_object() {
    let ring = || region(rect([10.0, 0.0], [15.0, 5.0]), vec![]);
    let full = PI * (225.0 - 100.0) * 5.0;
    for (turn, share) in [
        (partial(0.0, 90.0), 0.25),
        (partial(-45.0, 90.0), 135.0 / 360.0),
        (partial(-45.0, 45.0), 0.25),
    ] {
        let b = turned(&ring(), &meridian(), turn).body;
        clean(&b, "ring sector");
        assert!(rel(volume(&b), full * share) < 1e-9, "{turn:?}");
    }
    // Symmetric: the meridian plane is y = 0 (the frame's z is -Y); the box runs as far
    // either side of it.
    let b = turned(&ring(), &meridian(), partial(-45.0, 45.0)).body;
    let [lo, hi] = bbox(&b);
    assert!((hi[1] + lo[1]).abs() < 1e-9, "{lo:?} {hi:?}");
    assert!((hi[1] - 15.0 * FRAC_1_SQRT_2).abs() < 1e-9, "{hi:?}");
}

/// The first moment of SolidCraft's profile for
/// `revolved_edge_almost_square_to_the_axis_reads_back`, `points` in its sketch's (x, y) with
/// the axis along x, as the region the revolve turns (radius y, height x).
fn about_x(points: &[[f64; 2]]) -> (Region, f64) {
    let segs = poly(points);
    let q = first_moment(&segs).abs();
    let swapped: Vec<[f64; 2]> = points.iter().map(|p| [p[1], p[0]]).collect();
    (region(poly(&swapped), vec![]), q)
}

/// SolidCraft `revolved_edge_almost_square_to_the_axis_reads_back`
/// (`crates/engine/src/tests.rs`, #17085): a profile edge almost square to the axis, rising
/// `dx` along it (1e-7, -1e-7, 1e-9, 1e-5 and the square control), turned a full turn and 90
/// degrees: each body checks and measures its Pappus volume, `theta * integral r dA`, worked
/// here on the profile (SolidCraft's figures are not used). Then a sketch fillet of 0.95 that
/// leaves 0.05 of an edge drawn `dx` off square: its arc is placed tangent to both lines and
/// the region's moment is worked on its lines and the arc.
#[test]
fn revolved_edge_almost_square_to_the_axis_reads_back() {
    for (turn, theta) in [(Turn::Full, TAU), (partial(0.0, 90.0), FRAC_PI_2)] {
        for dx in [0.0, 1e-7, 1e-9, -1e-7, 1e-5] {
            let pts = [
                [0.0, 0.0],
                [6.0, 0.0],
                [6.0, 1.0],
                [6.0 + dx, 1.01],
                [5.0, 2.5],
                [0.0, 1.0],
            ];
            let (r, q) = about_x(&pts);
            let b = turned(&r, &meridian(), turn).body;
            clean(&b, "almost square edge");
            let v = volume(&b);
            assert!(
                rel(v, theta * q) < 1e-9,
                "{turn:?} dx {dx:e}: {v} vs {}",
                theta * q
            );
        }
    }
    for dx in [0.0, 1e-5] {
        // The corner (6 + dx, 2) between l3 from (6, 1) and l4 on to (0, 2), rounded by 0.95.
        let (corner, a, b) = ([6.0 + dx, 2.0], [6.0, 1.0], [0.0, 2.0]);
        let unit = |p: [f64; 2]| {
            let (x, y) = (p[0] - corner[0], p[1] - corner[1]);
            let l = x.hypot(y);
            [x / l, y / l]
        };
        let (d1, d2) = (unit(a), unit(b));
        let half = (d1[0] * d2[0] + d1[1] * d2[1]).acos() / 2.0;
        let (t, s) = (0.95 / half.tan(), 0.95 / half.sin());
        let bis = unit([corner[0] + d1[0] + d2[0], corner[1] + d1[1] + d2[1]]);
        let t1 = [corner[0] + d1[0] * t, corner[1] + d1[1] * t];
        let t2 = [corner[0] + d2[0] * t, corner[1] + d2[1] * t];
        let c = [corner[0] + bis[0] * s, corner[1] + bis[1] * s];
        let p = |q: [f64; 2]| p2(q[0], q[1]);
        let sketch = vec![
            Segment::line(p2(0.0, 0.0), p2(6.0, 0.0)),
            Segment::line(p2(6.0, 0.0), p2(6.0, 1.0)),
            Segment::line(p2(6.0, 1.0), p(t1)),
            Segment::arc(p(c), p(t1), p(t2), Sense::Forward),
            Segment::line(p(t2), p2(0.0, 2.0)),
            Segment::line(p2(0.0, 2.0), p2(0.0, 0.0)),
        ];
        let q = first_moment(&sketch).abs();
        // The same region with its coordinates swapped (radius y, height x): the arc's sense
        // turns over with them.
        let sw = |q: scx_num::vector2d::Point2| p2(q.y, q.x);
        let swapped = sketch
            .iter()
            .map(|s| match *s {
                Segment::Line { start, end } => Segment::line(sw(start), sw(end)),
                Segment::Arc {
                    centre, start, end, ..
                } => Segment::arc(sw(centre), sw(start), sw(end), Sense::Reversed),
                _ => unreachable!(),
            })
            .collect();
        let body = turned(&region(swapped, vec![]), &meridian(), Turn::Full).body;
        clean(&body, "filleted");
        let v = volume(&body);
        assert!(
            rel(v, TAU * q) < 1e-9,
            "filleted dx {dx:e}: {v} vs {}",
            TAU * q
        );
    }
}

/// SolidCraft `revolved_planar_faces_come_out_whole` (`crates/engine/src/tests.rs`, #726): a
/// stepped profile turned a whole turn and 240 degrees makes each edge square to the axis one
/// whole flat face (SolidCraft swept each into two or three patches, so a pick on one took
/// part of it). The pick, the sketch on it and the extrude joined to it are the app's.
#[test]
fn revolved_planar_faces_come_out_whole() {
    let pts = [
        [8.0, 0.0],
        [30.0, 0.0],
        [30.0, 6.0],
        [18.0, 6.0],
        [18.0, 22.0],
        [8.0, 22.0],
    ];
    for (turn, caps) in [(Turn::Full, 0), (partial(0.0, 240.0), 2)] {
        let m = turned(&region(poly(&pts), vec![]), &meridian(), turn);
        clean(&m.body, "stepped ring");
        // Segments 0, 2 and 4 are square to the axis: one flat face each.
        for k in [0, 2, 4] {
            let Wall::Face(f) = m.faces.walls[0][k] else {
                panic!("{:?}", m.faces.walls)
            };
            assert!(matches!(
                m.body.face(f).unwrap().surface(),
                Surface::Plane(_)
            ));
        }
        let flat = m
            .body
            .faces()
            .filter(|f| matches!(f.surface(), Surface::Plane(_)))
            .count();
        assert_eq!(flat, 3 + caps, "{turn:?}");
        // Faces: 6 walls and the caps.
        assert_eq!(m.body.faces().len(), 6 + caps, "{turn:?}");
    }
}

/// SolidCraft `a_rectangle_revolved_about_its_own_edge_has_whole_flat_ends`
/// (`crates/engine/tests/unit/cmd/revolve_convention_tests.rs`, #10627): a 3 x 2 rectangle
/// turned a whole turn about its 2 mm edge is a cylinder of radius 3 and height 2: one
/// cylinder and two whole discs, `pi 3^2 2 = 18 pi`.
#[test]
fn a_rectangle_revolved_about_its_own_edge_has_whole_flat_ends() {
    let b = turned(
        &region(rect([0.0, 0.0], [3.0, 2.0]), vec![]),
        &xy(),
        Turn::Full,
    )
    .body;
    clean(&b, "disc");
    assert_eq!(b.faces().len(), 3, "a cylinder and two whole discs");
    let flat = b
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Plane(_)))
        .count();
    assert_eq!(flat, 2);
    assert!(rel(volume(&b), 18.0 * PI) < 1e-9);
}

/// SolidCraft `a_translated_split_half_disc_revolves_to_a_sphere`
/// (`crates/engine/tests/unit/cmd/revolve_convention_tests.rs`, #2667): a half disc of radius 7
/// drawn as two arcs about one centre, its diameter on an axis through (5, 8, 11) along Z:
/// the ball `4/3 pi 7^3`, area `4 pi 7^2`, its box 7 about the centre, which is its centroid.
#[test]
fn a_translated_split_half_disc_revolves_to_a_sphere() {
    let h = 7.0 * FRAC_1_SQRT_2;
    let segs = vec![
        Segment::line(p2(0.0, 7.0), p2(0.0, -7.0)),
        arc3([0.0, -7.0], [h, -h], [7.0, 0.0]),
        arc3([7.0, 0.0], [h, h], [0.0, 7.0]),
    ];
    // The sketch plane: origin (5, 8, 11), x along X, y along Z (its normal -Y).
    let f = frame([5.0, 8.0, 11.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    let b = turned(&region(segs, vec![]), &f, Turn::Full).body;
    clean(&b, "ball");
    assert_eq!(solids(&b), 1);
    let m = mass_of(&b);
    assert!(rel(m.volume, 4.0 * PI * 343.0 / 3.0) < 1e-9, "{}", m.volume);
    assert!(rel(m.area, 4.0 * PI * 49.0) < 1e-9, "{}", m.area);
    let c = centroid(&b);
    let [lo, hi] = bbox(&b);
    for (i, (want_lo, want_hi, want_c)) in [(-2.0, 12.0, 5.0), (1.0, 15.0, 8.0), (4.0, 18.0, 11.0)]
        .into_iter()
        .enumerate()
    {
        assert!((lo[i] - want_lo).abs() < 1e-6, "{lo:?}");
        assert!((hi[i] - want_hi).abs() < 1e-6, "{hi:?}");
        let got = [c.x, c.y, c.z][i];
        assert!((got - want_c).abs() < 1e-9, "{c:?}");
    }
}

/// The profile of `revolve_convention_tests.rs`: the rectangle x 2..4, y 0..10 on XY, turned
/// about Y. A turn about +Y right-handed carries +X towards -Z: angle `t` puts the radius at
/// `(cos t, 0, -sin t)`.
fn post_profile() -> Region {
    region(rect([2.0, 0.0], [4.0, 10.0]), vec![])
}

/// SolidCraft `two_sided_revolves_use_the_canonical_negative_and_positive_limits`
/// (`crates/engine/tests/unit/cmd/revolve_convention_tests.rs`): two-sided 60 and 30 is the
/// turn from -60 to 30 degrees: its box is x from 2 cos 60 = 1 to 4, z from -4 sin 30 = -2 to
/// 4 sin 60 = 2 sqrt 3; (3, 5, 0) inside, (0, 5, 3) outside; `V = pi (4^2 - 2^2) 10 / 4 =
/// 30 pi`. The axis-sign conventions are the app's: either sign gives this turn.
#[test]
fn two_sided_revolves_use_the_canonical_negative_and_positive_limits() {
    let b = turned(&post_profile(), &xy(), partial(-60.0, 30.0)).body;
    clean(&b, "two-sided");
    let [lo, hi] = bbox(&b);
    assert!((lo[0] - 1.0).abs() < 1e-9, "{lo:?}");
    assert!((hi[0] - 4.0).abs() < 1e-9, "{hi:?}");
    assert!((lo[2] + 2.0).abs() < 1e-9, "{lo:?}");
    assert!((hi[2] - 2.0 * 3f64.sqrt()).abs() < 1e-9, "{hi:?}");
    assert!(inside(&b, p3(3.0, 5.0, 0.0)));
    assert!(outside(&b, p3(0.0, 5.0, 3.0)));
    assert!(rel(volume(&b), 30.0 * PI) < 1e-9);
}

/// SolidCraft `one_sided_and_full_revolves_keep_the_existing_material`
/// (`crates/engine/tests/unit/cmd/revolve_convention_tests.rs`): a quarter turn holds the point
/// at 45 degrees on its side and not the one opposite; the whole turn holds both. Volumes
/// `30 pi` and `120 pi`. Which side "positive" names under each convention is the app's.
#[test]
fn one_sided_and_full_revolves_keep_the_existing_material() {
    let (near, far) = (
        p3(3.0 * FRAC_1_SQRT_2, 5.0, 3.0 * FRAC_1_SQRT_2),
        p3(-3.0 * FRAC_1_SQRT_2, 5.0, -3.0 * FRAC_1_SQRT_2),
    );
    for (turn, whole) in [(partial(-90.0, 0.0), false), (Turn::Full, true)] {
        let b = turned(&post_profile(), &xy(), turn).body;
        clean(&b, "one-sided");
        assert!(inside(&b, near), "{turn:?}");
        assert_eq!(inside(&b, far), whole, "{turn:?}");
        let want = if whole { 120.0 * PI } else { 30.0 * PI };
        assert!(rel(volume(&b), want) < 1e-9, "{turn:?}");
    }
}

/// SolidCraft `symmetric_revolve_preserves_a_translated_rotated_sketch_frame`
/// (`crates/engine/tests/unit/cmd/revolve_convention_tests.rs`): the rectangle (2, 0)..(4, 10)
/// on a sketch at (10, 20, 30) whose x is Z and y is X, turned symmetric 90 degrees about the
/// axis through its origin along -X: its box is (10, 20 - 2 sqrt 2, 30 + sqrt 2) to
/// (20, 20 + 2 sqrt 2, 34), (15, 20, 33) inside and (15, 23, 30) outside, `V = 30 pi`.
#[test]
fn symmetric_revolve_preserves_a_translated_rotated_sketch_frame() {
    // The revolve's frame: y along the axis (-X), x the sketch's x (Z); the sketch's
    // (u, v) is (u, -v) in it.
    let f = frame([10.0, 20.0, 30.0], [0.0, -1.0, 0.0], [0.0, 0.0, 1.0]);
    let b = turned(
        &region(rect([2.0, -10.0], [4.0, 0.0]), vec![]),
        &f,
        partial(-45.0, 45.0),
    )
    .body;
    clean(&b, "symmetric");
    let [lo, hi] = bbox(&b);
    let (want_lo, want_hi) = (
        [10.0, 20.0 - 2.0 * SQRT_2, 30.0 + SQRT_2],
        [20.0, 20.0 + 2.0 * SQRT_2, 34.0],
    );
    for i in 0..3 {
        assert!((lo[i] - want_lo[i]).abs() < 1e-9, "{lo:?}");
        assert!((hi[i] - want_hi[i]).abs() < 1e-9, "{hi:?}");
    }
    assert!(inside(&b, p3(15.0, 20.0, 33.0)));
    assert!(outside(&b, p3(15.0, 23.0, 30.0)));
    assert!(rel(volume(&b), 30.0 * PI) < 1e-9);
}

/// SolidCraft `centered_coplanar_cut_uses_the_actual_angular_interval`
/// (`crates/engine/tests/unit/cmd/revolve_convention_tests.rs`): the profile turned symmetric
/// 90 degrees cut from the 2 x 10 x 8 stock at x 2..4, z -4..4. The sector's inner arc
/// touches the stock's face x = 2 at angle 0; the cut removes
/// `10 * integral over [-pi/4, pi/4] of (16 - 4 sec^2 t) / 2 dt = 40 pi - 40` and leaves two
/// equal pieces, `200 - 40 pi` in all, (3, 5, +-3.5) inside them and (3, 5, 0) not.
#[test]
fn centered_coplanar_cut_uses_the_actual_angular_interval() {
    let stock = block([2.0, 0.0, -4.0], [2.0, 10.0, 8.0]);
    let tool = turned(&post_profile(), &xy(), partial(-45.0, 45.0)).body;
    let cut = op(&stock, &tool, BooleanOp::Subtract);
    clean(&cut, "cut stock");
    assert_eq!(solids(&cut), 2);
    let want = 200.0 - 40.0 * PI;
    // The sector touches the stock's face x = 4 along a line (its outer arc tangent there).
    assert!(rel(volume(&cut), want) < 1e-7, "{}", volume(&cut));
    assert!(!inside(&cut, p3(3.0, 5.0, 0.0)));
    assert!(inside(&cut, p3(3.0, 5.0, 3.5)));
    assert!(inside(&cut, p3(3.0, 5.0, -3.5)));
}

/// SolidCraft `revolve_to_a_cylinder_follows_it` (`crates/engine/src/extent_tests.rs`) and
/// `curved_targets_keep_only_the_material_before_the_post_for_both_axis_signs`
/// (`crates/engine/tests/unit/cmd/revolve_convention_tests.rs`): the ring section 10..15 by 5
/// turned about Z up to a post of radius 4 standing 14 from the axis a quarter turn round.
/// The app finds the turn; its closed form is where the end cap's plane touches the post,
/// `14 cos t = 4`, `t = acos(2/7) ~ 73.4 degrees` (between 60 and 90, short of the post's
/// centre), the touch at `sqrt(14^2 - 4^2) ~ 13.4` along the radius, inside the section. The
/// ring touches the post and does not overlap it.
#[test]
fn revolve_to_a_cylinder_follows_it() {
    let post = cylinder([0.0, 14.0, -5.0], 4.0, 15.0);
    let t = (2.0_f64 / 7.0).acos();
    let ring = region(rect([10.0, 0.0], [15.0, 5.0]), vec![]);
    let arc = turned(&ring, &meridian(), Turn::Partial { from: 0.0, to: t }).body;
    clean(&arc, "ring to the post");
    let full = PI * (225.0 - 100.0) * 5.0;
    assert!(rel(volume(&arc), full * t / TAU) < 1e-9);
    // Its end touches the post: in front of the post's centre, (12 cos 30, 12 sin 30) inside
    // the ring, (-12 cos 30, 12 sin 30) and (12 cos 30, -12 sin 30) not.
    let (c, s) = (12.0 * (PI / 6.0).cos(), 12.0 * (PI / 6.0).sin());
    assert!(inside(&arc, p3(c, s, 2.5)));
    assert!(outside(&arc, p3(-c, s, 2.5)));
    assert!(outside(&arc, p3(c, -s, 2.5)));
    let overlap = with_cx(|cx| scx_boolean::boolean(&arc, &post, BooleanOp::Intersect, cx))
        .unwrap_or_else(|e| panic!("touch: {e:?}"))
        .body;
    let v = if overlap.faces().len() == 0 {
        0.0
    } else {
        volume(&overlap)
    };
    assert!(v < 1e-9, "overlap {v}");
}

/// SolidCraft `a_hole_from_a_revolved_rings_flat_side_opens_it`
/// (`crates/engine/tests/unit/exact_tool_tests.rs`, the reference case `60-pipe-flange`): a
/// ring turned from the rectangle 25..75 by 16, its underside in the plane z = 0, and a hole
/// of radius 7 at x = 60 cut up from that plane: the tool's bottom lies in the ring's flat
/// underside and the hole opens it, no film left. Area
/// `2 pi (75^2 - 25^2 - 7^2) + 2 pi (75 + 25 + 7) 16`, volume `pi (75^2 - 25^2 - 7^2) 16`.
#[test]
fn a_hole_from_a_revolved_rings_flat_side_opens_it() {
    let ring = turned(
        &region(rect([25.0, 0.0], [75.0, 16.0]), vec![]),
        &meridian(),
        Turn::Full,
    )
    .body;
    let tool = cylinder([60.0, 0.0, 0.0], 7.0, 40.0);
    let cut = op(&ring, &tool, BooleanOp::Subtract);
    clean(&cut, "ring with a hole");
    let m = mass_of(&cut);
    let flat = 75.0 * 75.0 - 25.0 * 25.0 - 7.0 * 7.0;
    let area = 2.0 * PI * flat + 2.0 * PI * (75.0 + 25.0 + 7.0) * 16.0;
    assert!(rel(m.area, area) < 1e-9, "area {} vs {area}", m.area);
    assert!(rel(m.volume, PI * flat * 16.0) < 1e-9, "{}", m.volume);
    assert!(!inside(&cut, p3(60.0, 0.0, 8.0)), "the hole is not cut");
    assert!(!inside(&cut, p3(60.0, 0.0, 1e-3)), "a film is left");
}

/// SolidCraft `revolving_a_ring_without_profiles_keeps_the_hole` and
/// `an_explicit_all_still_fills_the_disc`
/// (`crates/engine/tests/unit/cmd/ring_default_tests.rs`, #14395): a ring of radii 10 and 5
/// centred 30 from the axis turns to a hollow torus, `pi (10^2 - 5^2) 2 pi 30`; the whole disc
/// (the app's `profiles: all`) to the solid one, `pi 10^2 2 pi 30`. Which loops a sketch's
/// profiles take is the app's.
#[test]
fn revolving_a_ring_keeps_the_hole() {
    let hole = vec![Segment::circle(p2(30.0, 0.0), 5.0, Sense::Reversed)];
    for (holes, want) in [
        (vec![hole], PI * 75.0 * TAU * 30.0),
        (vec![], PI * 100.0 * TAU * 30.0),
    ] {
        let b = turned(
            &region(circle([30.0, 0.0], 10.0), holes),
            &meridian(),
            Turn::Full,
        )
        .body;
        clean(&b, "torus");
        assert!(rel(volume(&b), want) < 1e-9, "{} vs {want}", volume(&b));
    }
}

/// SolidCraft `point_targets_use_each_profiles_canonical_axis_for_both_axis_signs`
/// (`crates/engine/tests/unit/cmd/revolve_convention_tests.rs`), its kernel part: two profiles
/// either side of the axis are two regions, each turned a quarter turn toward the point
/// (0, 5, 3): the one at +x from -90 to 0 degrees about Y, the one at -x (in a frame whose x is
/// -X) from 0 to 90. Each holds the point at 45 degrees on its own side and not the others;
/// `30 pi` each. Which axis sign each profile takes is the app's.
#[test]
fn point_targets_use_each_profiles_canonical_axis_for_both_axis_signs() {
    let plus = turned(&post_profile(), &xy(), partial(-90.0, 0.0)).body;
    // The other profile's own frame: x along -X (its radius), y along Y.
    let minus = turned(
        &post_profile(),
        &frame([0.0; 3], [0.0, 0.0, -1.0], [-1.0, 0.0, 0.0]),
        partial(0.0, 90.0),
    )
    .body;
    let r = 3.0 * FRAC_1_SQRT_2;
    for (b, x) in [(&plus, r), (&minus, -r)] {
        clean(b, "quarter");
        assert!(rel(volume(b), 30.0 * PI) < 1e-9);
        assert!(inside(b, p3(x, 5.0, r)), "{x}");
        assert!(outside(b, p3(x, 5.0, -r)), "{x}");
        assert!(outside(b, p3(-x, 5.0, r)), "{x}");
    }
}

/// The cubic through `pts` (a C1 Catmull-Rom by chord length, one Bezier per span, the end
/// tangents one-sided), as the app's fit spline is a cubic through its fit points.
fn through(pts: &[[f64; 2]]) -> Vec<Segment> {
    let n = pts.len();
    let d = |a: [f64; 2], b: [f64; 2]| (b[0] - a[0]).hypot(b[1] - a[1]);
    let tangent = |i: usize| {
        let (a, b) = (pts[i.saturating_sub(1)], pts[(i + 1).min(n - 1)]);
        let l = d(a, b);
        [(b[0] - a[0]) / l, (b[1] - a[1]) / l]
    };
    (0..n - 1)
        .map(|i| {
            let (a, b) = (pts[i], pts[i + 1]);
            let (ta, tb, h) = (tangent(i), tangent(i + 1), d(a, b) / 3.0);
            Segment::cubic(
                p2(a[0], a[1]),
                p2(a[0] + ta[0] * h, a[1] + ta[1] * h),
                p2(b[0] - tb[0] * h, b[1] - tb[1] * h),
                p2(b[0], b[1]),
            )
        })
        .collect()
}

/// SolidCraft `a_fit_spline_profile_with_an_out_of_line_point_revolves`
/// (`crates/engine/tests/unit/cmd/revolve_convention_tests.rs`, #11830): a cubic through 12
/// points of the ellipse quadrant a = 100 (along X), b = 80, closed by two lines through the
/// origin, turned 90 degrees about X: a quarter of the half spheroid, `(pi / 6) 100 80^2`,
/// within 0.1 %; with the second point out of line (y 33.8 for 11.4) the body still checks,
/// a little larger, within 1 % (the pin's check refused it, `Bad NonMonotonic CPts`). The
/// app's fit spline is its own cubic; a smooth cubic through the points meets these bounds.
#[test]
fn a_fit_spline_profile_with_an_out_of_line_point_revolves() {
    let spheroid = PI / 6.0 * 100.0 * 80.0 * 80.0;
    let tail = [
        [95.9493, 22.5386],
        [90.9632, 33.2332],
        [84.1254, 43.2513],
        [75.575, 52.3889],
        [65.4861, 60.46],
        [54.0641, 67.3003],
        [41.5415, 72.7706],
        [28.1733, 76.7594],
        [14.2315, 79.1857],
        [0.0, 80.0],
    ];
    // The revolve's frame: its x (the radius) along Y, its y (the axis) along X.
    let about = frame([0.0; 3], [0.0, 0.0, -1.0], [0.0, 1.0, 0.0]);
    let mut volumes = Vec::new();
    for second in [11.3852, 33.8079] {
        let mut pts = vec![[100.0, 0.0], [98.9821, second]];
        pts.extend(tail);
        let swapped: Vec<[f64; 2]> = pts.iter().map(|p| [p[1], p[0]]).collect();
        let mut segs = through(&swapped);
        segs.push(Segment::line(p2(80.0, 0.0), p2(0.0, 0.0)));
        segs.push(Segment::line(p2(0.0, 0.0), p2(0.0, 100.0)));
        let b = turned(&region(segs, vec![]), &about, partial(0.0, 90.0)).body;
        clean(&b, "spheroid quarter");
        volumes.push(volume(&b));
    }
    let (control, bumped) = (volumes[0], volumes[1]);
    assert!(
        rel(control, spheroid) < 1e-3,
        "control {control} vs {spheroid}"
    );
    assert!(
        bumped > control && rel(bumped, spheroid) < 1e-2,
        "{bumped} vs control {control}"
    );
}
