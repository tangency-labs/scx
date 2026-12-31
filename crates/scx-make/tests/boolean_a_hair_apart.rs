// Written for solidcorex. Apache-2.0.
//! Booleans of two bodies whose faces run a hair apart, where solidcore lost a piece and said
//! nothing: each asked for the volume worked out without the kernel, in both proof modes. The
//! hairs are its reports' own (its #38341, #38237, #39469, #39477, #38196, #37619, #39646 and
//! #39604).
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]
// The operands' geometry and the integrals the tests check against, not code under test.
#![allow(clippy::disallowed_methods)]

use core::f64::consts::{FRAC_PI_2, PI};

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_make::loft::{Loft, LoftRules, Section, loft};
use scx_make::{Made, Span, Turn, block, cylinder, extrude, polyhedron, revolve, sphere, torus};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_testkit::relations::walls_from_afar;

use BooleanOp::{Intersect, Subtract, Union};

const Z: [f64; 3] = [0.0, 0.0, 1.0];
const X: [f64; 3] = [1.0, 0.0, 0.0];

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    let v = |a: [f64; 3]| Vec3::new(a[0], a[1], a[2]);
    Frame::new(Point3::ORIGIN + v(o), v(z), v(x)).unwrap()
}

fn under<R>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let (doc, stop) = (Document::default(), Stop::new());
    let settings = Settings::new().with_proofs(proofs);
    f(&mut Cx::new(
        &doc,
        &settings,
        &mut Scratch::new(),
        &stop,
        &NoTrace,
    ))
}

fn made<X, E: core::fmt::Debug>(f: impl FnOnce(&mut Cx<'_>) -> Result<Made<X>, E>) -> Brep {
    under(Proofs::Prove, |cx| f(cx).unwrap().body)
}

fn rod(f: &Frame, radius: f64, length: f64) -> Brep {
    made(|cx| cylinder(f, mm(radius), mm(length), cx))
}

fn box_on(f: &Frame, size: [f64; 3]) -> Brep {
    made(|cx| block(f, size.map(mm), cx))
}

fn outline(p: &[[f64; 2]]) -> Vec<Segment> {
    let at = |i: usize| Point2::new(p[i % p.len()][0], p[i % p.len()][1]);
    (0..p.len())
        .map(|i| Segment::line(at(i), at(i + 1)))
        .collect()
}

fn prism(p: &[[f64; 2]], z: f64, height: f64) -> Brep {
    let region = Region::new(outline(p), vec![], Document::default().resolution()).unwrap();
    let f = frame([0.0, 0.0, z], Z, X);
    made(|cx| extrude(&region, &f, Span::new(mm(0.0), mm(height)), cx))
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

/// `a op b` in both modes: a solid of `want` within `tol` in `lumps` pieces, with no finding.
fn holds(what: &str, a: &Brep, b: &Brep, op: BooleanOp, (want, tol): (f64, f64), lumps: usize) {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let at = format!("{what}, {op:?}, {proofs:?}");
        let body = under(proofs, |cx| boolean(a, b, op, cx))
            .unwrap_or_else(|e| panic!("{at}: {e:?}"))
            .body;
        let got = volume(&body);
        assert!((got - want).abs() <= tol, "{at}: {got} for {want}");
        let solids = body.regions().filter(|r| r.is_solid()).count();
        assert_eq!(solids, lumps, "{at}");
        let report = under(proofs, |cx| scx_check::check(&body, cx, Scope::Full)).unwrap();
        assert!(
            report.list.is_empty() && report.class == Class::Solid,
            "{at}: {:?}",
            report.list
        );
    }
}

/// Two parallel rods of radius 450 and height 1390 that overlap by 1e-6 or 2e-4, their seams
/// on the line where they touch, are both in their union: the common part is under
/// `2e-4 * 0.6 * 1390`.
#[test]
fn two_rods_that_barely_overlap_are_both_in_their_union() {
    let one = PI * 450.0 * 450.0 * 1390.0;
    let a = rod(&frame([0.0; 3], Z, X), 450.0, 1390.0);
    for over in [1e-6, 2e-4] {
        let f = frame([900.0 - over, 0.0, 0.0], Z, [-1.0, 0.0, 0.0]);
        let b = rod(&f, 450.0, 1390.0);
        let solids = if over < 1e-5 { 2 } else { 1 };
        holds(
            &format!("{over:e}"),
            &a,
            &b,
            Union,
            (2.0 * one, 0.2),
            solids,
        );
    }
}

/// Four rods of radius 2 and length 20, their level axes half a degree from one to the next
/// and their heights a few 1e-6 apart, joined in turn. At each height the rods cut rectangles;
/// the area of their union integrated over the height gives the volumes.
#[test]
fn four_rods_half_a_degree_apart_join_in_turn_whole() {
    let rods = [
        (
            [-1.567_280_050_326, 14.911_673_600_635, 24.089_991_141_276],
            6.0_f64,
        ),
        (
            [-1.697_515_297_432, 14.898_900_552_125, 24.089_993_598_527],
            6.5,
        ),
        (
            [-1.827_613_421_163, 14.884_716_838_370, 24.089_995_486_012],
            7.0,
        ),
        (
            [-1.957_561_707_108, 14.869_157_387_677, 24.089_996_906_221],
            7.5,
        ),
    ]
    .map(|(o, deg)| {
        let (s, c) = deg.to_radians().sin_cos();
        rod(&frame(o, [-c, -s, 0.0], [s, -c, 0.0]), 2.0, 20.0)
    });
    let mut joined = rods[0].clone();
    for (r, want) in rods[1..]
        .iter()
        .zip([259.784_425, 268.263_178, 276.761_183])
    {
        holds("rods", &joined, r, Union, (want, 3e-4), 1);
        joined = under(Proofs::Prove, |cx| boolean(&joined, r, Union, cx))
            .unwrap()
            .body;
    }
}

/// Two of these rods with the seams of both at the top, where their walls run a hair apart either
/// side of the crossing: the seam of the lower rod dips into the higher one by their distance, and
/// that of the higher passes over the lower. The solid is the one the rods give with their seams
/// at the side.
#[test]
fn rods_crossing_a_hair_apart_join_wherever_their_seams_are() {
    // the turn, the higher rod's height, and the union by the integral of the test above
    for (deg, up, want) in [
        (0.1_f64, 2.5e-6, 252.043_778_349),
        (2.0, 1e-7, 265.510_506_611),
        (2.0, 9e-6, 265.510_506_720),
        (30.0, 9e-6, 417.321_491_250),
    ] {
        let (s, c) = deg.to_radians().sin_cos();
        for [p, q] in [
            [0.0_f64, 0.0],
            [0.0, 90.0],
            [180.0, 180.0],
            [0.05, 0.0],
            [90.0, 90.0],
        ] {
            let [(ps, pc), (qs, qc)] = [p, q].map(|x| x.to_radians().sin_cos());
            let low = rod(&frame([-10.0, 0.0, 0.0], X, [0.0, ps, pc]), 2.0, 20.0);
            let at = [-10.0 * c, -10.0 * s, up];
            let high = rod(&frame(at, [c, s, 0.0], [-s * qs, c * qs, qc]), 2.0, 20.0);
            let what = format!("{deg} {up:e} {p} {q}");
            holds(&what, &low, &high, Union, (want, 1e-6), 1);
            holds(&what, &high, &low, Union, (want, 1e-6), 1);
        }
    }
}

/// Two rods of radius 2 square to each other, their axes 2.5e-6 apart, so that the upright one's seam
/// passes the other's wall that far inside it or outside. The frames of the walls stand up to 2^19 down
/// their axes: the same rods, and the same solid. The seam inside is cut at `sqrt(d (4 - d))` either
/// side of the crossing, the one outside nowhere. The common part of two such rods is `16 r^3 / 3` less
/// a term of the square of the distance.
#[test]
fn rods_crossing_a_hair_apart_join_wherever_their_frames_stand() {
    let both = 16.0 / 3.0 * 8.0;
    let sum = 4.0 * PI * 30.0;
    let d = 2.5e-6_f64;
    let deep = (d * (4.0 - d)).sqrt();
    for (off, cuts) in [(d, vec![-deep, deep]), (-d, vec![])] {
        let up = rod(&frame([0.0, 0.0, -5.0], Z, [0.0, 1.0, 0.0]), 2.0, 10.0);
        let level = rod(&frame([-10.0, off, 0.0], X, Z), 2.0, 20.0);
        for by in [16_384.0, 131_072.0, 524_288.0] {
            for afar in [[by, 0.0], [0.0, by], [-by, by]] {
                let a = walls_from_afar(&up, afar[0]).unwrap();
                let b = walls_from_afar(&level, afar[1]).unwrap();
                for (x, y, op, want) in [
                    (&a, &b, Union, sum - both),
                    (&b, &a, Union, sum - both),
                    (&a, &b, Intersect, both),
                    (&b, &a, Intersect, both),
                ] {
                    let at = format!("{off:e} {afar:?} {op:?}");
                    if by < 1e5 {
                        holds(&at, x, y, op, (want, 1e-6), 1);
                    }
                    for proofs in [Proofs::Prove, Proofs::Sample] {
                        let body = under(proofs, |cx| boolean(x, y, op, cx))
                            .unwrap_or_else(|e| panic!("{at}: {e:?}"))
                            .body;
                        let got = volume(&body);
                        assert!((got - want).abs() < 1e-6, "{at}: {got}");
                        let by_the_crossing = Point3::new(0.0, 2.0, 0.0);
                        let mut on: Vec<f64> = body
                            .vertices()
                            .map(scx_brep::Vertex::point)
                            .filter(|p| p.distance(by_the_crossing) < 0.05)
                            .map(|p| p.z)
                            .collect();
                        on.sort_by(f64::total_cmp);
                        // The common part keeps no seam across its neck, and one corner at most.
                        let whole = op == Intersect || on.len() == cuts.len();
                        let placed = on.iter().all(|z| cuts.iter().any(|c| (z - c).abs() < 5e-6));
                        assert!(whole && placed, "{at}: {on:?} for {cuts:?}");
                    }
                }
            }
        }
    }
}

/// A block 39 x 37 x 5 turned in the plane and a bar 15 wide across it, all corners typed to
/// four decimals, so that the bar's end stops within 1e-4 of the far side: the cut leaves the
/// pieces either side of the bar, 4440, and the common part is 2775.
#[test]
fn a_bar_to_a_blocks_far_side_loses_no_piece() {
    let block = [
        [0.0, 0.0],
        [38.4075, 6.7723],
        [31.9825, 43.2102],
        [-6.425, 36.4379],
    ];
    let bar = [
        [20.0435, 1.5033],
        [34.8156, 4.1081],
        [28.0433, 42.5156],
        [13.2712, 39.9109],
    ];
    let (a, b) = (prism(&block, 0.0, 5.0), prism(&bar, -1.0, 7.0));
    holds("bar", &a, &b, Intersect, (2775.0, 0.05), 1);
    holds("bar", &a, &b, Subtract, (4440.0, 0.05), 2);
}

/// A tube with both rims of its bore rounded and a box whose side runs 1.7e-7 short of the
/// bore's wall, or 1.5e-7 past it. The volumes are the integrals of the exact sections.
#[test]
fn a_box_side_along_a_rounded_bore_keeps_both_pieces() {
    let tube = |outer: f64, bore: f64, round: f64, h: f64| {
        let p = Point2::new;
        let arc = |c: Point2, a: Point2, b: Point2| Segment::arc(c, a, b, Sense::Forward);
        let (i, m) = (bore + round, h - round);
        let segs = vec![
            Segment::line(p(i, 0.0), p(outer, 0.0)),
            Segment::line(p(outer, 0.0), p(outer, h)),
            Segment::line(p(outer, h), p(i, h)),
            arc(p(i, m), p(i, h), p(bore, m)),
            Segment::line(p(bore, m), p(bore, round)),
            arc(p(i, round), p(bore, round), p(i, 0.0)),
        ];
        let region = Region::new(segs, vec![], Document::default().resolution()).unwrap();
        // the profile's x is the radius and its y the height, turned about y
        let f = frame([0.0; 3], [0.0, -1.0, 0.0], X);
        made(|cx| revolve(&region, &f, Turn::Full, cx))
    };
    let a = tube(13.982_509_917_284_993, 7.5, 0.3, 20.0);
    let (c, s) = (0.571_240_404_195_847_3, 0.820_782_797_464_813_4);
    let (x0, x1, y0, y1) = (
        -8.582_824_307_141_88,
        10.104_739_546_618_422,
        3.102_423_138_174_552_6,
        7.499_999_828_891_064,
    );
    let f = frame([x0 * c + y0 * s, y0 * c - x0 * s, -1.0], Z, [c, -s, 0.0]);
    let b = box_on(&f, [x1 - x0, y1 - y0, 10.092_232_172_290_965]);
    holds("short", &a, &b, Intersect, (354.256_211_008, 1e-6), 2);
    let a = tube(19.066_755_071_155_64, 12.0, 1.541, 27.5);
    let (x0, y0) = (-6.417_227_076_070_317, 8.696_142_507_294_066);
    let size = [
        10.764_743_664_234_437 - x0,
        12.000_000_151_942_773 - y0,
        11.786_222_626_079_83,
    ];
    let b = box_on(&frame([x0, y0, 16.713_777_373_920_17], Z, X), size);
    holds("past", &a, &b, Intersect, (216.818_147_621, 1e-6), 1);
    holds("past", &a, &b, Subtract, (18_671.123_700_403, 1e-6), 1);
}

/// Two sides leaning over a rod of radius 4.5 and length 8 whose wall just leaves both: from
/// 0.00033 past the first to 0.00052 short of it, and from 0.00056 short of the second to
/// 0.00024 past it. The common part, 239.26466, is the sum over 20 000 slices along the rod of
/// the convex polygon the sides cut within the disc; the rod alone is 508.938.
#[test]
fn a_rod_leaving_two_leaning_sides_in_slivers_meets_the_block_in_their_common_part() {
    // a x + b y + c z <= d
    let sides = [
        [-0.99812, -0.0561, -0.02475, 1.3166],
        [0.99538, 0.0532, -0.07997, 4.7812],
    ];
    // the corner on a leaning side at a height and a y
    let corner = |i: usize| {
        let [a, b, c, d] = sides[i & 1];
        let (y, z) = ([2.0, 9.5][i >> 1 & 1], [8.5, 27.52][i >> 2]);
        Point3::new((d - b * y - c * z) / a, y, z)
    };
    let corners: Vec<Point3> = (0..8).map(corner).collect();
    let rings = [
        [0, 2, 3, 1],
        [4, 5, 7, 6],
        [0, 1, 5, 4],
        [2, 6, 7, 3],
        [0, 4, 6, 2],
        [1, 3, 7, 5],
    ];
    let block = made(|cx| polyhedron(&corners, &rings, cx));
    let axis = [-0.05545, 1.0, -0.02618];
    let common = 239.264_66;
    let whole = PI * 4.5 * 4.5 * 8.0;
    for x in [[1.0, 0.05545, 0.0], [0.2, 0.0, 1.0]] {
        let b = rod(&frame([2.392, 2.0057, 27.5982], axis, x), 4.5, 8.0);
        let both = volume(&block) + whole - common;
        holds("rod", &block, &b, Intersect, (common, 1e-4), 1);
        holds("rod", &block, &b, Union, (both, 1e-4), 1);
        holds("rod", &b, &block, Subtract, (whole - common, 1e-4), 1);
    }
}

/// A block with a leg on it twisted by 5 degrees, cut by a box whose front stands 5e-6 inside
/// the block's back edge, the foot of the leg's back face: the wedge of the leg behind the
/// front goes. Its volume is the integral over the height of the leg's section, clipped.
#[test]
fn a_box_a_hair_inside_a_twisted_legs_foot_takes_the_wedge() {
    let base = [
        [0.0, 0.0],
        [40.0, 0.0],
        [40.0, 19.0],
        [30.0, 20.0],
        [10.0, 20.0],
        [0.0, 19.0],
    ];
    let foot = [[5.0, 0.0], [35.0, 0.0], [35.0, 20.0], [5.0, 20.0]];
    let top = [
        [4.185_522_101, 1.345_389_16],
        [34.071_363_044, -1.269_283_122],
        [35.814_477_899, 18.654_610_84],
        [5.928_636_956, 21.269_283_122],
    ];
    let at = |z: f64| frame([0.0, 0.0, z], Z, X);
    let sections = [
        Section::new(at(10.0), outline(&foot)),
        Section::new(at(30.0), outline(&top)),
    ];
    let leg = made(|cx| loft(&sections, &Loft::new(LoftRules::as_saved()), cx));
    let base = prism(&base, 0.0, 10.0);
    let body = under(Proofs::Prove, |cx| boolean(&base, &leg, Union, cx))
        .unwrap()
        .body;
    let whole = volume(&body);
    let b = box_on(&frame([10.0, 20.0 - 5e-6, 10.0], Z, X), [20.0, 8.0, 25.0]);
    holds("leg", &body, &b, Subtract, (whole - 44.990_792, 1e-4), 1);
    // Past the back edge's ends, where the block slants off the leg's foot by 1 in 10, the box's
    // edge crosses that slant within 1e-4 of the corner while it still lies along the foot.
    for (back, wedge) in [(2e-6, 64.467_972), (5e-6, 64.468_692), (9.9e-6, 64.469_868)] {
        let b = box_on(&frame([8.0, 20.0 - back, 10.0], Z, X), [24.0, 8.0, 25.0]);
        holds(
            &format!("{back:e}"),
            &body,
            &b,
            Subtract,
            (whole - wedge, 1e-4),
            1,
        );
    }
}

/// A ring touching the ball round it from inside all along its outer equator, but for the
/// ball's centre 0.01 off its axis: on the far side a sliver of the ring, 5.382293, stands out
/// of the ball. It is the integral of `(rt^2 - rb^2) / 2` over the angle and the height.
#[test]
fn a_ring_a_hair_off_the_ball_round_it_keeps_its_sliver() {
    let ring = made(|cx| torus(&frame([0.0; 3], Z, X), mm(150.0), mm(50.0), cx));
    let ball = made(|cx| sphere(&frame([0.01, 0.0, 0.0], Z, X), mm(200.0), cx));
    let whole = 2.0 * PI * PI * 150.0 * 50.0 * 50.0;
    let (v, sliver) = (4.0 / 3.0 * PI * 8e6, 5.382_293);
    holds("ring", &ball, &ring, Intersect, (whole - sliver, 1e-4), 1);
    holds(
        "ring",
        &ball,
        &ring,
        Subtract,
        (v - whole + sliver, 1e-4),
        1,
    );
    holds("ring", &ball, &ring, Union, (v + sliver, 1e-4), 1);
    holds("ring", &ring, &ball, Subtract, (sliver, 1e-6), 1);
}

/// A quarter of a rod whose arcs end a hair past or short of a quarter turn, cut by a slab
/// that keeps those ends: the slab's part has its closed form.
#[test]
fn a_quarter_rod_ending_a_hair_off_its_quarter_is_cut_whole() {
    let (r, h, x): (f64, f64, f64) = (8.37, 13.73, 5.23);
    let area = 0.5 * (x * (r * r - x * x).sqrt() + r * r * (x / r).asin());
    for off in [0.0, 2e-9, -2e-9, 1e-7] {
        let (s, c) = (FRAC_PI_2 + off).sin_cos();
        let (o, a, b) = (
            Point2::new(0.0, 0.0),
            Point2::new(r, 0.0),
            Point2::new(r * c, r * s),
        );
        let segs = vec![
            Segment::line(o, a),
            Segment::arc(o, a, b, Sense::Forward),
            Segment::line(b, o),
        ];
        let region = Region::new(segs, vec![], Document::default().resolution()).unwrap();
        let f = frame([0.0; 3], Z, X);
        let part = made(|cx| extrude(&region, &f, Span::new(mm(0.0), mm(h)), cx));
        let slab = box_on(
            &frame([-1.91, -1.91, -2.61], Z, X),
            [1.91 + x, 21.43, 29.77],
        );
        let what = format!("{off:e}");
        holds(&what, &part, &slab, Intersect, (area * h, 1e-4), 1);
    }
}
