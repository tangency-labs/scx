// Written for solidcorex. Apache-2.0.
//! SolidCraft's kernel-geometry tests of repin-c30 on a shell of a shelled part and on faces
//! moved onto each other (row PF7810). Every expected value is a closed form worked out here.
#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, Tool, boolean, split};
use scx_brep::op::{NotHonoured, WarningKind};
use scx_brep::{Brep, Document, FaceId, RegionId};
use scx_make::{Span, extrude_sheet};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_offset::{Join, OffsetError, offset_faces, offset_sheets, shell};
use scx_planar::{Polycurve, Segment};

use crate::sc_b11::{block, cut, face_at, frame, mm, rel, sound, vol, with_cx};

fn united(a: &Brep, b: &Brep) -> Brep {
    with_cx(|cx| boolean(a, b, BooleanOp::Union, cx))
        .unwrap()
        .body
}

/// `b` shelled open at `open`, its wall `t` outward, inward where negative.
fn walled(b: &Brep, open: FaceId, t: f64) -> Result<Brep, OffsetError> {
    with_cx(|cx| shell(b, &[open], mm(t), Join::Extend, cx)).map(|d| d.body)
}

/// The 100 x 100 x 30 box shelled 3 with its top open, a 25.5 x 25.5 pillar on its floor from
/// z = 3 to 28.
fn part() -> Brep {
    let b = block([-50.0, -50.0, 0.0], [100.0, 100.0, 30.0]);
    let tray = walled(&b, face_at(&b, [0.0, 0.0, 30.0]), -3.0).unwrap();
    united(&tray, &block([-12.75, -12.75, 3.0], [25.5, 25.5, 25.0]))
}

/// The solids' volumes, ascending.
fn volumes(b: &Brep) -> Vec<f64> {
    use scx_num::budget::{Budget, Stop};
    let mut v: Vec<f64> = b
        .regions()
        .filter(|r| r.is_solid())
        .map(|r| {
            r.shells()
                .map(|s| {
                    let e = scx_mass::enclose_shell(
                        b,
                        s.id(),
                        1e-4,
                        &mut Budget::unlimited(),
                        &Stop::new(),
                    )
                    .unwrap();
                    0.5 * (e.lo + e.hi)
                })
                .sum()
        })
        .collect();
    v.sort_by(f64::total_cmp);
    v
}

/// SolidCraft's `a_second_shell_both_ways_builds_or_names_the_wall_that_fits`
/// (`crates/engine/tests/shell_regressions.rs`, #36742, #14741). The pillar shelled 2 with its top
/// open is hollow 21.5 x 21.5 from z = 2. Opened at the ring left of its top, a wall 0.5 out and
/// one 0.5 in: the body grown is `101^2 31 - 93^2 27 + 26.5^2 24.5 - 20.5^2 25.5` and drawn in
/// `99^2 29 - 95^2 27 + 24.5^2 25.5 - 22.5^2 26.5`, and between them the open ring parts the
/// pillar's lining, `22.5^2 26.5 - 20.5^2 25.5`, from the rest. 1 in, half the pillar's wall,
/// or more, the pillar's walls close up: the body is built with its cavity sealed, and says so
/// (solidcore refuses the wall of exactly half). The pillar unshelled takes 1 each way.
#[test]
fn a_shelled_part_shells_again_both_ways() {
    let sq = |x: f64| x * x;
    let whole = part();
    let solid = 300_000.0 - sq(94.0) * 27.0 + sq(25.5) * 25.0;
    assert!(rel(vol(&whole), solid) < 1e-9, "{}", vol(&whole));
    let top = face_at(&whole, [0.0, 0.0, 28.0]);
    let hollow = walled(&whole, top, -2.0).unwrap();
    sound("shelled pillar", &hollow);
    let left = solid - sq(21.5) * 26.0;
    assert!(rel(vol(&hollow), left) < 1e-9, "{}", vol(&hollow));

    let ring = face_at(&hollow, [11.75, 0.0, 28.0]);
    let grown = sq(101.0) * 31.0 - sq(93.0) * 27.0 + sq(26.5) * 24.5 - sq(20.5) * 25.5;
    let drawn = sq(99.0) * 29.0 - sq(95.0) * 27.0 + sq(24.5) * 25.5 - sq(22.5) * 26.5;
    let lining = sq(22.5) * 26.5 - sq(20.5) * 25.5;
    let grown_1 = sq(102.0) * 32.0 - sq(92.0) * 27.0 + sq(27.5) * 24.0;
    let drawn_1 = sq(98.0) * 28.0 - sq(96.0) * 27.0 + sq(23.5) * 26.0;
    for (what, b, open, t, v, grown, drawn, want) in [
        (
            "ring",
            &hollow,
            ring,
            0.5,
            left,
            grown,
            drawn,
            vec![lining, grown - drawn - lining],
        ),
        (
            "pillar",
            &whole,
            top,
            1.0,
            solid,
            grown_1,
            drawn_1,
            vec![grown_1 - drawn_1],
        ),
    ] {
        let out = walled(b, open, t).unwrap_or_else(|e| panic!("{what} out: {e:?}"));
        sound(&format!("{what} out"), &out);
        assert!(
            rel(vol(&out), grown - v) < 1e-9,
            "{what} out: {}",
            vol(&out)
        );
        let inside = walled(b, open, -t).unwrap_or_else(|e| panic!("{what} in: {e:?}"));
        sound(&format!("{what} in"), &inside);
        assert!(
            rel(vol(&inside), v - drawn) < 1e-9,
            "{what} in: {}",
            vol(&inside)
        );
        let both = united(&out, &inside);
        sound(&format!("{what} both"), &both);
        let got = volumes(&both);
        assert!(
            got.len() == want.len() && got.iter().zip(&want).all(|(g, w)| rel(*g, *w) < 1e-6),
            "{what} both: {got:?} for {want:?}"
        );
    }
    // the ring's wall no longer has room under it: sealed, the lining and the pillar are one, and
    // the cavity has the hole of the pillar's own floor, `(21.5 + 2 t)^2` wide
    for t in [1.0, 1.1] {
        let d = with_cx(|cx| shell(&hollow, &[ring], mm(-t), Join::Extend, cx)).unwrap();
        sound(&format!("sealed {t}"), &d.body);
        let cavity = sq(100.0 - 2.0 * t) * (30.0 - 2.0 * t)
            - sq(94.0 + 2.0 * t) * 27.0
            - sq(21.5 + 2.0 * t) * (3.0 - 2.0 * t);
        let got = vol(&d.body);
        assert!(rel(got, left - cavity) < 1e-9, "sealed {t}: {got}");
        let sealed = WarningKind::PickNotHonoured {
            why: NotHonoured::ShellSealed,
        };
        assert!(
            d.report.warnings.iter().any(|w| w.kind == sealed),
            "sealed {t}: {:?}",
            d.report.warnings
        );
    }
}

/// SolidCraft's `faces_moved_onto_each_other_come_out_side_by_side`
/// (`crates/kernel-solidcore/src/surface_offset.rs`, #36272, #34218): a 100 x 60 x 20 block's top
/// and bottom moved in by 10 lie on each other at z = 10, its ends moved in by 50 at x = 50. The
/// two share no edge, so they come out side by side, each the image of its own: two sheets.
#[test]
fn two_faces_moved_onto_each_other_come_out_side_by_side() {
    let b = block([0.0; 3], [100.0, 60.0, 20.0]);
    for (what, at, d, axis, stands, want) in [
        (
            "top and bottom",
            [[50.0, 30.0, 20.0], [50.0, 30.0, 0.0]],
            -10.0,
            2,
            10.0,
            12000.0,
        ),
        (
            "ends",
            [[0.0, 30.0, 10.0], [100.0, 30.0, 10.0]],
            -50.0,
            0,
            50.0,
            2400.0,
        ),
    ] {
        let asks = at.map(|q| (face_at(&b, q), mm(d)));
        let made = with_cx(|cx| offset_sheets(&b, &asks, 1e-2, cx)).unwrap();
        assert!(!made.closed, "{what}");
        let out = &made.done.body;
        let shells = out.shells().filter(|s| s.faces().next().is_some()).count();
        assert_eq!(
            (out.faces().count(), shells, out.edges().count()),
            (2, 2, 8),
            "{what}"
        );
        let area = scx_mass::area(
            out,
            scx_mass::RelAccuracy::new(1e-10).unwrap(),
            &mut scx_brep::op::Scratch::new(),
            &mut scx_num::budget::Budget::unlimited(),
            &scx_num::budget::Stop::new(),
        )
        .unwrap()
        .value;
        assert!(rel(area, want) < 1e-9, "{what}: {area}");
        for v in out.vertices() {
            let q = v.point();
            assert!(
                ([q.x, q.y, q.z][axis] - stands).abs() < 1e-9,
                "{what}: {q:?}"
            );
        }
    }
}

/// The volume of `b`'s regions `rs`.
fn regions_volume(b: &Brep, rs: &[RegionId]) -> f64 {
    use scx_num::budget::{Budget, Stop};
    let mut v = 0.0;
    for &r in rs {
        for s in b.region(r).unwrap().shells() {
            let e =
                scx_mass::enclose_shell(b, s.id(), 1e-4, &mut Budget::unlimited(), &Stop::new())
                    .unwrap();
            v += 0.5 * (e.lo + e.hi);
        }
    }
    v
}

/// SolidCraft's `a_gap_to_a_sheet_with_a_sharp_corner_trims_short_of_it` and
/// `a_gap_to_a_slanted_sheet_with_a_sharp_corner_is_off_the_face`
/// (`crates/engine/src/cmd/frame_tests.rs`, #35172): a 45 x 45 bar along x and an L of two flat
/// faces, the bar to end the gap short of the face it meets. The near piece is the section by
/// the length to that face on the bar's axis: 200 - 2, and at 45 degrees 200 - 10 sqrt 2. Split by
/// the L moved back along the bar, and by its faces moved off themselves by the gap, which come
/// apart at the corner into two sheets (solidcore refuses that split, so SolidCraft moves the L).
#[test]
fn a_bar_ends_the_gap_short_of_a_sheet_with_a_sharp_corner() {
    let bar = block([0.0, -22.5, -22.5], [500.0, 45.0, 45.0]);
    for (what, path, gap, back) in [
        (
            "square",
            [[200.0, -100.0], [200.0, 100.0], [300.0, 100.0]],
            2.0,
            2.0,
        ),
        (
            "slanted",
            [[100.0, -100.0], [300.0, 100.0], [400.0, 100.0]],
            10.0,
            10.0 * 2.0_f64.sqrt(),
        ),
    ] {
        let ell = |back: f64| {
            let at = path.map(|q| Point2::new(q[0] - back, q[1]));
            let chain = vec![Segment::line(at[0], at[1]), Segment::line(at[1], at[2])];
            let chain = Polycurve::new(chain, Document::default().resolution()).unwrap();
            with_cx(|cx| extrude_sheet(&chain, &Frame::WORLD, Span::new(mm(-50.0), mm(50.0)), cx))
                .unwrap()
                .body
        };
        let sheet = ell(0.0);
        let off = |d: f64| {
            let asks: Vec<_> = sheet.faces().map(|f| (f.id(), mm(d))).collect();
            with_cx(|cx| offset_sheets(&sheet, &asks, 1e-2, cx))
                .unwrap()
                .done
                .body
        };
        // the length of the bar from its start to `tool`, the shorter piece
        let start = |how: &str, tool: &Brep| {
            let facing = tool.faces().next().unwrap().id();
            let by = Tool::Sheet {
                sheet: tool,
                facing,
            };
            let sides = with_cx(|cx| split(&bar, &by, cx))
                .unwrap_or_else(|e| panic!("{what}, {how}: {e:?}"));
            let [a, b] = [&sides.front, &sides.back].map(|r| regions_volume(&sides.done.body, r));
            assert!(
                (a + b - 2025.0 * 500.0).abs() < 1e-2,
                "{what}, {how}: {a} and {b}"
            );
            a.min(b) / 2025.0
        };
        let moved = start("moved back", &ell(back));
        assert!((moved - (200.0 - back)).abs() < 1e-6, "{what}: {moved}");
        // off the faces one way is toward the bar's start, the other way past where they were
        let mut ends = [gap, -gap].map(|d| start("off its faces", &off(d)));
        ends.sort_by(f64::total_cmp);
        assert!(
            (ends[0] - (200.0 - back)).abs() < 1e-6 && (ends[1] - (200.0 + back)).abs() < 1e-6,
            "{what}: {ends:?}"
        );
    }
}

/// The cylinder of radius `r` and height `h` on `base` along `z`, its seam on `x`.
fn turned(base: [f64; 3], z: [f64; 3], x: [f64; 3], r: f64, h: f64) -> Brep {
    with_cx(|cx| scx_make::cylinder(&frame(base, z, x), mm(r), mm(h), cx))
        .unwrap()
        .body
}

/// Rows PF8252, #33908 (`a_lying_holes_inset_dipping_through_the_open_bottom_...`): a plate
/// 60 x 44 x 20 with a hole of radius `rl` along x and an upright hole of radius `ru` that meets
/// it, both through, shelled 2 inward open at the bottom. The lying hole's wall grown by 2 dips
/// `dip` under the open bottom, so the cavity opens there along a strip.
///
/// The solid left is the plate less the holes, less the plate moved in by 2 (56 x 40 x 18) less
/// the holes grown by 2. The two holes take, over a length `L` along x and the heights 0 to `H`,
/// `L int h(y) dy + pi r^2 H - int h(y) c(y) dy`, `h` the lying hole's height at `y` cut off at 0
/// and `H`, `c` the upright hole's chord along x at `y`. The values are those integrals by
/// tanh-sinh quadrature split at their kinks. The pin builds the first two, 16162.8660641 and
/// 16160.2719582.
///
/// Neither hole's wall lies inside the other's in the first four; in the fifth the lying hole
/// runs into the upright one whole, in the last the upright one into the lying one.
#[test]
fn a_plate_whose_two_holes_meet_shells_where_one_grown_wall_dips_under_the_opening() {
    for (rl, dip, ru, want) in [
        (4.2, 0.06, 3.9, 16_162.866_064_116_1),
        (4.2, 0.09, 3.9, 16_160.271_958_225_6),
        (4.2, 0.5, 3.9, 16_091.783_490_474_9),
        (4.2, -0.06, 3.9, 16_165.967_533_308_1),
        (3.0, 0.1, 8.0, 15_757.345_907_327_6),
        (8.0, 0.1, 3.0, 17_052.535_756_431_9),
    ] {
        let case = format!("lying r {rl}, dip {dip}, upright r {ru}");
        let (s, c) = fmath::sin_cos(2.996);
        let from = [-31.0, -0.86, rl + 2.0 - dip];
        let lying = turned(from, [1.0, 0.0, 0.0], [0.0, c, s], rl, 62.0);
        let (s, c) = fmath::sin_cos(0.6131);
        let from = [1.43, -2.97, -1.0];
        let upright = turned(from, [0.0, 0.0, 1.0], [c, s, 0.0], ru, 22.0);
        let plate = block([-30.0, -22.0, 0.0], [60.0, 44.0, 20.0]);
        for (order, [one, two]) in [
            ("lying first", [&lying, &upright]),
            ("upright first", [&upright, &lying]),
        ] {
            let b = cut(&cut(&plate, one), two);
            let made = walled(&b, face_at(&b, [-28.0, 20.0, 0.0]), -2.0);
            let made = made.unwrap_or_else(|e| panic!("{case}, {order}: {e:?}"));
            sound(&case, &made);
            let v = vol(&made);
            assert!(rel(v, want) < 1e-12, "{case}, {order}: {v} for {want}");
        }
    }
}

/// #33908 (`a_plate_whose_blind_hole_breaks_into_a_through_hole_is_hollowed_whole`): a plate 20
/// thick with a blind hole that breaks into a through one, shelled `t` inward open at the top.
/// The blind floor at 5 is nearer the cavity's floor than the wall, so the cavity is the one two
/// through holes give: the plate moved in by `t`, less the discs grown by `t`, `20 - t` high.
/// The discs together cover their areas less their lens, less the segments past the sides.
#[test]
fn a_plate_whose_blind_hole_breaks_into_a_through_hole_is_hollowed_whole() {
    // the part of the disc of radius `r` past a line `d` from its centre
    let segment = |r: f64, d: f64| r * r * fmath::acos(d / r) - d * (r * r - d * d).sqrt();
    let discs = |a: f64, b: f64, d: f64| {
        let from_a = (d * d + a * a - b * b) / (2.0 * d);
        PI * (a * a + b * b) - segment(a, from_a) - segment(b, d - from_a)
    };
    let drilled = |plate: Brep, holes: [([f64; 2], f64, f64); 2]| {
        holes.iter().fold(plate, |b, &([x, y], r, floor)| {
            let up = [0.0, 0.0, 1.0];
            cut(
                &b,
                &turned([x, y, floor], up, [1.0, 0.0, 0.0], r, 21.0 - floor),
            )
        })
    };
    let hollowed = |case: &str, b: &Brep, t: f64, cavity: f64| {
        let made = walled(b, face_at(b, [-29.0, -15.0, 20.0]), -t);
        let made = made.unwrap_or_else(|e| panic!("{case}: {e:?}"));
        sound(case, &made);
        let (v, want) = (vol(&made), vol(b) - cavity);
        assert!(rel(v, want) < 1e-11, "{case}: {v} for {want}");
    };
    for (t, small, large) in [(3.5, 5.0, -1.0), (3.8, -1.0, 5.0), (4.0, 5.0, -1.0)] {
        let half = 16.0 - t;
        let covered = discs(8.0 + t, 10.0 + t, 298.0_f64.sqrt())
            - segment(8.0 + t, half - 3.0)
            - 2.0 * segment(10.0 + t, half);
        let cavity = ((60.0 - 2.0 * t) * 2.0 * half - covered) * (20.0 - t);
        let holes = [([-12.0, -3.0], 8.0, small), ([5.0, 0.0], 10.0, large)];
        let b = drilled(block([-30.0, -16.0, 0.0], [60.0, 32.0, 20.0]), holes);
        hollowed(&format!("60 x 32, wall {t}"), &b, t, cavity);
    }
    let cavity = (62.0 * 62.0 - discs(12.0, 14.0, 17.0)) * 16.0;
    for (way, small, large) in [
        ([1.0, 0.0], 5.0, -1.0),
        ([0.0, 1.0], 5.0, -1.0),
        ([-0.8, -0.6], -1.0, 5.0),
    ] {
        let beside = [17.0 * way[0], 17.0 * way[1]];
        let holes = [(beside, 8.0, small), ([0.0, 0.0], 10.0, large)];
        let b = drilled(block([-35.0, -35.0, 0.0], [70.0, 70.0, 20.0]), holes);
        hollowed(
            &format!("70 x 70, small hole towards {way:?}"),
            &b,
            4.0,
            cavity,
        );
    }
}

/// The area two circles of radii `a` and `b` share, their centres `d` apart.
fn lens(a: f64, b: f64, d: f64) -> f64 {
    let seg = |r: f64, a: f64| r * r * fmath::acos(a / r) - a * (r * r - a * a).sqrt();
    let k = (d * d + a * a - b * b) / (2.0 * d);
    seg(a, k) + seg(b, d - k)
}

/// The cylinder of radius 20, 60 high, its seam at the angle `seam`, solid and hollow with walls
/// 2.4 thick.
fn rods(seam: f64) -> (Brep, Brep) {
    let (s, c) = fmath::sin_cos(seam);
    let rod = turned([0.0; 3], [0.0, 0.0, 1.0], [c, s, 0.0], 20.0, 60.0);
    let hollow = with_cx(|cx| shell(&rod, &[], mm(-2.4), Join::Extend, cx))
        .unwrap()
        .body;
    (rod, hollow)
}

/// Rows PF8251, #37044: a blind hole of radius 2.4, 20 deep, cut from the top of a cylinder of
/// radius 20, 60 high, its axis `x` off the cylinder's. The wall left beside the hole is `wall`
/// thick along one line. As thick as the 1e-5 resolution or thinner, it is closed along the line
/// into an edge of four fins, and said so; a hair thicker, it stands. The top then moves by `d`,
/// the hole's line with it. The cylinder is solid, or hollow with walls 2.4 thick, which the hole
/// opens.
///
/// With the top at `h` the solid cylinder holds `pi (400 h - 2.4^2 (h - 40))`, and the hollow one
/// `pi 17.6^2 55.2` less, but for the hole's part of the cavity, the lens the two circles share
/// over the heights 40 to 57.6. The pin builds the cut at 21473.6302896 and moved by 16 at
/// 41290.2940936, solid at 94852.9760165.
#[test]
fn a_top_moves_over_a_hole_whose_wall_is_as_thick_as_the_resolution() {
    let (rod, hollow) = rods(0.6131);
    for (x, pinched) in [
        (17.59999, true),
        (-17.59999, true),
        (17.599_991, true),
        (17.599_995, true),
        (17.599_988, false),
    ] {
        let hole = turned([x, 0.0, 40.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], 2.4, 20.0);
        for (what, part) in [("solid", &rod), ("hollow", &hollow)] {
            let case = format!("{what}, hole at {x}");
            let lost = if what == "solid" {
                0.0
            } else {
                PI * 17.6 * 17.6 * 55.2 - lens(17.6, 2.4, f64::abs(x)) * 17.6
            };
            let want = |h: f64| PI * (400.0 * h - 2.4 * 2.4 * (h - 40.0)) - lost;
            let done = with_cx(|cx| boolean(part, &hole, BooleanOp::Subtract, cx))
                .unwrap_or_else(|e| panic!("{case}: {e:?}"));
            sound(&case, &done.body);
            let v = vol(&done.body);
            assert!(rel(v, want(60.0)) < 1e-12, "{case}: {v}");
            assert_eq!(!done.report.warnings.is_empty(), pinched, "{case}");
            let top = face_at(&done.body, [0.0, 10.0, 60.0]);
            for d in [1.0, -1.0, 16.0] {
                let moved =
                    with_cx(|cx| offset_faces(&done.body, &[(top, mm(d))], Join::Extend, cx))
                        .unwrap_or_else(|e| panic!("{case}, moved {d}: {e:?}"))
                        .body;
                sound(&format!("{case}, moved {d}"), &moved);
                let v = vol(&moved);
                assert!(rel(v, want(60.0 + d)) < 1e-12, "{case}, moved {d}: {v}");
            }
        }
    }
}

/// Row PF8251: the hollow cylinder of the test above, its top moved down past the roof of the
/// cavity: 0.5 short of the hole's floor, 0.5 past it and 10 past it. A move is right or refused,
/// never another body, whether the wall beside the hole is pinched to a line or stands, with the
/// cylinder's seam on that line or off it, in both proof modes. The cavity stays where it is, so
/// the top at `h` leaves `pi (400 h - 17.6^2 (h - 2.4))`, less what the hole takes of the wall over
/// its floor at 40. Short of the floor, a wall that stands is built.
#[test]
fn a_top_moved_past_a_hole_s_floor_is_right_or_refused() {
    use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
    use scx_local::{LocalDefect, LocalError};
    use scx_num::budget::Stop;
    use scx_num::error::ErrorKind;
    use scx_num::vector3d::Vec3;
    fn run<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
        let doc = Document::default();
        let settings = Settings::new().with_proofs(proofs);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
    }
    for seam in [0.6131, 0.0] {
        let (_, hollow) = rods(seam);
        for (x, stands) in [
            (17.0, true),
            (17.599_988, true),
            (17.599_991, false),
            (17.599_995, false),
        ] {
            let hole = turned([x, 0.0, 40.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], 2.4, 20.0);
            let body = cut(&hollow, &hole);
            let top = face_at(&body, [0.0, 10.0, 60.0]);
            let gone = PI * 2.4 * 2.4 - lens(17.6, 2.4, x);
            for d in [-19.5, -20.5, -30.0] {
                let h: f64 = 60.0 + d;
                let want = PI * (400.0 * h - 17.6 * 17.6 * (h - 2.4)) - gone * (h - 40.0).max(0.0);
                for proofs in [Proofs::Prove, Proofs::Sample] {
                    let case = format!("seam {seam}, hole at {x}, moved {d}, {proofs:?}");
                    let right = |b: &Brep| {
                        sound(&case, b);
                        assert!(rel(vol(b), want) < 1e-12, "{case}: {}", vol(b));
                    };
                    let asks = [(top, mm(d))];
                    match run(proofs, |cx| offset_faces(&body, &asks, Join::Extend, cx)) {
                        Ok(done) => right(&done.body),
                        Err(e) => {
                            assert!(!stands || h < 40.0, "{case}: {e:?}");
                            assert!(
                                matches!(e.kind(), ErrorKind::Refused | ErrorKind::Unsupported),
                                "{case}: {e:?}"
                            );
                        }
                    }
                    let by = scx_local::Motion::Translate(Vec3::new(0.0, 0.0, d));
                    match run(proofs, |cx| scx_local::move_faces(&body, &[top], by, cx)) {
                        Ok(done) => right(&done.body),
                        // PF8871, a known fault: short of the floor a pinched body ends in the
                        // defect `Finish` (a shell inside out), not in a refusal by name.
                        Err(LocalError::Defect(LocalDefect::Finish(_))) if !stands && h > 40.0 => {}
                        Err(e) => {
                            assert!(!stands || h < 40.0, "{case}: {e:?}");
                            assert!(
                                matches!(e.kind(), ErrorKind::Refused | ErrorKind::Unsupported),
                                "{case}: {e:?}"
                            );
                        }
                    }
                }
            }
        }
    }
}
