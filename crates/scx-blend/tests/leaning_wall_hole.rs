// Written for solidcorex. Apache-2.0.
//! A hole in a wall that leans over its foot, the foot then rounded or chamfered over the hole's mouth (scx
//! issue 4036): the hole goes on along its own walls, so the part is the same whichever is made first.

#![allow(clippy::unwrap_used, clippy::panic)]

use scx_brep::Brep;
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use crate::sc::b3::{
    chamfer, close, cut, extrude_on, fillet, frame, full_clean, mm, p3, polygon, shells, union,
    vol, with_cx,
};

/// The bar of issue 4036, 30 along y: a floor at z 10 for x < 15 and a wall from (15, 10) up to (15 - `lean`, 18), the
/// solid at x > 15 behind it.
fn bar(lean: f64) -> Brep {
    let at = frame(
        p3(0.0, 30.0, 0.0),
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    );
    let side = polygon(&[
        [0.0, 0.0],
        [30.0, 0.0],
        [30.0, 18.0],
        [15.0 - lean, 18.0],
        [15.0, 10.0],
        [0.0, 10.0],
    ]);
    extrude_on(&at, side, vec![], 0.0, 30.0)
}

/// A round rod of radius `r` about the line from `from` to `to`, its seam at `turn` degrees.
fn rod(from: Point3, to: Point3, r: f64, turn: f64) -> Brep {
    let d = to - from;
    let z = d * (1.0 / d.length());
    let x = (Vec3::Z - z * z.dot(Vec3::Z)) * (1.0 / z.cross(Vec3::Z).length());
    let (sin, cos) = (fmath::sin(turn.to_radians()), fmath::cos(turn.to_radians()));
    let at = frame(from, z, x * cos + z.cross(x) * sin);
    with_cx(|cx| scx_make::cylinder(&at, mm(r), mm(d.length()), cx))
        .unwrap()
        .body
}

/// The level hole of the issue at height `z`, to `deep` behind the wall's foot.
fn level(z: f64, deep: f64) -> Brep {
    rod(p3(5.0, 15.0, z), p3(15.0 + deep, 15.0, z), 1.0, 0.0)
}

/// The foot of the wall, `size` large, rounded or chamfered.
fn foot(b: &Brep, size: f64, round: bool) -> Result<Brep, scx_blend::InsertError> {
    let at = [p3(15.0, 2.0, 10.0)];
    if round {
        fillet(b, &at, size)
    } else {
        chamfer(b, &at, size)
    }
}

/// The wall of `lean` with `hole`, then its foot, beside its foot and then the hole.
fn alike(lean: f64, hole: &Brep, (size, round): (f64, bool), what: &str) -> f64 {
    let what = format!("{what}, lean {lean}, size {size}, round {round}");
    let first = cut(&foot(&bar(lean), size, round).unwrap(), hole);
    let made = foot(&cut(&bar(lean), hole), size, round).unwrap_or_else(|e| panic!("{what}: {e}"));
    full_clean(&made, &what);
    close(vol(&made), vol(&first), 1e-9, &what);
    assert_eq!(shells(&made), shells(&first), "{what}");
    assert_eq!(made.faces().count(), first.faces().count(), "{what}");
    vol(&made)
}

/// The issue's part: 13061.854 with the hole first before, where the profile with its arc less the hole is
/// 13064.8324. The same of a wall that leans the other way, and an upright one, right before too.
#[test]
fn a_hole_through_a_leaning_wall_goes_on_level_through_the_round() {
    let through = level(12.0, 20.0);
    let got = alike(2.0, &through, (5.0, true), "the issue's part");
    close(got, 13064.8324, 1e-8, "by hand");
    let got = alike(0.0, &through, (5.0, true), "upright");
    close(got, 12710.528, 1e-7, "as before");
    for lean in [-3.0, -1.0, 0.5, 4.0] {
        for size in [2.5, 3.5, 5.0] {
            alike(lean, &through, (size, true), "through");
        }
        alike(lean, &through, (4.0, false), "through");
    }
}

/// A blind hole, a square one, one of an outline with an arc, two side by side, one over the other, and holes that lean
/// themselves, up, down and along the wall.
#[test]
fn other_holes_with_straight_walls_go_on_along_them_too() {
    let box_of = |z: [f64; 2], y: [f64; 2]| {
        let at = frame(
            p3(5.0, 0.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
        );
        let side = polygon(&[[y[0], z[0]], [y[1], z[0]], [y[1], z[1]], [y[0], z[1]]]);
        extrude_on(&at, side, vec![], 0.0, 30.0)
    };
    let along = |to: [f64; 3], z: f64| {
        let d = Vec3::new(to[0], to[1], to[2]);
        let c = p3(15.0, 15.0, z);
        rod(c - d * 10.0, c + d * 20.0, 1.0, 25.0)
    };
    let holes = [
        ("blind", level(12.0, 6.0)),
        ("square", box_of([11.2, 12.6], [14.0, 16.0])),
        (
            "a slot with a round end",
            union(&box_of([11.0, 13.0], [15.0, 18.0]), &level(12.0, 20.0)),
        ),
        (
            "two side by side",
            union(
                &level(12.0, 20.0),
                &rod(p3(5.0, 17.3, 12.4), p3(35.0, 17.3, 12.4), 1.0, 0.0),
            ),
        ),
        (
            "one over the other",
            union(&level(11.6, 20.0), &level(13.8, 6.0)),
        ),
        ("up", along([1.0, 0.0, -0.3], 12.5)),
        ("down a little", along([1.0, 0.0, 0.1], 13.0)),
        ("along the wall", along([1.0, 0.4, 0.0], 12.0)),
        ("up and along the wall", along([1.0, -0.4, -0.2], 12.0)),
    ];
    for (name, hole) in &holes {
        for lean in [-2.0, 2.0] {
            alike(lean, hole, (5.0, true), name);
        }
        alike(2.0, hole, (4.0, false), name);
    }
}

/// The seam of the hole wherever it lies, and spline copies of the hole, the wall or both.
#[test]
fn a_seam_or_a_spline_copy_doesnt_turn_the_hole() {
    let hole = |turn: f64| rod(p3(5.0, 15.0, 12.0), p3(35.0, 15.0, 12.0), 1.0, turn);
    let want = alike(2.0, &hole(0.0), (5.0, true), "seam 0");
    for turn in [45.0, 90.0, 180.0, 200.0, 270.0] {
        let got = alike(2.0, &hole(turn), (5.0, true), &format!("seam {turn}"));
        close(got, want, 1e-10, "another seam");
    }
    let part = cut(&bar(2.0), &hole(30.0));
    let leans = |s: &Surface| match s {
        Surface::Plane(p) => {
            let n = Vec3::from(p.frame().z());
            n.x.abs() > 0.5 && n.z.abs() > 0.1
        }
        _ => false,
    };
    let round = |s: &Surface| matches!(s, Surface::Cylinder(_));
    for (name, wall, bore) in [
        ("hole", false, true),
        ("wall", true, false),
        ("both", true, true),
    ] {
        let kept: Vec<_> = part
            .faces()
            .filter(|f| !(wall && leans(f.surface()) || bore && round(f.surface())))
            .map(scx_brep::Face::id)
            .collect();
        let twin = scx_bodyq::nurbs_twin(&part, &kept).unwrap().body;
        let made = foot(&twin, 5.0, true).unwrap_or_else(|e| panic!("spline {name}: {e}"));
        full_clean(&made, name);
        close(vol(&made), want, 1e-8, name);
    }
}

/// A hole that runs down into the floor before it is out of the round is refused, by a name and with the way
/// round, never made square to the wall instead.
#[test]
fn a_hole_that_meets_the_floor_in_the_round_is_refused_by_name() {
    for slope in [0.6, 1.0] {
        let d = Vec3::new(1.0, 0.0, slope);
        let at = p3(15.0 - 0.25 * 1.6, 15.0, 11.6);
        // from the wall in: the floor is as it was
        let hole = cut(&rod(at - d * 1.5, at + d * 6.0, 0.8, 0.0), &bar_floor());
        let part = cut(&bar(2.0), &hole);
        full_clean(&part, "the part");
        for (size, round) in [(5.0, true), (5.0, false)] {
            let what = format!("slope {slope}, round {round}");
            let e = foot(&part, size, round).err();
            let e = e.unwrap_or_else(|| panic!("{what}: built"));
            assert_eq!(e.kind(), ErrorKind::Refused, "{what}: {e}");
            let way = "make the round before the cut";
            assert!(e.to_string().contains(way), "{what}: {e}");
        }
    }
}

/// What lies under the floor of [`bar`].
fn bar_floor() -> Brep {
    crate::sc::b3::block([-5.0, -5.0, -5.0], [40.0, 40.0, 10.0])
}

/// A square hole whose roof is off by a hair at its far end, as from a file with rounded coordinates, runs along its
/// walls too, 2 deep or 10 long: the round adds what it adds over the straight one, but for the roof, 2 wide and 12
/// long from the round to its end, which lies within `off` of the level one: 24 `off` at most. From 3e-4 on the
/// roof leaves the level by more than 1e-5 within the fill: a taper, which goes on square to the wall as before, 3.90 less.
#[test]
fn walls_off_one_line_by_a_hair_still_run_along_it() {
    let at = frame(p3(0.0, 16.0, 0.0), Vec3::new(0.0, -1.0, 0.0), Vec3::X);
    let tool = |from: f64, off: f64| {
        let side = polygon(&[[from, 11.0], [25.0, 11.0], [25.0, 13.0 + off], [from, 13.0]]);
        extrude_on(&at, side, vec![], 0.0, 2.0)
    };
    let first = cut(&foot(&bar(2.0), 5.0, true).unwrap(), &tool(5.0, 0.0));
    let adds = vol(&first) - vol(&cut(&bar(2.0), &tool(5.0, 0.0)));
    for from in [5.0, 12.5] {
        for off in [0.0, 1e-9, 1e-7, 1e-6, 1e-5, 3e-5, 3e-4, 1e-3] {
            let what = format!("from {from}, off by {off}");
            let part = cut(&bar(2.0), &tool(from, off));
            let made = foot(&part, 5.0, true).unwrap_or_else(|e| panic!("{what}: {e}"));
            full_clean(&made, &what);
            let got = vol(&made) - vol(&part);
            if off > 1e-4 {
                assert!(
                    (got - 267.884_740).abs() <= 1e-6 + 24.0 * off,
                    "{what}: adds {got}, along {adds}"
                );
                continue;
            }
            assert!(
                (got - adds).abs() <= 1e-6 + 24.0 * off,
                "{what}: adds {got}, not {adds}"
            );
        }
    }
}

/// A small hole in the wall over a wide one in the floor, whose way up through the fill holds the small one's mouth:
/// each keeps its own way, however the small one slopes. At -0.5 it is square to its wall.
#[test]
fn a_wall_hole_over_a_wide_floor_hole_keeps_its_own_way() {
    let pin = |top: f64| {
        let at = frame(p3(13.0, 15.0, 2.0), Vec3::Z, Vec3::X);
        with_cx(|cx| scx_make::cylinder(&at, mm(1.5), mm(top - 2.0), cx))
            .unwrap()
            .body
    };
    let plain = bar(4.0);
    // the floor's hole, and what its way up through the fill takes in front of the wall
    let wide = |b: &Brep| cut(&cut(b, &cut(&pin(30.0), &plain)), &pin(10.5));
    for slope in [0.3, 0.0, -0.1, -0.5] {
        for (r, z) in [(0.4, 11.7), (0.4, 11.2), (0.3, 12.2)] {
            // the mouth; the hole ends in the open over the floor's
            let x = 15.0 - (z - 10.0) / 2.0;
            let small = rod(
                p3(x + 6.0, 15.0, z - 6.0 * slope),
                p3(x - 0.9, 15.0, z + 0.9 * slope),
                r,
                0.0,
            );
            let what = format!("slope {slope}, r {r} at {z}");
            let part = cut(&cut(&plain, &small), &pin(10.5));
            let made = foot(&part, 5.0, true).unwrap_or_else(|e| panic!("{what}: {e}"));
            full_clean(&made, &what);
            let first = wide(&cut(&foot(&plain, 5.0, true).unwrap(), &small));
            close(vol(&made), vol(&first), 1e-9, &what);
        }
    }
}

/// The same with a wide hole that leans: its way up holds the small one's mouth, so it runs into the wall round that
/// mouth before it is out of the fill, and is refused by name, whatever way the small one runs, or tapers: also on
/// the wide one's own line or beside it.
#[test]
fn a_wide_hole_that_leans_into_a_small_one_s_mouth_is_refused_by_name() {
    let plain = bar(4.0);
    let mouth = p3(14.15, 15.0, 11.7);
    let along = Vec3::new(-2.0, 0.0, -1.0) * (1.0 / 5f64.sqrt());
    let taper = {
        let at = frame(mouth - along * 4.0, along, Vec3::Y);
        with_cx(|cx| scx_make::cone(&at, [0.25, 0.3].map(mm), mm(4.9), cx))
            .unwrap()
            .body
    };
    for lean in [0.1, -0.1, -0.2] {
        // the wide one's line, off by (x, y)
        let on = |x: f64, y: f64, z: f64| p3(13.0 + x + (z - 10.0) * lean, 15.0 + y, z);
        let wide = rod(on(0.0, 0.0, 2.0), on(0.0, 0.0, 10.3), 1.5, 0.0);
        let small = [
            (
                "square",
                rod(mouth - along * 6.0, mouth + along * 0.9, 0.3, 0.0),
            ),
            (
                "level",
                rod(p3(20.0, 15.0, 11.7), p3(13.2, 15.0, 11.7), 0.3, 0.0),
            ),
            ("tapered", taper.clone()),
            (
                "on its line",
                rod(on(0.0, 0.0, 10.6), on(0.0, 0.0, 16.5), 0.3, 0.0),
            ),
            (
                "beside its line",
                rod(on(-0.5, 0.6, 10.6), on(-0.5, 0.6, 17.0), 0.3, 0.0),
            ),
        ];
        for (how, small) in small {
            let what = format!("{how}, the wide one leans {lean}");
            let part = cut(&cut(&plain, &small), &wide);
            full_clean(&part, &what);
            let e = foot(&part, 5.0, true).err();
            let e = e.unwrap_or_else(|| panic!("{what}: built"));
            assert_eq!(e.kind(), ErrorKind::Refused, "{what}: {e}");
            assert!(
                e.to_string().contains("make the round before the cut"),
                "{what}: {e}"
            );
        }
    }
}

/// A hole that slopes down comes out of the round and ends there, though its line meets the round's thin foot again
/// further on: the same as one drilled after the round that stops in the open. Where the two are one, it is
/// refused by name.
#[test]
fn a_hole_ends_where_it_first_comes_out_of_the_round() {
    for (lean, z, size, stop) in [
        (2.0, 12.0, 2.0, 1.65),
        (2.0, 13.0, 3.5, 1.65),
        (2.0, 14.0, 5.0, 1.65),
        (4.0, 14.0, 5.0, 2.9),
    ] {
        let x = 15.0 - (z - 10.0) * lean / 8.0;
        let drill = |t: f64| {
            rod(
                p3(x + 6.0, 15.0, z + 3.6),
                p3(x - t, 15.0, z - 0.6 * t),
                0.8,
                0.0,
            )
        };
        let made = foot(&cut(&bar(lean), &drill(1.6)), size, true);
        let what = format!("lean {lean}, z {z}, size {size}");
        let made = made.unwrap_or_else(|e| panic!("{what}: {e}"));
        full_clean(&made, &what);
        let whole = foot(&bar(lean), size, true).unwrap();
        close(vol(&made), vol(&cut(&whole, &drill(stop))), 1e-9, &what);
        // the line does meet the foot again, over the floor
        let far = cut(&drill(13.0), &bar_floor());
        assert!(vol(&made) - vol(&cut(&whole, &far)) > 1e-4, "{what}");
    }
    let drill = rod(p3(20.5, 15.0, 15.6), p3(12.9, 15.0, 11.04), 0.8, 0.0);
    let low = cut(&bar(2.0), &drill);
    let e = foot(&low, 5.0, true)
        .map(|_| ())
        .expect_err("one with the foot's");
    assert_eq!(e.kind(), ErrorKind::Refused, "{e}");
}

/// A cut whose walls aren't straight goes up square to the wall, as before: a taper's volume on 0.9.0.
#[test]
fn a_tapered_hole_goes_on_square_to_the_wall_as_before() {
    let at = frame(
        p3(5.0, 15.0, 12.0),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    );
    let taper = with_cx(|cx| scx_make::cone(&at, [1.0, 0.7].map(mm), mm(30.0), cx))
        .unwrap()
        .body;
    let made = foot(&cut(&bar(2.0), &taper), 5.0, true).unwrap();
    full_clean(&made, "a taper");
    close(vol(&made), 13078.822367077, 1e-10, "a taper");
}

/// A hole square through a wall that leans 12 degrees, its mouth in the blend of the wall's foot: the part is the same
/// whichever is made first. Chamfered by 3 it came out 0.65 too large with the chamfer made last.
#[test]
fn a_hole_square_through_a_leaning_wall_is_the_same_before_and_after_the_blend() {
    let (sin, cos) = (
        fmath::sin(12f64.to_radians()),
        fmath::cos(12f64.to_radians()),
    );
    let lean = 14.0 * sin / cos;
    let wall = extrude_on(
        &frame(p3(0.0, 0.0, 0.0), Vec3::Y, Vec3::X),
        polygon(&[
            [-12.0, 6.0],
            [24.0, 6.0],
            [24.0, 0.0],
            [0.0, 0.0],
            [-lean, -14.0],
            [-12.0 - lean, -14.0],
            [-12.0, 0.0],
        ]),
        vec![],
        0.0,
        30.0,
    );
    let from = p3(13.694_066_410_273_28, 15.0, -0.710_763_671_448_630_5);
    let drill = rod(from, from + Vec3::new(-cos, 0.0, sin) * 40.0, 0.8, 90.0);
    let edge = [p3(0.0, 3.0, 0.0)];
    for (size, round, known_volume) in [
        (3.0, false, Some(11_617.521_764)),
        (3.0, true, None),
        (5.0, false, None),
        (5.0, true, None),
    ] {
        let what = format!("size {size}, round {round}");
        let blend = |b: &Brep| {
            let made = if round {
                fillet(b, &edge, size)
            } else {
                chamfer(b, &edge, size)
            };
            made.unwrap_or_else(|e| panic!("{what}: {e}"))
        };
        let (last, first) = (blend(&cut(&wall, &drill)), cut(&blend(&wall), &drill));
        full_clean(&last, &what);
        assert_eq!(shells(&last), 1, "{what}");
        close(vol(&last), vol(&first), 2e-9, &what);
        if let Some(known) = known_volume {
            close(vol(&last), known, 1e-9, &what);
        }
    }
}

/// A hole in a floor that leans beside the straight part of a wall's foot, which goes on as a spline and is blended all
/// along: the fill on the spline is not read by its section, and the hole still goes on along its own walls, so the part
/// is the same whichever is made first.
#[test]
fn a_leaning_hole_goes_on_beside_a_fill_on_a_spline_edge() {
    use crate::sc::b3::{block, p2};
    use scx_planar::Segment;
    let wall = vec![
        Segment::line(p2(17.0, 0.0), p2(30.0, 0.0)),
        Segment::line(p2(30.0, 0.0), p2(30.0, 30.0)),
        Segment::line(p2(30.0, 30.0), p2(15.0, 30.0)),
        Segment::line(p2(15.0, 30.0), p2(15.0, 12.0)),
        Segment::Cubic {
            start: p2(15.0, 12.0),
            c1: p2(15.0, 8.0),
            c2: p2(17.0, 4.0),
            end: p2(17.0, 0.0),
        },
    ];
    let wall = extrude_on(&crate::sc::b3::plane_xy(), wall, vec![], 0.0, 18.0);
    let part = union(&wall, &block([0.0, 0.0, 0.0], [30.0, 30.0, 10.0]));
    let blend = |b: &Brep, round: bool| {
        let at = [p3(15.0, 29.0, 10.0), p3(16.0, 6.0, 10.0)];
        if round {
            fillet(b, &at, 5.0)
        } else {
            chamfer(b, &at, 4.0)
        }
    };
    for (x, slope) in [(13.0, -0.5), (13.0, -0.2), (12.5, 0.1)] {
        for round in [true, false] {
            let what = format!("x {x}, slope {slope}, round {round}");
            let d = Vec3::new(slope, 0.1, 1.0);
            let c = p3(x, 22.0, 10.0);
            let hole = rod(c - d * 15.0, c + d * 12.0, 0.6, 25.0);
            let first = cut(&blend(&part, round).unwrap(), &hole);
            let made = blend(&cut(&part, &hole), round).unwrap_or_else(|e| panic!("{what}: {e}"));
            full_clean(&made, &what);
            close(vol(&made), vol(&first), 1e-8, &what);
            assert_eq!(made.faces().count(), first.faces().count(), "{what}");
        }
    }
}
