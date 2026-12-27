// Written for solidcorex. Apache-2.0.
//! The round between two boss walls (issue 610) whose ends slant or curve, where the walls touch
//! in a line, where such an end comes near the other one inside the gap, and what is left of a
//! thin tube's bore beside the line.
//!
//! The volumes are [`over_section`]'s: the height between the ends added up over the section.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BetweenAsk, BetweenError};
use scx_brep::Brep;
use scx_brep::op::Outcome;

use crate::between_lids::{
    Gap, STD, area, asks, ball, beyond, built_by, on_ball, over_section, posts, run, stood,
};
use crate::sc::b3::{block, close, cut, cylinder, full_clean, op, shells, vol};

const UP: [f64; 3] = [0.0, 0.0, 1.0];

/// Zones the walls may stand off a touch, apart or crossing, in mm.
const OFF: f64 = 7e-5;

/// Gaps whose walls touch, or miss it by [`OFF`]: equal walls, unlike ones, unlike balls.
fn touching() -> Vec<Gap> {
    let mut out = Vec::new();
    for (r, balls) in [
        ([15.0, 15.0], [4.0, 4.0]),
        ([15.0, 3.0], [4.0, 4.0]),
        ([15.0, 10.0], [6.0, 4.0]),
    ] {
        out.extend([-OFF, 0.0, OFF].map(|off| (r, r[0] + r[1] + off, balls)));
    }
    out
}

/// The asks with their sides the other way round.
fn turned(asks: &[BetweenAsk]) -> Vec<BetweenAsk> {
    let turn = |a: &BetweenAsk| {
        let [one, two] = a.sides.clone();
        BetweenAsk {
            sides: [two, one],
            ..a.clone()
        }
    };
    asks.iter().map(turn).collect()
}

/// What the rounds of `g` add to `b`, the same either way its sides are named.
fn added(b: &Brep, g: Gap, what: &str) -> Result<f64, BetweenError> {
    let asked = asks(b, g);
    let one = run(b, &asked);
    let two = run(b, &turned(&asked));
    match (one, two) {
        (Ok(one), Ok(two)) => {
            full_clean(one.body(), what);
            assert_eq!(shells(one.body()), 1, "{what}");
            let more = vol(one.body()) - vol(b);
            close(vol(two.body()) - vol(b), more, 1e-8, what);
            Ok(more)
        }
        (Err(e), Err(_)) => Err(e),
        (one, two) => panic!("{what}: {:?} and {:?}", one.err(), two.err()),
    }
}

/// Slanting and round tops on walls that touch, alone on both and beside a taller boss. Where
/// the walls touch exactly, a union of the two posts under a plane that rises across the gap
/// ends in a defect of its own, with no round asked: there only a plane that rises along it is
/// tried.
#[test]
fn slanting_and_round_tops_at_a_touch() {
    for g in touching() {
        for slope in [[0.0, 0.2], [0.3, 0.0], [-0.2, 0.4]] {
            let exact = g.1 == g.0[0] + g.0[1];
            if exact && slope != [0.3, 0.0] {
                continue;
            }
            let cap = beyond(30.0, slope, true);
            let height = |x: f64, y: f64| 30.0 + slope[0] * x + slope[1] * y;
            let want = over_section(g, height);
            let [a, b] = posts(g, [0.0, 60.0]);
            for (how, two) in [
                ("both", [cut(&a, &cap), cut(&b, &cap)]),
                ("first", [cut(&a, &cap), b.clone()]),
                ("second", [a.clone(), cut(&b, &cap)]),
            ] {
                if exact && how == "second" {
                    continue;
                }
                let what = format!("{g:?} {slope:?} {how}");
                let more =
                    added(&stood(&two), g, &what).unwrap_or_else(|e| panic!("{what}: {e:?}"));
                assert!((more - want).abs() < 2e-4, "{what}: {more} for {want}");
            }
        }
        // posts that touch or cross by a hair under one ball are not united, round or no round
        if g.1 <= g.0[0] + g.0[1] {
            continue;
        }
        let dome = [g.0[0], 2.0, -30.0];
        let under = ball(dome, 60.0, [0.0, 1.0, 0.0]);
        let b = stood(
            &posts(g, [0.0, 60.0]).map(|p| op(&p, &under, scx_boolean::BooleanOp::Intersect)),
        );
        let want = over_section(g, on_ball(dome, 60.0, true));
        let what = format!("{g:?} domed");
        let more = added(&b, g, &what).unwrap_or_else(|e| panic!("{what}: {e:?}"));
        assert!((more - want).abs() < 2e-4, "{what}: {more} for {want}");
    }
}

/// A slit, a hole and a slanting notch beside the touching line, under a slanting top: each is
/// in the way, from a hair wide up, also where it starts part of the way up.
#[test]
fn a_feature_at_the_line_under_a_slanting_top_is_refused() {
    let g: Gap = ([15.0, 15.0], 30.0, [4.0, 4.0]);
    let cap = beyond(30.0, [0.3, 0.0], true);
    let whole = stood(&posts(g, [0.0, 60.0]).map(|p| cut(&p, &cap)));
    let want = over_section(g, |x, _| 30.0 + 0.3 * x);
    let more = added(&whole, g, "whole").unwrap();
    assert!((more - want).abs() < 2e-4, "{more} for {want}");
    for wide in [2e-5, 1e-3, 1e-2, 0.1] {
        for from in [5.0, -5.0] {
            let slit = block([14.0, 0.01, from], [16.0, 0.01 + wide, 60.0]);
            let hole = cylinder([15.0, 0.0, from], UP, wide, 60.0);
            for (kind, tool) in [("slit", slit), ("hole", hole)] {
                let what = format!("{kind} {wide} from {from}");
                let e = added(&cut(&whole, &tool), g, &what).err();
                assert!(e.is_some(), "{what}: built");
            }
        }
        // two slanting sides that meet in a line, open through the touch's width
        let notch = op(
            &beyond(12.0, [0.0, 0.5], true),
            &beyond(12.0 + wide, [0.0, 0.8], false),
            scx_boolean::BooleanOp::Intersect,
        );
        let notch = op(
            &notch,
            &block([10.0, -30.0, 0.0], [20.0, 30.0, 60.0]),
            scx_boolean::BooleanOp::Intersect,
        );
        let what = format!("notch {wide}");
        let e = added(&cut(&whole, &notch), g, &what).err();
        assert!(e.is_some(), "{what}: built");
    }
}

/// A dish cut into both tops, lowest inside the gap: 0.5 above the floor it is one hollow top,
/// and where it goes below the floor the filling is pierced and the floor shows in a ring. What
/// is added is the material between the dish and the floor, added up apart from this crate line
/// by line over the section.
#[test]
fn a_dish_through_the_floor_inside_the_gap_pierces_the_filling() {
    for (low, want, loops) in [
        (0.5, 203.675_902, 1),
        (-0.01, 139.948_544, 2),
        (-0.06, 133.875_976, 2),
    ] {
        let at = [20.0, 3.0, 16.0 + low];
        let dish = op(
            &ball(at, 16.0, [0.0, 1.0, 0.0]),
            &cylinder(at, UP, 16.0, 90.0),
            scx_boolean::BooleanOp::Union,
        );
        let b = stood(&posts(STD, [0.0, 80.0]).map(|p| cut(&p, &dish)));
        let what = format!("lowest {low}");
        let out = built_by(&b, &asks(&b, STD), STD, want, 1e-8, &what);
        let tops: Vec<usize> = (out.body().faces())
            .filter(|f| matches!(f.surface(), scx_surface::Surface::Sphere(_)))
            .map(|f| f.loops().len())
            .collect();
        assert_eq!(tops, [loops], "{what}");
    }
}

/// A wider dish whose lowest point lies on the outline: on the round in front, or beside where it
/// starts on the first wall. Above the floor, and where the two only touch beside the wall, the
/// filling is built; where the dish goes through the floor it parts the round or the wall, and
/// its end is refused. The volumes are added up as in the test before this one.
#[test]
fn ends_that_cross_on_the_outline_are_refused() {
    for (at, low, want) in [
        ([20.0, 5.0], 1e-3, Some(106.297_41)),
        ([13.0, 8.0], 1e-3, Some(303.604_20)),
        ([13.0, 8.0], 0.0, Some(303.479_23)),
        ([20.0, 5.0], -1e-3, None),
        ([20.0, 5.0], -0.5, None),
        ([13.0, 8.0], -1e-3, None),
        ([13.0, 8.0], -0.5, None),
    ] {
        let at = [at[0], at[1], 30.0 + low];
        let dish = op(
            &ball(at, 30.0, [0.0, 1.0, 0.0]),
            &cylinder(at, UP, 30.0, 90.0),
            scx_boolean::BooleanOp::Union,
        );
        let b = stood(&posts(STD, [0.0, 80.0]).map(|p| cut(&p, &dish)));
        let what = format!("lowest at {at:?}");
        match (run(&b, &asks(&b, STD)), want) {
            (Ok(out), Some(want)) => {
                full_clean(out.body(), &what);
                let more = vol(out.body()) - vol(&b);
                assert!((more - want).abs() < 1e-5, "{what}: {more} for {want}");
            }
            (Err(BetweenError::EndNotSquare { .. }), None) => {}
            (out, _) => panic!("{what}: {:?}", out.map(|o| vol(o.body()) - vol(&b))),
        }
    }
}

/// Thin tubes at a touch, the bore ending inside the plate, in either post. What is built adds
/// the whole section and leaves the bore as it was; a wall too thin to hold the touch is
/// refused by name. At radii 40 and 3 that cross by 0.00007 the lesser post's filling is some
/// 0.00014 deep at the least.
#[test]
fn a_blind_bore_beside_the_line_stays_whole() {
    for r in [[15.0, 15.0], [15.0, 3.0], [40.0, 3.0]] {
        for off in [-OFF, 0.0, OFF] {
            let g: Gap = (r, r[0] + r[1] + off, [4.0, 4.0]);
            for bored in [0, 1] {
                for thin in [6e-5, 9e-5, 1.2e-4, 1.6e-4, 2e-4, 4e-4, 1e-3, 1e-2, 0.1] {
                    let what = format!("{r:?} {off:e}, wall {bored}, {thin:e} thick");
                    let x = [0.0, g.1][bored];
                    let bore = cylinder([x, 0.0, -5.0], UP, r[bored] - thin, 50.0);
                    let b = cut(&stood(&posts(g, [0.0, 30.0])), &bore);
                    let of_bore = |b: &Brep| -> Vec<Vec<[i64; 3]>> {
                        let faces = crate::between_faces::walls(b, [x, 0.0], r[bored] - thin);
                        let ends = |f: &scx_brep::FaceId| {
                            let mut all: Vec<[i64; 3]> = (b.face(*f).unwrap().uses())
                                .map(|u| u.edge().start().point())
                                .map(|p| [p.x, p.y, p.z].map(|v| (v * 1e6).round() as i64))
                                .collect();
                            all.sort_unstable();
                            all
                        };
                        faces.iter().map(ends).collect()
                    };
                    match run(&b, &asks(&b, g)) {
                        Ok(out) => {
                            full_clean(out.body(), &what);
                            let more = vol(out.body()) - vol(&b);
                            let want = 30.0 * area(g);
                            assert!((more - want).abs() < 2e-4, "{what}: {more} for {want}");
                            assert_eq!(of_bore(&b), of_bore(out.body()), "{what}");
                            println!("BORE {what}: built");
                        }
                        Err(e) => {
                            println!("BORE {what}: {e:?}");
                            assert!(thin < 3e-4, "{what}: {e:?}");
                            assert!(
                                matches!(
                                    e,
                                    BetweenError::NoFloor { .. } | BetweenError::InTheWay { .. }
                                ),
                                "{what}: {e:?}"
                            );
                        }
                    }
                }
            }
        }
    }
}
