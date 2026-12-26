// Written for solidcorex. Apache-2.0.
//! The round between two boss walls that touch in a line (issue 610): the axes stand as far
//! apart as both radii together, or by up to eight zones more or less.
//!
//! What the rounds add is the closed form of walls apart, [`section_area`] at the distance the
//! axes have. The issue gives the bodies at distance 30 by their volume: [`ALONE`] and
//! [`JOINED`].

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BetweenError, BlendedBetween};
use scx_brep::op::Outcome;
use scx_brep::{Brep, EdgeId, FaceId};
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::math::Affine;
use scx_num::vector3d::Vec3;

use crate::between_faces::{
    ask, ask_near, both, moved, refused, run, section_area, tangent_to_both, walls,
};
use crate::sc::b3::{
    blend, block, close, cut, cylinder, faces, full_clean, p3, round_ask, shells, union, vol,
};

const UP: [f64; 3] = [0.0, 0.0, 1.0];

/// Radius of both posts, their height and the ball's radius in the issue's bodies.
const R: f64 = 15.0;
const HIGH: f64 = 30.0;
const BALL: f64 = 4.0;

/// The two posts that touch and nothing else, rounded.
const ALONE: f64 = 43_112.249_751;
/// The same, joined at their far sides over the heights 0 to 8.
const JOINED: f64 = 59_157.466_027;

/// Two posts of radii `r` and heights `h`, the second `d` along x.
fn posts(r: [f64; 2], d: f64, h: [f64; 2]) -> Brep {
    union(
        &cylinder([0.0; 3], UP, r[0], h[0]),
        &cylinder([d, 0.0, 0.0], UP, r[1], h[1]),
    )
}

/// `b` on a plate 120 x 80 x 10 whose top is at z = 0.
fn on_plate(b: &Brep, _: f64) -> Brep {
    union(&block([-45.0, -40.0, -10.0], [75.0, 40.0, 0.0]), b)
}

/// `b` with a bow round one side that joins the posts, `d` apart, at their far sides over the
/// heights 0 to 8. The issue does not say how its part joins them. This one is 10 mm wide all
/// along, covers 2300 mm^2 at 30 mm and grows with `d`, and with it the issue's three volumes
/// come out ([`JOINED`]).
fn joined(b: &Brep, d: f64) -> Brep {
    let bar = |x: [f64; 2], y: [f64; 2]| block([x[0], y[0], 0.0], [x[1], y[1], 8.0]);
    [
        bar([-30.0, 0.0], [-5.0, 5.0]),
        bar([-30.0, -20.0], [-5.0, 55.0]),
        bar([-30.0, d + 30.0], [45.0, 55.0]),
        bar([d + 20.0, d + 30.0], [-5.0, 55.0]),
        bar([d, d + 30.0], [-5.0, 5.0]),
    ]
    .iter()
    .fold(b.clone(), |b, part| union(&b, part))
}

/// The walls of posts of radii `r`, `d` apart.
fn sides(b: &Brep, r: [f64; 2], d: f64) -> [Vec<FaceId>; 2] {
    [walls(b, [0.0, 0.0], r[0]), walls(b, [d, 0.0], r[1])]
}

/// The edges a face of each side shares.
fn between(b: &Brep, [one, two]: &[Vec<FaceId>; 2]) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| {
            let on = |side: &[FaceId]| e.fins().any(|f| side.contains(&f.face));
            on(one) && on(two)
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// `b` with `edges` rounded by [`BALL`]: what is asked of walls that cross.
fn rounded(b: &Brep, edges: Vec<EdgeId>) -> Brep {
    blend(b, &[round_ask(edges, BALL)]).unwrap()
}

/// What `out` adds to `b`, once it is seen to be one clean solid with both rounds on it and
/// no edge left where the walls touched.
fn added(b: &Brep, out: &BlendedBetween, balls: [f64; 2], what: &str) -> f64 {
    let after = out.body();
    full_clean(after, what);
    assert_eq!(shells(after), 1, "{what}");
    assert_eq!(out.made.len(), 2, "{what}");
    for (m, ball) in out.made.iter().zip(balls) {
        tangent_to_both(after, m, ball, what);
    }
    vol(after) - vol(b)
}

/// The issue's bodies: the posts alone, on a plate and joined at their far sides. The rounds
/// add the same to each, and leave no trace of the line.
#[test]
fn the_known_volumes_are_built() {
    let two = posts([R, R], 2.0 * R, [HIGH, HIGH]);
    let more = HIGH * section_area([R, R], 2.0 * R, [BALL, BALL]);
    // the posts' ends, one face each with the filling's
    for (what, b, volume, solids, after) in [
        ("alone", two.clone(), ALONE, 2, 6),
        ("on a plate", on_plate(&two, 30.0), ALONE + 96_000.0, 1, 11),
        ("joined", joined(&two, 30.0), JOINED, 1, 17),
    ] {
        full_clean(&b, what);
        assert_eq!(
            b.regions().filter(|r| r.is_solid()).count(),
            solids,
            "{what}"
        );
        let s = sides(&b, [R, R], 2.0 * R);
        let out = run(&b, &[ask(s, BALL)]).unwrap_or_else(|e| panic!("{what}: {e:?}"));
        close(added(&b, &out, [BALL, BALL], what), more, 1e-8, what);
        let got = vol(out.body());
        assert!((got - volume).abs() < 1e-6, "{what}: {got}");
        assert_eq!(faces(out.body()), after, "{what}");
        assert_eq!(out.body().regions().filter(|r| r.is_solid()).count(), 1);
        let left = sides(out.body(), [R, R], 2.0 * R);
        assert_eq!(between(out.body(), &left), [], "{what}: the line is gone");
    }
}

/// The area two circles of radius [`R`] whose centres are `d` apart have in common.
fn lens(d: f64) -> f64 {
    let half = fmath::acos((d / (2.0 * R)).min(1.0));
    R * R * (2.0 * half - fmath::sin(2.0 * half))
}

/// The volume runs on through the touch, from walls that cross in edges, which `blend` rounds,
/// to walls apart: at each distance it is the closed form, and it only grows. The posts' circles
/// have a [`lens`] in common while they cross, which the closed form takes from both.
#[test]
fn the_volume_runs_on_from_crossing_walls_to_walls_apart() {
    let alone = |b: &Brep, _: f64| b.clone();
    // posts that nothing else joins are one body only as far as they touch
    for (what, made, last) in [
        ("on a plate", on_plate as fn(&Brep, f64) -> Brep, 1.0),
        ("joined", joined, 1.0),
        ("alone", alone, 1e-5),
    ] {
        let mut before = 0.0;
        let mut by_edge = 0;
        for off in [
            -1e-1, -1e-2, -1e-3, -1e-4, -8.1e-5, -7.9e-5, -5e-5, -2e-5, -1e-5, -1e-6, 0.0, 1e-6,
            1e-5, 2e-5, 5e-5, 7.9e-5, 8.1e-5, 1e-4, 1e-3, 1e-2, 1e-1,
        ] {
            if off > last {
                break;
            }
            let what = format!("{what} {off:e}");
            let d = 2.0 * R + off;
            let b = made(&posts([R, R], d, [HIGH, HIGH]), d);
            let s = sides(&b, [R, R], d);
            let got = match run(&b, &[ask(s.clone(), BALL)]) {
                Ok(out) => added(&b, &out, [BALL, BALL], &what),
                Err(e) => {
                    assert!(
                        matches!(e, BetweenError::SharedEdge { .. }),
                        "{what}: {e:?}"
                    );
                    assert!(off < -8e-5, "{what}");
                    by_edge += 1;
                    let out = rounded(&b, between(&b, &s));
                    full_clean(&out, &what);
                    vol(&out) - vol(&b)
                }
            };
            let area = section_area([R, R], d, [BALL, BALL]) + lens(d);
            close(got, HIGH * area, 1e-8, &what);
            let whole = vol(&b) + got;
            assert!(whole > before, "{what}: {before} {whole}");
            before = whole;
        }
        assert_eq!(by_edge, 5, "{what}");
    }
}

/// The issue's figures beside the touch: the posts alone while they cross, on a plate and joined
/// once they stand apart.
#[test]
fn the_figures_beside_the_touch() {
    for (d, volume) in [
        (29.0, 42_774.686_860),
        (29.999, 43_111.941_023),
        (29.9999, 43_112.218_881),
    ] {
        let b = posts([R, R], d, [HIGH, HIGH]);
        let got = vol(&rounded(&b, between(&b, &sides(&b, [R, R], d))));
        assert!((got - volume).abs() < 1e-6, "{d}: {got}");
    }
    for (d, plate, bow) in [
        (30.0001, 139_112.280_620, 59_157.504_896),
        (30.001, 139_112.558_418, 59_157.854_694),
    ] {
        let two = posts([R, R], d, [HIGH, HIGH]);
        for (b, volume) in [(on_plate(&two, d), plate), (joined(&two, d), bow)] {
            let out = run(&b, &[ask(sides(&b, [R, R], d), BALL)]).unwrap();
            let got = vol(out.body());
            assert!((got - volume).abs() < 1e-6, "{d}: {got}");
        }
    }
}

/// Walls of different radii and heights, balls of different sizes, tubes, a row and a ring of
/// posts, a body turned and moved far: each adds the closed form.
#[test]
fn other_walls_that_touch_are_filled() {
    for (r, h, balls) in [
        ([15.0, 10.0], [30.0, 30.0], [4.0, 4.0]),
        ([15.0, 15.0], [30.0, 20.0], [4.0, 9.0]),
        ([3.0, 40.0], [20.0, 30.0], [0.5, 6.0]),
        ([15.0, 15.0], [30.0, 30.0], [0.01, 200.0]),
    ] {
        let d = r[0] + r[1];
        for plate in [false, true] {
            let what = format!("{r:?} {h:?} {balls:?} {plate}");
            let two = posts(r, d, h);
            let b = if plate { on_plate(&two, d) } else { two };
            let s = sides(&b, r, d);
            let out = run(&b, &both(&s, balls[0], balls[1])).unwrap();
            let area = section_area(r, d, balls);
            close(
                added(&b, &out, balls, &what),
                h[0].min(h[1]) * area,
                1e-7,
                &what,
            );
        }
    }
    let more = HIGH * section_area([R, R], 2.0 * R, [BALL, BALL]);
    let two = posts([R, R], 2.0 * R, [HIGH, HIGH]);

    let bore = |x: f64| cylinder([x, 0.0, -5.0], UP, 14.5, 50.0);
    for (what, b) in [
        ("one tube", cut(&two, &bore(0.0))),
        ("two tubes", cut(&cut(&two, &bore(0.0)), &bore(30.0))),
    ] {
        let out = run(&b, &[ask(sides(&b, [R, R], 30.0), BALL)]).unwrap();
        close(added(&b, &out, [BALL, BALL], what), more, 1e-8, what);
    }

    let far = Affine::rotation(p3(3.0, -7.0, 2.0), Vec3::new(1.0, 2.0, -0.5), 1.1).unwrap();
    let turned = moved(&two, &far);
    let s = sides(&two, [R, R], 30.0);
    let out = run(&turned, &[ask(s, BALL)]).unwrap();
    let got = added(&turned, &out, [BALL, BALL], "turned");
    close(got, more, 1e-7, "turned");
}

/// Tubes whose walls are thinner than the filling runs into a post: it stays out of the bore, and
/// adds the closed form. The bore may go through, or end in the post.
#[test]
fn tubes_with_thin_walls_are_filled() {
    let more = HIGH * section_area([R, R], 2.0 * R, [BALL, BALL]);
    let two = posts([R, R], 2.0 * R, [HIGH, HIGH]);
    for thin in [0.2, 0.14, 0.01, 0.001] {
        let bore = |x: f64, from: f64| cylinder([x, 0.0, from], UP, R - thin, 50.0);
        let one = cut(&two, &bore(0.0, -5.0));
        for (how, b) in [
            ("one tube", one.clone()),
            ("two tubes", cut(&one, &bore(30.0, -5.0))),
            ("a cup", cut(&two, &bore(30.0, 12.0))),
        ] {
            let what = format!("{how}, {thin} thick");
            let out = run(&b, &[ask(sides(&b, [R, R], 30.0), BALL)])
                .unwrap_or_else(|e| panic!("{what}: {e:?}"));
            close(added(&b, &out, [BALL, BALL], &what), more, 1e-8, &what);
        }
    }
}

/// Three posts in a row, and three that touch each other all round: gap by gap, the walls as
/// the fillings before left them.
#[test]
fn several_touches_in_one_call() {
    let third = |x: f64, y: f64| cylinder([x, y, 0.0], UP, R, HIGH);
    let two = posts([R, R], 30.0, [HIGH, HIGH]);
    let up = 15.0 * 3.0_f64.sqrt();
    for (what, at, gaps, ball) in [
        ("a row", [60.0, 0.0], vec![[0, 1], [1, 2]], BALL),
        ("a ring", [15.0, up], vec![[0, 1], [1, 2], [2, 0]], 1.0),
    ] {
        let b = union(&two, &third(at[0], at[1]));
        let w = [[0.0, 0.0], [30.0, 0.0], at].map(|p| walls(&b, p, R));
        let asks: Vec<_> = gaps
            .iter()
            .map(|&[i, j]| ask([w[i].clone(), w[j].clone()], ball))
            .collect();
        let out = run(&b, &asks).unwrap_or_else(|e| panic!("{what}: {e:?}"));
        full_clean(out.body(), what);
        assert_eq!(out.made.len(), 2 * gaps.len(), "{what}");
        assert_eq!(out.body().regions().filter(|r| r.is_solid()).count(), 1);
        let more = gaps.len() as f64 * HIGH * section_area([R, R], 30.0, [ball, ball]);
        close(vol(out.body()) - vol(&b), more, 1e-7, what);
    }
    // in the ring a ball of 4 mm fills the middle from each side: the fillings meet
    let b = union(&two, &third(15.0, up));
    let w = [[0.0, 0.0], [30.0, 0.0], [15.0, up]].map(|p| walls(&b, p, R));
    let [one, two, three] = w;
    let e = refused(
        &b,
        &[ask([one, two.clone()], BALL), ask([two, three], BALL)],
    );
    assert_eq!(e, BetweenError::FillsMeet { ask: 1 });
}

/// What stands in the filling is refused though it stands on the very line the walls touch in,
/// where the filling runs through the posts' material and the union would swallow it.
#[test]
fn a_hole_or_a_pin_on_the_line_is_refused() {
    let two = posts([R, R], 30.0, [HIGH, HIGH]);
    let mut tried = 0;
    for (what, b) in [("alone", two.clone()), ("on a plate", on_plate(&two, 30.0))] {
        for y in [0.0, 0.3, -2.0] {
            for r in [0.05, 0.4] {
                let rod = |lo: f64, hi: f64| cylinder([R, y, lo], UP, r, hi - lo);
                for (how, with) in [
                    ("a hole through", cut(&b, &rod(-20.0, 40.0))),
                    ("a blind hole", cut(&b, &rod(20.0, 40.0))),
                    ("a void", cut(&b, &rod(10.0, 20.0))),
                    ("a pin", union(&b, &rod(0.0, 12.0))),
                    ("a pin that sticks out", union(&b, &rod(0.0, 40.0))),
                ] {
                    let what = format!("{what}: {how} of radius {r} at y {y}");
                    // a pin or a void that the posts hold or leave out whole changes nothing
                    if faces(&with) == faces(&b) {
                        continue;
                    }
                    tried += 1;
                    let e = refused(&with, &[ask(sides(&with, [R, R], 30.0), BALL)]);
                    assert!(
                        matches!(
                            e,
                            BetweenError::InTheWay { .. }
                                | BetweenError::NoFloor { .. }
                                | BetweenError::WallCut { .. }
                                | BetweenError::TwoSolids
                        ),
                        "{what}: {e:?}"
                    );
                }
            }
        }
    }
    assert_eq!(tried, 55);
}

/// What stays refused: one round alone, posts that do not touch and nothing else joins, walls
/// that cross in an edge, and walls too flat for the ball to come clear of the touch.
#[test]
fn the_other_refusals_stay() {
    let two = posts([R, R], 30.0, [HIGH, HIGH]);
    let s = sides(&two, [R, R], 30.0);
    let e = refused(&two, &[ask_near(s, BALL, p3(15.0, 5.0, 3.0))]);
    assert_eq!(e, BetweenError::OtherSideOpen { ask: 0 });

    for off in [2e-5, 1e-4, 1e-2, 1.0] {
        let b = posts([R, R], 30.0 + off, [HIGH, HIGH]);
        let e = refused(&b, &[ask(sides(&b, [R, R], 30.0 + off), BALL)]);
        assert_eq!(e, BetweenError::TwoSolids, "{off}");
    }
    let b = posts([R, R], 29.99, [HIGH, HIGH]);
    let s = sides(&b, [R, R], 29.99);
    let e = refused(&b, &[ask(s.clone(), BALL)]);
    let BetweenError::SharedEdge { edge } = e else {
        panic!("{e:?}");
    };
    assert!(between(&b, &s).contains(&edge));

    // 0.0001 mm: its contacts are 0.055 mm from the line, where the walls are 0.0002 mm apart
    let b = on_plate(&two, 30.0);
    let e = refused(&b, &[ask(sides(&b, [R, R], 30.0), 1e-4)]);
    assert_eq!(e, BetweenError::WallsCross);
    assert_eq!(e.kind(), ErrorKind::Unsupported);
}

/// The same ask gives the same body and names, and either wall may be named first.
#[test]
fn it_is_deterministic() {
    let b = posts([R, 10.0], 25.0, [HIGH, 20.0]);
    let s = sides(&b, [R, 10.0], 25.0);
    let [one, two] = [&s, &s].map(|s| run(&b, &[ask(s.clone(), BALL)]).unwrap());
    assert_eq!(one.made, two.made);
    assert_eq!(one.done.changes, two.done.changes);
    let text = |out: &BlendedBetween| scx_record::write_text(out.body()).unwrap();
    assert_eq!(text(&one), text(&two));
    let [first, second] = s;
    let turned = run(&b, &[ask([second, first], BALL)]).unwrap();
    let got = added(&b, &turned, [BALL, BALL], "the other wall first");
    close(got, vol(one.body()) - vol(&b), 1e-9, "either wall first");
}
