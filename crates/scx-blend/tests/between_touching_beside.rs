// Written for solidcorex. Apache-2.0.
//! The round between two boss walls that touch (issue 610, row `PF9867`) against what stands
//! close to it: the filling's volume over a table by adding up columns, what lies behind a wall
//! at the line, features from just above the resolution up, the side a point picks, a body far
//! out, both ways of proving, and a wall held as a net.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use scx_blend::{BetweenAsk, BetweenError, BlendedBetween, blend_between};
use scx_brep::op::{Cx, NoTrace, Outcome, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::math::Affine;
use scx_num::vector3d::Vec3;
use scx_surface::Surface;

use crate::between_faces::{ask, ask_near, bosses, moved, run, walls};
use crate::between_faces_beside::by_columns;
use crate::plan::as_nurbs;
use crate::sc::b3::{block, close, cut, cylinder, faces, full_clean, p3, union, vol};

const UP: [f64; 3] = [0.0, 0.0, 1.0];

/// The bosses of most tests: radii, the distance of their axes and their height.
const R: [f64; 2] = [15.0, 15.0];
const D: f64 = 30.0;
const HIGH: f64 = 30.0;
const BALLS: [f64; 2] = [4.0, 4.0];

fn sides(b: &Brep, r: [f64; 2], d: f64) -> [Vec<FaceId>; 2] {
    [walls(b, [0.0, 0.0], r[0]), walls(b, [d, 0.0], r[1])]
}

/// The first ball in front, the second behind.
fn asks(sides: [Vec<FaceId>; 2], d: f64, balls: [f64; 2]) -> [BetweenAsk; 2] {
    [
        ask_near(sides.clone(), balls[0], p3(d / 2.0, 5.0, 3.0)),
        ask_near(sides, balls[1], p3(d / 2.0, -5.0, 3.0)),
    ]
}

/// What `out` adds to `b`, once it is seen to be clean.
fn more(b: &Brep, out: &BlendedBetween, what: &str) -> f64 {
    full_clean(out.body(), what);
    assert!(out.warnings().is_empty(), "{what}: {:?}", out.warnings());
    assert_eq!(out.made.len(), 2, "{what}");
    vol(out.body()) - vol(b)
}

/// What the balls add to `b`, bosses of radii `r` at the origin and at `(d, 0)`.
fn added(b: &Brep, r: [f64; 2], d: f64, balls: [f64; 2], what: &str) -> Result<f64, BetweenError> {
    let out = run(b, &asks(sides(b, r, d), d, balls))?;
    Ok(more(b, &out, what))
}

/// The area circles of radii `a` and `b` whose centres are `d` apart have in common, which the
/// columns take away twice.
fn lens([a, b]: [f64; 2], d: f64) -> f64 {
    let cap = |r: f64, other: f64| {
        let turn = fmath::acos((((r - other) * (r + other) / d + d) / (2.0 * r)).min(1.0));
        r * r * (turn - fmath::sin(turn) * fmath::cos(turn))
    };
    if d < a + b {
        cap(a, b) + cap(b, a)
    } else {
        0.0
    }
}

/// Over radii, distances within eight zones of the touch, equal and unequal balls and unequal
/// heights the filling is the section times the lower height.
#[test]
fn the_filling_is_its_columns_over_a_table() {
    for r in [
        [15.0, 15.0],
        [15.0, 10.0],
        [40.0, 3.0],
        [2.0, 1.0],
        [55.0, 1.0],
    ] {
        for off in [-7e-5, -2e-5, 0.0, 2e-5, 7e-5] {
            let d = r[0] + r[1] + off;
            for balls in [[0.5, 0.5], [4.0, 1.0], [30.0, 30.0]] {
                for h in [[7.0, 7.0], [7.0, 3.0]] {
                    let what = format!("{r:?} {off:e} off, balls {balls:?}, heights {h:?}");
                    let b = bosses(r, d, h);
                    let got = added(&b, r, d, balls, &what).unwrap_or_else(|e| {
                        panic!("{what}: {e:?}");
                    });
                    let want = h[0].min(h[1]) * (by_columns(r, d, balls) + lens(r, d));
                    // the two bodies' volumes are read to 1e-12 of about 1e6
                    assert!((got - want).abs() < 2e-6, "{what}: {got}, not {want}");
                }
            }
        }
    }
}

/// Whatever is behind a wall at the line, the filling stays in the material before it: bores on
/// the axis and off it, a pocket with flat walls, a ball's hollow, a bore across, and a wall as
/// thin as 0.0002 mm. Either wall may be named first.
#[test]
fn the_filling_stays_out_of_what_is_behind_the_wall() {
    let b = bosses(R, D, [HIGH, HIGH]);
    let want = HIGH * by_columns(R, D, BALLS);
    for thin in [0.5_f64, 0.1, 0.01, 0.001, 0.0002] {
        let bore = |x: f64, r: f64| cylinder([x, 0.0, -20.0], UP, r, 60.0);
        // its corners stay under the wall too, by three quarters of `thin`
        let half = (7.0 * thin).sqrt();
        let pocket = block([5.0, -half, 4.0], [15.0 - thin, half, 40.0]);
        for (how, tool) in [
            ("a bore", bore(0.0, 15.0 - thin)),
            ("a bore off the axis", bore(12.0 - thin, 3.0)),
            ("a bore in the other", bore(18.0 + thin, 3.0)),
            ("a pocket", pocket),
            (
                "a bore across",
                cylinder([14.0 - thin, 40.0, 15.0], [0.0, -1.0, 0.0], 1.0, 80.0),
            ),
        ] {
            let what = format!("{how}, {thin} from the line");
            let with = cut(&b, &tool);
            // a bore across opens the wall beside the line, in the filling's way
            let got = added(&with, R, D, BALLS, &what);
            if how == "a bore across" {
                let e = got.unwrap_err();
                assert!(
                    matches!(
                        e,
                        BetweenError::EndNotSquare { .. }
                            | BetweenError::WallCut { .. }
                            | BetweenError::InTheWay { .. }
                    ),
                    "{what}: {e:?}"
                );
                continue;
            }
            let got = got.unwrap_or_else(|e| panic!("{what}: {e:?}"));
            close(got, want, 1e-8, &what);
            let [one, two] = sides(&with, R, D);
            let out = run(&with, &[ask([two, one], BALLS[0])]).unwrap();
            close(more(&with, &out, &what), want, 1e-8, &what);
        }
    }
}

/// What stands in the gap beside the line, on it or under it is refused by name down to a hair
/// above the resolution (1e-5 mm), whichever wall is named first. A slit or a hole that starts
/// part of the way up does not end the filling at its floor.
#[test]
fn a_feature_of_a_hair_at_the_line_is_refused() {
    let (mut tried, mut wrong) = (0, Vec::new());
    let b = bosses(R, D, [HIGH, HIGH]);
    for t in [1.1e-5, 1e-4, 1e-3, 1e-2] {
        let rod = |y: f64, lo: f64, r: f64| cylinder([15.0, y, lo], UP, r, 45.0);
        let found = [
            (
                "a slot under it",
                cut(&b, &block([14.0, -80.0, -t], [16.0, 80.0, 0.0])),
            ),
            (
                "a rib under it",
                union(&b, &block([14.0, -80.0, -1.0], [16.0, 80.0, t])),
            ),
            (
                "a slit along it",
                cut(&b, &block([14.0, 0.0, 5.0], [16.0, t, 40.0])),
            ),
            (
                "a slit beside it",
                cut(&b, &block([14.0, 0.02, 5.0], [16.0, 0.02 + t, 40.0])),
            ),
            (
                "a slit across it",
                cut(&b, &block([14.0, -80.0, 9.0], [16.0, 80.0, 9.0 + t])),
            ),
            ("a hole on it", cut(&b, &rod(0.0, 5.0, t))),
            ("a hole beside it", cut(&b, &rod(0.02, 5.0, t))),
            ("a hole in the floor", cut(&b, &rod(1.0, -40.0, t))),
            ("a pin beside it", union(&b, &rod(1.0, -2.0, t))),
        ];
        for (how, with) in found {
            let what = format!("{how} of {t}");
            // the thinnest rod beside the line stands clear between the walls, and cuts nothing
            if faces(&with) == faces(&b) {
                continue;
            }
            tried += 1;
            let [one, two] = sides(&with, R, D);
            for s in [[one.clone(), two.clone()], [two, one]] {
                match run(&with, &asks(s, D, BALLS)) {
                    Err(
                        BetweenError::NoFloor { .. }
                        | BetweenError::InTheWay { .. }
                        | BetweenError::WallCut { .. }
                        | BetweenError::EndNotSquare { .. },
                    ) => {}
                    Err(e) => wrong.push(format!("{what}: {e:?}")),
                    Ok(out) => {
                        let got = vol(out.body()) - vol(&with);
                        wrong.push(format!("{what}: filled, {got} more"));
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
    assert!(tried >= 33, "{tried}");
}

/// The ball a point picks is on the point's side with either wall named first, turned to a
/// skew position and 1e5 mm out on each axis.
#[test]
fn a_point_picks_its_side_far_out() {
    let (r, d, balls) = ([15.0, 10.0], 25.0, [6.0, 3.0]);
    let b = bosses(r, d, [HIGH, HIGH]);
    let turn = Affine::rotation(p3(3.0, -2.0, 7.0), Vec3::new(1.0, 2.0, 3.0), 0.7).unwrap();
    let shift = Affine::translation(Vec3::new(1e5, -1e5, 1e5));
    let there = moved(&moved(&b, &turn), &shift);
    let front = shift.apply(turn.apply(p3(15.0, 5.0, 3.0)));
    let middle = shift.apply(turn.apply(p3(15.0, 0.0, 3.0)));
    let [one, two] = sides(&b, r, d);
    let want = HIGH * by_columns(r, d, balls);
    for s in [[one.clone(), two.clone()], [two, one]] {
        let asked = [ask_near(s.clone(), balls[0], front), ask(s, balls[1])];
        let out = run(&there, &asked).unwrap();
        let got = more(&there, &out, "far out");
        assert!((got - want).abs() < 1e-3, "{got}, not {want}");
        let of_point = out.made.iter().find(|m| m.ask() == 0).unwrap();
        let face = out.body().face(of_point.face()).unwrap();
        let Surface::Cylinder(c) = face.surface() else {
            panic!("a round is a cylinder");
        };
        assert_eq!(c.radius().mm(), balls[0]);
        assert!((c.frame().origin() - middle).dot(front - middle) > 0.0);
    }
}

/// The same body under both ways of proving, thin wall or not.
#[test]
fn both_ways_of_proving_fill_the_same() {
    let b = bosses(R, D, [HIGH, HIGH]);
    let tube = cut(&b, &cylinder([0.0, 0.0, -20.0], UP, 14.95, 60.0));
    for b in [b, tube] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let (doc, stop) = (Document::default(), Stop::new());
            let settings = Settings::new().with_proofs(proofs);
            let mut scratch = Scratch::new();
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let out = blend_between(&b, &asks(sides(&b, R, D), D, BALLS), &mut cx).unwrap();
            let got = more(&b, &out, "either way");
            close(got, HIGH * by_columns(R, D, BALLS), 1e-8, "either way");
        }
    }
}

/// A wall held as a net is not read as the cylinder it follows, at the touch either.
#[test]
fn a_wall_held_as_a_net_is_refused() {
    let b = bosses(R, D, [HIGH, HIGH]);
    for side in sides(&b, R, D) {
        let face = side[0];
        let net = as_nurbs(&b, face);
        let e = run(&net, &[ask(sides(&b, R, D), BALLS[0])]).unwrap_err();
        assert_eq!(e, BetweenError::Wall { face });
    }
}
