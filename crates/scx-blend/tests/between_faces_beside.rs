// Written for solidcorex. Apache-2.0.
//! The round between two boss walls (issue 610, row `PF9816`) against what stands close to it:
//! the filling's volume over a table of radii, gaps and heights by adding up columns, features
//! just above and just below the resolution, a wall held as a net, and a later move of the
//! joined top.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use scx_blend::{BetweenError, blend_between};
use scx_brep::Brep;
use scx_brep::op::Outcome;
use scx_local::Motion;
use scx_num::math::Affine;
use scx_num::vector3d::Vec3;
use scx_surface::Surface;

use crate::between_faces::{ask, ask_near, bosses, moved, plate, run, walls};
use crate::plan::as_nurbs;
use crate::sc::b3::{block, close, cut, cylinder, full_clean, p3, union, vol, with_cx};

const UP: [f64; 3] = [0.0, 0.0, 1.0];

/// The integral of `sqrt(r^2 - u^2)` over `[lo, hi]`, by Simpson's rule in the angle.
fn under_arc(r: f64, lo: f64, hi: f64) -> f64 {
    const N: u32 = 2000;
    let [s, e] = [lo, hi].map(|u| scx_num::fmath::asin((u / r).clamp(-1.0, 1.0)));
    let step = (e - s) / f64::from(N);
    let sum: f64 = (0..=N)
        .map(|i| {
            let weight = match i {
                0 | N => 1.0,
                i if i % 2 == 1 => 4.0,
                _ => 2.0,
            };
            let c = scx_num::fmath::cos(s + step * f64::from(i));
            weight * r * r * c * c
        })
        .sum();
    sum * step / 3.0
}

/// The filling's section by columns: on each side what lies under the ball's arc between its
/// feet, less what lies under the two walls there.
fn by_columns([a, b]: [f64; 2], d: f64, balls: [f64; 2]) -> f64 {
    balls
        .iter()
        .map(|&r| {
            let sq = |x: f64| x * x;
            // the ball's centre lies where its distances from both walls agree
            let nearer_b = |x: f64| sq(a + r) - x * x > sq(b + r) - sq(x - d);
            let (mut lo, mut hi) = (-10.0 * (d + a + b + r), 10.0 * (d + a + b + r));
            for _ in 0..200 {
                let x = f64::midpoint(lo, hi);
                if nearer_b(x) {
                    lo = x;
                } else {
                    hi = x;
                }
            }
            let y = (sq(a + r) - lo * lo).sqrt();
            let (foot_a, foot_b) = (lo * a / (a + r), d + (lo - d) * b / (b + r));
            y * (foot_b - foot_a)
                - under_arc(r, foot_a - lo, foot_b - lo)
                - under_arc(a, foot_a, a)
                - under_arc(b, -b, foot_b - d)
        })
        .sum()
}

/// What `balls` add to `b`, bosses of radii `r` at the origin and at `(d, 0)`.
fn added(b: &Brep, r: [f64; 2], d: f64, balls: [f64; 2], what: &str) -> Result<f64, BetweenError> {
    let sides = [walls(b, [0.0, 0.0], r[0]), walls(b, [d, 0.0], r[1])];
    let asks = [
        ask_near(sides.clone(), balls[0], p3(d / 2.0, 5.0, 3.0)),
        ask_near(sides, balls[1], p3(d / 2.0, -5.0, 3.0)),
    ];
    let out = run(b, &asks)?;
    full_clean(out.body(), what);
    assert!(out.warnings().is_empty(), "{what}: {:?}", out.warnings());
    Ok(vol(out.body()) - vol(b))
}

/// Over radii, gaps from ten zones up, equal and unequal balls and unequal heights the filling
/// is the section times the lower height.
#[test]
fn the_filling_is_its_columns_over_a_table() {
    let mut built = 0;
    for r in [
        [15.0, 15.0],
        [15.0, 10.0],
        [3.0, 40.0],
        [2.0, 1.0],
        [0.5, 30.0],
    ] {
        for gap in [0.0001, 0.01, 0.5, 20.0] {
            let d = r[0] + r[1] + gap;
            for k in [[1.2, 1.2], [3.0, 1.3], [20.0, 6.0], [1000.0, 1000.0]] {
                let balls = k.map(|k| k * gap / 2.0);
                for h in [[7.0, 7.0], [7.0, 3.0]] {
                    let what = format!("{r:?} {gap} apart, balls {balls:?}, heights {h:?}");
                    match added(&bosses(r, d, h), r, d, balls, &what) {
                        Ok(got) => {
                            let want = h[0].min(h[1]) * by_columns(r, d, balls);
                            // the two bodies' volumes are read to 1e-12 of about 2e5
                            assert!((got - want).abs() < 1e-6, "{what}: {got}, not {want}");
                            built += 1;
                        }
                        Err(BetweenError::RollsThrough { .. } | BetweenError::Size { .. }) => {}
                        Err(e) => panic!("{what}: {e:?}"),
                    }
                }
            }
        }
    }
    assert!(built >= 120, "{built}");
}

/// Turned to a skew position and 1e5 mm out on each axis.
#[test]
fn the_same_far_out() {
    let (r, d, balls) = ([15.0, 10.0], 35.0, [10.0, 8.0]);
    let b = bosses(r, d, [30.0, 30.0]);
    let sides = [walls(&b, [0.0, 0.0], 15.0), walls(&b, [d, 0.0], 10.0)];
    let turn = Affine::rotation(p3(3.0, -2.0, 7.0), Vec3::new(1.0, 2.0, 3.0), 0.7).unwrap();
    let shift = Affine::translation(Vec3::new(1e5, -1e5, 1e5));
    let there = moved(&moved(&b, &turn), &shift);
    let near = |y: f64| shift.apply(turn.apply(p3(20.0, y, 3.0)));
    let asks = [
        ask_near(sides.clone(), balls[0], near(5.0)),
        ask_near(sides, balls[1], near(-5.0)),
    ];
    let out = run(&there, &asks).unwrap();
    full_clean(out.body(), "far out");
    let got = vol(out.body()) - vol(&there);
    let want = 30.0 * by_columns(r, d, balls);
    assert!((got - want).abs() < 1e-3, "{got}, not {want}");
}

/// What stands in the gap or under it is refused down to a hair above the resolution (1e-5 mm);
/// what is thinner is no feature of the body, and the filling is the whole one.
#[test]
fn a_feature_of_a_hair_in_the_gap_is_refused() {
    let (r, d, balls) = ([15.0, 15.0], 40.0, [10.0, 10.0]);
    let b = bosses(r, d, [30.0, 30.0]);
    let stepped = |t: f64| {
        let step = union(&plate(), &block([20.0, -60.0, -1.0], [100.0, 60.0, t]));
        let one = union(&step, &cylinder([0.0; 3], UP, 15.0, 30.0));
        union(&one, &cylinder([40.0, 0.0, 0.0], UP, 15.0, 30.0))
    };
    let slot = |t: f64| cut(&b, &block([19.0, -80.0, -t], [21.0, 80.0, 5.0]));
    let rib = |t: f64| union(&b, &block([19.0, -80.0, -1.0], [21.0, 80.0, t]));
    for t in [1.1e-5, 1e-4, 1e-3] {
        let found = [
            ("a slot", slot(t)),
            ("a rib", rib(t)),
            ("a step", stepped(t)),
            (
                "a slit",
                cut(&b, &block([20.0, -80.0, -4.0], [20.0 + t, 80.0, 5.0])),
            ),
            (
                "a hole",
                cut(&b, &cylinder([20.0, 0.0, -20.0], UP, t, 25.0)),
            ),
            (
                "a pin",
                union(&b, &cylinder([20.0, 0.0, -2.0], UP, t, 25.0)),
            ),
            // the front round bows to y = 5 between its feet
            (
                "a post into the round",
                union(&b, &cylinder([20.0, 6.0 - t, 0.0], UP, 1.0, 12.0)),
            ),
        ];
        for (what, b) in found {
            let e = added(&b, r, d, balls, what).unwrap_err();
            assert!(
                matches!(
                    e,
                    BetweenError::NoFloor { .. } | BetweenError::InTheWay { .. }
                ),
                "{what} of {t}: {e:?}"
            );
        }
        let clear = union(&b, &cylinder([20.0, 6.0 + t, 0.0], UP, 1.0, 12.0));
        let got = added(&clear, r, d, balls, "a post beside the round").unwrap();
        close(got, 30.0 * by_columns(r, d, balls), 1e-9, "beside a post");
    }
    for (what, b) in [
        ("a slot", slot(1e-6)),
        ("a rib", rib(1e-6)),
        ("a step", stepped(1e-6)),
    ] {
        let got = added(&b, r, d, balls, what).unwrap();
        close(got, 30.0 * by_columns(r, d, balls), 1e-9, what);
    }
}

/// A wall held as a net is not read as the cylinder it follows: refused, naming its face.
#[test]
fn a_wall_held_as_a_net_is_refused() {
    let b = bosses([15.0, 15.0], 40.0, [30.0, 30.0]);
    let sides = [walls(&b, [0.0, 0.0], 15.0), walls(&b, [40.0, 0.0], 15.0)];
    for side in &sides {
        let face = side[0];
        let net = as_nurbs(&b, face);
        assert!(matches!(
            net.face(face).unwrap().surface(),
            Surface::Nurbs(_)
        ));
        let e = run(&net, &[ask(sides.clone(), 10.0)]).unwrap_err();
        assert_eq!(e, BetweenError::Wall { face });
    }
}

/// Beside a hair of a post two large rounds meet again behind it: the larger ball is named, on
/// either side.
#[test]
fn rounds_that_meet_behind_a_thin_post_name_the_larger_ball() {
    let (r, d) = ([30.0, 1e-4], 31.0);
    let b = bosses(r, d, [5.0, 5.0]);
    for (balls, ask) in [([1e3, 2e3], 1), ([2e3, 1e3], 0)] {
        let e = added(&b, r, d, balls, "a thin post").unwrap_err();
        assert_eq!(e, BetweenError::TooLarge { ask }, "{balls:?}");
    }
}

/// The joined top is one face: moved up, bosses and filling grow together.
#[test]
fn the_joined_top_moves_as_one_face() {
    let (r, d, balls) = ([15.0, 10.0], 35.0, [10.0, 10.0]);
    let b = bosses(r, d, [30.0, 30.0]);
    let sides = [walls(&b, [0.0, 0.0], 15.0), walls(&b, [d, 0.0], 10.0)];
    let body = with_cx(|cx| blend_between(&b, &[ask(sides, 10.0)], cx))
        .unwrap()
        .into_body();
    let tops: Vec<_> = body
        .faces()
        .filter(|f| {
            f.uses()
                .all(|u| (u.edge().start().point().z - 30.0).abs() < 1e-9)
        })
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(tops.len(), 1);
    let up = Motion::Translate(Vec3::new(0.0, 0.0, 5.0));
    let higher = with_cx(|cx| scx_local::move_faces(&body, &tops, up, cx))
        .unwrap()
        .body;
    full_clean(&higher, "the top moved");
    let area = core::f64::consts::PI * (r[0] * r[0] + r[1] * r[1]) + by_columns(r, d, balls);
    close(vol(&higher) - vol(&body), 5.0 * area, 1e-9, "the top moved");
}
