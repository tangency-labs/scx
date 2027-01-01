// Written for solidcorex. Apache-2.0.
//! The round between two boss walls (issue 610, row `PF9816`) against what stands close to it:
//! the filling's volume over a table of radii, gaps and heights by adding up columns, features
//! just above and just below the resolution, a wall held as a net, a later move of the joined
//! top, points close to the plane through both axes, tops a hair apart, and the size a refusal
//! names where a second gap is asked.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use scx_blend::{BetweenError, blend_between};
use scx_brep::op::{Cx, NoTrace, Outcome, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_local::Motion;
use scx_num::budget::Stop;
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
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
pub(crate) fn by_columns([a, b]: [f64; 2], d: f64, balls: [f64; 2]) -> f64 {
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

/// One wall held as a net beside one held as its cylinder is read as the cylinder it follows: the
/// rounds are those between the two cylinders, and add the section worked out by hand times the
/// height. Where nets may not be read so it is refused, naming its face.
#[test]
fn a_wall_held_as_a_net_is_read_as_its_cylinder() {
    let b = bosses([15.0, 15.0], 40.0, [30.0, 30.0]);
    let sides = [walls(&b, [0.0, 0.0], 15.0), walls(&b, [40.0, 0.0], 15.0)];
    let plain = run(&b, &[ask(sides.clone(), 10.0)]).unwrap();
    full_clean(plain.body(), "both cylinders");
    let want = 30.0 * by_columns([15.0, 15.0], 40.0, [10.0, 10.0]);
    close(vol(plain.body()) - vol(&b), want, 1e-9, "both cylinders");
    for side in &sides {
        let face = side[0];
        let net = as_nurbs(&b, face);
        assert!(matches!(
            net.face(face).unwrap().surface(),
            Surface::Nurbs(_)
        ));
        let out = run(&net, &[ask(sides.clone(), 10.0)]).unwrap();
        full_clean(out.body(), "beside a net");
        close(vol(out.body()) - vol(&b), want, 1e-9, "beside a net");
        assert_eq!(
            out.body().faces().count(),
            plain.body().faces().count(),
            "beside a net"
        );
        let (doc, stop, mut scratch) = (Document::default(), Stop::new(), Scratch::new());
        let settings = Settings::new().with_geometry_promotion_disabled(true);
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let e = blend_between(&net, &[ask(sides.clone(), 10.0)], &mut cx).unwrap_err();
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

/// Both orders of the two walls, asked for a ball of 10 on the side of `near` and 8 on the
/// other: whether the ball of 10 is on the side `front` points to, or the refusal.
fn side_of_ten(
    b: &Brep,
    [one, two]: &[Vec<FaceId>; 2],
    near: Point3,
    front: Vec3,
) -> [Result<bool, BetweenError>; 2] {
    [[one, two], [two, one]].map(|sides| {
        let sides = sides.map(Clone::clone);
        let out = run(b, &[ask_near(sides.clone(), 10.0, near), ask(sides, 8.0)])?;
        let ten = out.made.iter().find(|m| m.ask() == 0).unwrap();
        let Surface::Cylinder(c) = out.body().face(ten.face()).unwrap().surface() else {
            panic!("a round is a cylinder");
        };
        assert_eq!(c.radius().mm(), 10.0);
        Ok((c.frame().origin() - p3(0.0, 0.0, 0.0)).dot(front) > 0.0)
    })
}

/// The side a point is on is told from the stored numbers, the same whichever wall is named
/// first: a point within the resolution of the plane through both axes, or so far out that
/// rounding hides its side, is on neither.
#[test]
fn a_point_close_to_the_axes_plane_is_on_neither_side_in_both_orders() {
    let b = union(
        &union(&plate(), &cylinder([0.0; 3], UP, 15.0, 30.0)),
        &cylinder([24.0, 32.0, 0.0], UP, 15.0, 30.0),
    );
    let sides = [walls(&b, [0.0, 0.0], 15.0), walls(&b, [24.0, 32.0], 15.0)];
    // square to the plane, on the side of z x (B - A)
    let front = Vec3::new(-0.8, 0.6, 0.0);
    // the first lies 9.9999999996e-6 off the plane by its stored numbers, the second on it
    for near in [
        p3(13.0, 17.333_35, 10.0),
        p3(3_000_000_000_006.0, 4_000_000_000_008.0, 10.0),
        p3(f64::MAX, f64::MAX, 10.0),
    ] {
        for e in side_of_ten(&b, &sides, near, front) {
            assert_eq!(e, Err(BetweenError::NearBoth { at: near }), "{near:?}");
        }
    }
    let on = p3(12.0, 16.0, 10.0);
    for (near, off) in [(on, 1.01e-5), (on, 1.0), (p3(3e12, 4e12, 10.0), 100.0)] {
        for (sign, is_front) in [(1.0, true), (-1.0, false)] {
            let near = near + front * (sign * off);
            let got = side_of_ten(&b, &sides, near, front);
            assert_eq!(got, [Ok(is_front), Ok(is_front)], "{near:?}");
        }
    }
}

/// Axes that lean by the little that passes for parallel part far above the body: a point
/// between the planes of the two is on neither side, one past both is on its side, in both
/// orders.
#[test]
fn a_hair_of_lean_does_not_let_the_order_pick_the_side() {
    let lean = [0.0, 1e-10, 1.0];
    let b = union(
        &union(&plate(), &cylinder([0.0; 3], UP, 15.0, 30.0)),
        &cylinder([40.0, 0.0, 0.0], lean, 15.0, 30.0),
    );
    let sides = [walls(&b, [0.0, 0.0], 15.0), walls(&b, [40.0, 0.0], 15.0)];
    let Surface::Cylinder(c) = b.face(sides[1][0]).unwrap().surface() else {
        panic!("a boss's wall");
    };
    assert!((Vec3::from(c.frame().z()).y.abs() - 1e-10).abs() < 1e-14);
    let front = Vec3::new(0.0, 1.0, 0.0);
    // a million up the second axis is 1e-4 in front of the first's
    let near = |y: f64| p3(20.0, y, 1e6);
    for e in side_of_ten(&b, &sides, near(5e-5), front) {
        assert_eq!(e, Err(BetweenError::NearBoth { at: near(5e-5) }));
    }
    for (y, is_front) in [(2e-4, true), (-1e-4, false)] {
        let got = side_of_ten(&b, &sides, near(y), front);
        assert_eq!(got, [Ok(is_front), Ok(is_front)], "{y}");
    }
}

/// A wall in two faces, parted by two slots, whose cylinders are stored at the two ends of one
/// leaning axis: which of them comes first, and which wall is named first, does not pick the
/// side. A point far out that the plane through the axes passes over between the walls' ends is
/// on neither side, one clear of it is on its side.
#[test]
fn the_first_face_of_a_divided_wall_does_not_pick_the_side() {
    // 2^-34
    let l = 1.0 / 17_179_869_184.0;
    let base = union(&plate(), &cylinder([0.0; 3], UP, 15.0, 32.0));
    let up = cylinder([40.0, 0.0, 0.0], [0.0, l, 1.0], 15.0, 32.0);
    let down = cylinder([40.0, 32.0 * l, 32.0], [0.0, -l, -1.0], 15.0, 32.0);
    // the half that faces the other boss, and the one behind it
    let half = |b: &Brep, x: [f64; 2]| {
        let slots = [[-16.0, -14.0], [14.0, 16.0]];
        let half = cut(b, &block([x[0], -20.0, -5.0], [x[1], 20.0, 40.0]));
        slots.iter().fold(half, |b, y| {
            cut(&b, &block([39.0, y[0], -5.0], [41.0, y[1], 40.0]))
        })
    };
    let (behind, facing) = ([20.0, 40.0], [40.0, 60.0]);
    let mut first_stored = Vec::new();
    for [one, two] in [
        [half(&up, facing), half(&down, behind)],
        [half(&down, facing), half(&up, behind)],
        [half(&up, behind), half(&down, facing)],
        [half(&down, behind), half(&up, facing)],
    ] {
        let b = union(&union(&base, &one), &two);
        let one_wall: Vec<_> = b
            .faces()
            .filter_map(|f| match f.surface() {
                Surface::Cylinder(c) if c.frame().origin().x > 20.0 => {
                    Some((f.id(), c.frame().origin().z))
                }
                _ => None,
            })
            .collect();
        assert_eq!(one_wall.len(), 2);
        assert_ne!(one_wall[0].1, one_wall[1].1);
        first_stored.push(one_wall[0].1);
        let sides = [
            walls(&b, [0.0, 0.0], 15.0),
            one_wall.iter().map(|w| w.0).collect(),
        ];
        let told = |y: f64| {
            let near = p3(1_048_576.0, y, 16.0);
            side_of_ten(&b, &sides, near, Vec3::new(0.0, 1.0, 0.0))
        };
        // there the plane runs from y = 0 to 4.88e-5 between the walls' ends
        for (y, front) in [
            (1.0 / 65_536.0, None),
            (1.0 / 16_384.0, Some(true)),
            (-1.0 / 65_536.0, Some(false)),
        ] {
            let got = told(y);
            let at = p3(1_048_576.0, y, 16.0);
            let want = front.ok_or(BetweenError::NearBoth { at });
            assert_eq!(got, [want.clone(), want], "{y}");
        }
    }
    // either end's cylinder came first
    assert!(first_stored.contains(&0.0) && first_stored.contains(&32.0));
}

/// Tops within the resolution (1e-5 mm) become one flat face, no farther than it from either;
/// farther apart each keeps its own height, and the higher boss stands on above the filling.
#[test]
fn two_tops_a_hair_apart_are_one_only_within_the_resolution() {
    let (r, d, balls) = (15.0, 40.0, [10.0, 10.0]);
    let round = core::f64::consts::PI * r * r;
    let section = by_columns([r, r], d, balls);
    // the heights of the level planes above the plate, each with the farthest a corner of its
    // face lies off it
    let tops = |b: &Brep| {
        let mut out: Vec<[f64; 2]> = b
            .faces()
            .filter_map(|f| {
                let Surface::Plane(p) = f.surface() else {
                    return None;
                };
                let (z, n) = (p.frame().origin().z, Vec3::from(p.frame().z()));
                let off = f.uses().map(|u| (u.edge().start().point().z - z).abs());
                (n.z.abs() == 1.0 && z > 1.0).then(|| [z, off.fold(0.0, f64::max)])
            })
            .collect();
        out.sort_by(|a, b| a[0].total_cmp(&b[0]));
        out
    };
    for off in [1e-6, 5e-6, 1.1e-5, 1e-4, 1e-2] {
        for higher_first in [true, false] {
            let what = format!("{off} apart, the higher first: {higher_first}");
            let (low, high) = (30.0, 30.0 + off);
            let h = if higher_first {
                [high, low]
            } else {
                [low, high]
            };
            let b = bosses([r, r], d, h);
            let got = added(&b, [r, r], d, balls, &what).unwrap();
            let sides = [walls(&b, [0.0, 0.0], r), walls(&b, [d, 0.0], r)];
            let out = run(&b, &[ask(sides, 10.0)]).unwrap();
            let tops = tops(out.body());
            if off < 1e-5 {
                assert_eq!(tops.len(), 1, "{what}: {tops:?}");
                let [at, corner] = tops[0];
                assert!(corner <= off + 1e-12, "{what}: {tops:?}");
                assert!((low - 1e-12..=high + 1e-12).contains(&at), "{what}: {at}");
                // the filling and both bosses end at that height
                let want = at * section + round * (2.0 * at - low - high);
                assert!((got - want).abs() < 1e-6, "{what}: {got}, not {want}");
            } else {
                assert_eq!(tops.len(), 2, "{what}: {tops:?}");
                for ([at, corner], z) in tops.iter().zip([low, high]) {
                    assert!(
                        (at - z).abs() < 1e-12 && *corner < 1e-12,
                        "{what}: {tops:?}"
                    );
                }
                assert!((got - low * section).abs() < 1e-6, "{what}: {got}");
                // the part above the filling is the higher boss's whole wall and top
                let above = cut(
                    out.body(),
                    &block([-90.0, -90.0, -20.0], [130.0, 90.0, low]),
                );
                let left = vol(&above);
                assert!((left - round * off).abs() < 1e-6, "{what}: {left}");
            }
        }
    }
}

/// The size a refusal names fills its own gap: a gap asked before is filled already when it is
/// tried, one asked after it is not looked at and can still be refused.
#[test]
fn a_named_size_speaks_for_its_own_gap() {
    let post = |x: f64, y: f64, r: f64, h: f64| cylinder([x, y, 0.0], UP, r, h);
    let row = union(
        &bosses([15.0, 15.0], 40.0, [30.0, 30.0]),
        &post(0.0, 40.0, 15.0, 30.0),
    );
    // a post in the middle of the second gap
    let blocked = union(&row, &post(0.0, 20.0, 1.0, 12.0));
    let gaps = |b: &Brep| {
        let [a, c, e] = [[0.0, 0.0], [40.0, 0.0], [0.0, 40.0]].map(|p| walls(b, p, 15.0));
        [[a.clone(), c], [e, a]]
    };
    let named = |b: &Brep, balls: [f64; 2], at: usize| {
        let [first, second] = gaps(b);
        let mut asks = [ask(first, balls[0]), ask(second, balls[1])];
        let e = run(b, &asks).unwrap_err();
        let BetweenError::TooSmall { ask, fits, .. } = e else {
            panic!("{balls:?}: {e:?}");
        };
        assert_eq!(ask, at);
        assert!(e.to_string().contains("fills this gap"), "{e}");
        asks[at].size = scx_blend::Size::Radius(fits.unwrap());
        run(b, &asks)
    };
    for (balls, at) in [([3.0, 10.0], 0), ([10.0, 3.0], 1)] {
        let out = named(&row, balls, at).unwrap();
        full_clean(out.body(), "both gaps");
        assert_eq!(out.made.len(), 4);
    }
    let e = named(&blocked, [3.0, 10.0], 0).unwrap_err();
    assert!(matches!(e, BetweenError::InTheWay { .. }), "{e:?}");
}

/// Under any budget a ball that is too small is refused as that, or as a spent budget; a size is
/// named only where the budget lasted for its trial, and then the same one.
#[test]
fn a_budget_that_ends_in_a_trial_names_no_size() {
    use scx_brep::Document;
    use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
    let b = bosses([15.0, 15.0], 40.0, [30.0, 30.0]);
    let sides = [walls(&b, [0.0, 0.0], 15.0), walls(&b, [40.0, 0.0], 15.0)];
    let asks = [ask(sides, 3.0)];
    let (doc, stop) = (Document::default(), Stop::new());
    let mut named = Vec::new();
    for limit in (0..24).map(|i| 1_u64 << i) {
        let (settings, mut scratch) = (Settings::new().with_budget(limit), Scratch::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        match blend_between(&b, &asks, &mut cx).unwrap_err() {
            BetweenError::TooSmall { fits, .. } => named.push(fits.map(scx_num::units::Length::mm)),
            e => panic!("{limit}: {e:?}"),
        }
    }
    let first = named.iter().position(Option::is_some).unwrap();
    assert!(first > 0, "{named:?}");
    assert!(named[first..].iter().all(|r| *r == Some(5.84)), "{named:?}");
}
