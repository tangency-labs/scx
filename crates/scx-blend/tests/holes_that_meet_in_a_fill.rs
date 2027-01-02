// Written for solidcorex. Apache-2.0.
//! Straight holes under a concave blend that goes over their mouths (scx issue 4036): two that cross inside the fill,
//! one that rises out of it, and blind ones that lean by little (scx issue 1089). Each part is the same whichever is
//! made first, the blend or the holes.

#![allow(clippy::unwrap_used, clippy::panic)]

use scx_blend::BlendOptions;
use scx_brep::Brep;
use scx_brep::op::Settings;
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::vector3d::{Point3, Vec3};

use crate::sc::b3::{
    block, chamfer, chamfer_ask, close, cut, edge_near, extrude_on, fillet, frame, full_clean, mm,
    p3, polygon, round_ask, shells, union, vol, with_cx,
};
use crate::sc::b5::with_settings;

/// A bar 30 along y: a floor at z 10 for x < 15, and behind it a wall from (15, 10) up to (15 - `lean`, 18).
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

/// A rod of radius `r` about the line through `c` along `d`, from `back` before `c` to `ahead` past it.
fn rod(c: Point3, d: [f64; 3], r: f64, [back, ahead]: [f64; 2]) -> Brep {
    let d = Vec3::new(d[0], d[1], d[2]);
    let z = d * (1.0 / d.length());
    let x = z.cross(if z.z.abs() > 0.9 { Vec3::Y } else { Vec3::Z });
    let at = frame(c - z * back, z, x * (1.0 / x.length()));
    with_cx(|cx| scx_make::cylinder(&at, mm(r), mm(back + ahead), cx))
        .unwrap()
        .body
}

/// The wall of `lean` with `holes` and then its foot blended, beside its foot first and then the holes.
fn alike(lean: f64, holes: &[Brep], (size, round): (f64, bool), what: &str) {
    let what = format!("{what}, lean {lean}, size {size}, round {round}");
    let foot = |b: &Brep| {
        let at = [p3(15.0, 2.0, 10.0)];
        let made = if round {
            fillet(b, &at, size)
        } else {
            chamfer(b, &at, size)
        };
        made.unwrap_or_else(|e| panic!("{what}: {e}"))
    };
    let all = |b: &Brep| holes.iter().fold(b.clone(), |b, h| cut(&b, h));
    let (made, first) = (foot(&all(&bar(lean))), all(&foot(&bar(lean))));
    full_clean(&made, &what);
    close(vol(&made), vol(&first), 1e-9, &what);
    assert_eq!(shells(&made), shells(&first), "{what}");
    assert_eq!(made.faces().count(), first.faces().count(), "{what}");
}

/// Two holes side by side in the wall whose lines cross in front of it, inside the fill: behind the crossing each goes
/// on to the fill's face, in either order.
#[test]
fn two_holes_that_cross_in_the_fill_both_come_out_of_it() {
    for lean in [0.0, 2.0] {
        let x = 15.0 - 2.0 * lean / 8.0;
        let one = rod(p3(x, 13.8, 12.0), [1.0, -1.0, 0.0], 0.5, [12.0, 8.0]);
        let other = rod(p3(x, 16.2, 12.0), [1.0, 1.0, 0.0], 0.5, [12.0, 8.0]);
        for blend in [(5.0, true), (3.0, false), (4.0, false)] {
            alike(lean, &[one.clone(), other.clone()], blend, "one, other");
            alike(lean, &[other.clone(), one.clone()], blend, "other, one");
        }
    }
}

/// A hole that rises steeply out of a chamfer, its mouth partly above it.
#[test]
fn a_hole_that_rises_out_of_a_chamfer_past_its_upper_edge_is_built() {
    for (lean, z) in [(2.0, 12.5), (4.0, 11.5), (4.0, 12.5)] {
        let c = p3(15.0 - (z - 10.0) * lean / 8.0, 15.0, z);
        let hole = rod(c, [1.0, 0.0, -0.6], 0.8, [12.0, 25.0]);
        alike(lean, &[hole], (3.0, false), &format!("at {z}"));
    }
}

/// The rows of issue 1089: a blind hole of 0.5 in the floor 2 from the wall, 5 deep along itself, that leans by 0.001 to
/// 0.3 along the edge, from the wall or to it, under a round and a chamfer of 3, and a round by a chord of 3. What the hole takes of the fill is an
/// integral over its mouth, an ellipse: it runs up to the lower `t` with (u - k t)^2 + (r - t)^2 = r^2 under a round of r,
/// with `k` the lean off the wall and `u` the distance to the round's edge on the floor, and to u / (1 + k) under
/// the chamfer.
#[test]
fn a_blind_hole_that_leans_by_little_stays_open_through_the_fill() {
    let step = union(
        &block([0.0, 0.0, 0.0], [40.0, 30.0, 20.0]),
        &block([0.0, 0.0, 20.0], [40.0, 10.0, 30.0]),
    );
    let (r, pi) = (0.5, core::f64::consts::PI);
    for proofs in [Proofs::Sample, Proofs::Prove] {
        for (along, off) in [
            (0.0, 0.0),
            (0.001, 0.0),
            (0.02, 0.0),
            (0.1, 0.0),
            (0.3, 0.0),
            (0.0, 0.1),
            (0.0, -0.1),
        ] {
            let lean: f64 = along + off;
            let (sin, cos) = (fmath::sin(lean), fmath::cos(lean));
            let d = if off == 0.0 {
                [sin, 0.0, cos]
            } else {
                [0.0, sin, cos]
            };
            let hole = rod(p3(20.0, 12.0, 20.0), d, r, [5.0, 9.0]);
            // a round by its chord of 3 is one of 3 / sqrt 2
            for (size, round) in [(3.0, true), (3.0 / 2f64.sqrt(), true), (3.0, false)] {
                let what = format!("along {along}, off {off}, {size}, round {round}, {proofs:?}");
                let k = if off == 0.0 { 0.0 } else { sin / cos };
                // the mouth's half axes along the edge and off it
                let (a, b) = if off == 0.0 {
                    (r / cos, r)
                } else {
                    (r, r / cos)
                };
                let n = 20_000;
                let open: f64 = (0..n)
                    .map(|i| {
                        let phi = pi * ((f64::from(i) + 0.5) / f64::from(n) - 0.5);
                        let u = (size - 2.0 - b * fmath::sin(phi)).max(0.0);
                        let t = if round {
                            let (p, q) = (1.0 + k * k, size + k * u);
                            (q - (q * q - p * u * u).sqrt()) / p
                        } else {
                            u / (1.0 + k)
                        };
                        2.0 * a * b * fmath::cos(phi) * fmath::cos(phi) * t * pi / f64::from(n)
                    })
                    .sum();
                let fill = size * size * if round { 1.0 - pi / 4.0 } else { 0.5 };
                let want = 28_000.0 + 40.0 * fill - pi * r * r * 5.0 - open;
                let part = cut(&step, &hole);
                let edge = vec![edge_near(&part, p3(1.0, 10.0, 20.0), 1e-6)];
                let ask = if round {
                    round_ask(edge, size)
                } else {
                    chamfer_ask(edge, size)
                };
                let settings = Settings::new().with_proofs(proofs);
                let made = with_settings(&settings, |cx| {
                    scx_blend::blend_with(&part, &[ask], &BlendOptions::default(), cx)
                });
                let made = made.unwrap_or_else(|e| panic!("{what}: {e}")).done.body;
                full_clean(&made, &what);
                close(vol(&made), want, 1e-9, &what);
                assert_eq!(made.faces().count(), 11, "{what}");
            }
        }
    }
}

/// A hole in the wall whose mouth lies in the column of a wide hole in the floor ends in that one: the same, whichever
/// of the two is cut first and however the part was put together, with its faces named in another order.
#[test]
fn a_hole_that_comes_out_in_a_wide_one_ends_there_however_the_part_was_made() {
    let along_y = frame(p3(0.0, 0.0, 0.0), Vec3::Y, Vec3::X);
    let floor = block([0.0, 0.0, 0.0], [30.0, 30.0, 10.0]);
    let side = [[15.0, -10.0], [11.0, -18.0], [30.0, -18.0], [30.0, -10.0]];
    let wall = extrude_on(&along_y, polygon(&side), vec![], 0.0, 30.0);
    let side = [[-1.0, -10.0], [-1.0, -19.0], [10.5, -19.0], [15.0, -10.0]];
    let air = extrude_on(&along_y, polygon(&side), vec![], -1.0, 31.0);
    let tall = block([0.0, 0.0, 0.0], [30.0, 30.0, 18.0]);
    let small = rod(p3(14.15, 15.0, 11.7), [1.0, 0.0, 0.0], 0.4, [0.9, 6.0]);
    let wide = |top: f64| rod(p3(13.0, 15.0, 2.0), [0.0, 0.0, 1.0], 1.5, [0.0, top - 2.0]);
    let foot = |b: &Brep| fillet(b, &[p3(15.0, 2.0, 10.0)], 5.0).unwrap_or_else(|e| panic!("{e}"));
    // the wide one's way up takes nothing of the wall
    let up = cut(&wide(30.0), &bar(4.0));
    let first = cut(&cut(&cut(&foot(&bar(4.0)), &small), &up), &wide(10.5));
    for (how, part) in [
        ("drawn", bar(4.0)),
        ("the wall on the floor", union(&floor, &wall)),
        ("the floor under the wall", union(&wall, &floor)),
        ("cut out", cut(&tall, &air)),
    ] {
        for small_first in [true, false] {
            let what = format!("{how}, the small one first {small_first}");
            let holed = if small_first {
                cut(&cut(&part, &small), &wide(10.5))
            } else {
                cut(&cut(&part, &wide(10.5)), &small)
            };
            let made = foot(&holed);
            full_clean(&made, &what);
            close(vol(&made), vol(&first), 1e-9, &what);
        }
    }
}

/// A hole in the wall and one in the floor whose lines cross in the fill, neither's mouth in the other's column: both
/// come out of it, whichever is cut first.
#[test]
fn a_hole_of_the_wall_and_one_of_the_floor_that_cross_both_come_out() {
    for lean in [0.0, 2.0] {
        let of_wall = rod(
            p3(15.0 - lean / 4.0, 15.0, 12.0),
            [1.0, 0.0, 0.0],
            0.3,
            [12.0, 8.0],
        );
        let of_floor = rod(p3(13.0, 15.2, 10.0), [0.0, 0.0, 1.0], 0.5, [5.0, 20.0]);
        for blend in [(4.5, true), (4.5, false)] {
            let holes = [of_wall.clone(), of_floor.clone()];
            alike(lean, &holes, blend, "wall, floor");
            let holes = [of_floor.clone(), of_wall.clone()];
            alike(lean, &holes, blend, "floor, wall");
        }
    }
}

/// A square hole whose roof leans from its floor, in a wall that leans by 2 over 8 (and the same ten times as large). It is the
/// same part from whichever corner the cutter is drawn and whichever way it is pulled. Its two lines, along the floor
/// and along the roof, depart alike from the other wall, and which one is taken may not hang on the faces' order:
/// - level, and off by 1e-6 at its far end: on along the hole, as if it were made after the blend;
/// - off by 0.002 (0.01998 at ten times the size), past 1e-5 within the fill though under 1e-4 as an angle: a taper,
///   square to the wall, as before scx issue 4036.
#[test]
fn a_square_hole_does_not_depend_on_the_corner_it_is_drawn_from() {
    let along_y = frame(p3(0.0, 0.0, 0.0), Vec3::Y, Vec3::X);
    for k in [1.0, 10.0] {
        let wall = [
            [0.0, 0.0],
            [30.0, 0.0],
            [30.0, -18.0],
            [13.0, -18.0],
            [15.0, -10.0],
            [0.0, -10.0],
        ];
        let wall = extrude_on(
            &along_y,
            polygon(&wall.map(|p| p.map(|x| x * k))),
            vec![],
            0.0,
            30.0 * k,
        );
        let drilled = |off: f64, start: usize, back: bool| {
            let mut side = [
                [5.0 * k, -11.0 * k],
                [25.0 * k, -11.0 * k],
                [25.0 * k, -13.0 * k - off],
                [5.0 * k, -13.0 * k],
            ];
            side.rotate_left(start);
            if back {
                // the same prism, pulled the other way
                let at = frame(p3(0.0, 16.0 * k, 0.0), Vec3::new(0.0, -1.0, 0.0), Vec3::X);
                let side = side.map(|[x, y]| [x, -y]);
                extrude_on(&at, polygon(&side), vec![], 0.0, 2.0 * k)
            } else {
                extrude_on(&along_y, polygon(&side), vec![], 14.0 * k, 16.0 * k)
            }
        };
        for round in [false, true] {
            let at = [p3(15.0 * k, 2.0 * k, 10.0 * k)];
            let foot = |b: &Brep, what: &str| {
                let made = if round {
                    fillet(b, &at, 5.0 * k)
                } else {
                    chamfer(b, &at, 5.0 * k)
                };
                made.unwrap_or_else(|e| panic!("{what}: {e}"))
            };
            let hair = if k > 1.0 { 0.01998 } else { 0.002 };
            for off in [0.0, 1e-6, hair] {
                let mut all = Vec::new();
                for start in 0..4 {
                    for back in [false, true] {
                        let what = format!(
                            "size {k}, round {round}, off {off}, start {start}, back {back}"
                        );
                        let made = foot(&cut(&wall, &drilled(off, start, back)), &what);
                        full_clean(&made, &what);
                        println!("{what}: {:.8}, {} faces", vol(&made), made.faces().count());
                        all.push((vol(&made), made.faces().count(), what));
                    }
                }
                let first = all[0].clone();
                for (v, n, what) in &all {
                    close(*v, first.0, 1e-12, what);
                    assert_eq!(*n, first.1, "{what}");
                }
                let along = vol(&cut(&foot(&wall, "plain"), &drilled(off, 0, false)));
                if off < 1e-5 {
                    // the line lies within 1e-6 of either wall, over no more than 2 by 10 of each
                    let what = format!("{}, after the blend", first.2);
                    assert!(
                        (first.0 - along).abs() <= 1e-9 * along + 20.0 * k * k * off,
                        "{what}: {} against {along}",
                        first.0
                    );
                } else if k > 1.0 {
                    let known = if round {
                        13_065_850.939_639_17
                    } else {
                        13_146_424.820_749_83
                    };
                    close(first.0, known, 1e-9, &first.2);
                }
            }
        }
    }
}

/// The same with a hole that runs down into the wall by 0.2, its roof off by 2e-5 to 5e-5 at its far end, in or out: on along
/// the hole, whichever corner the cutter is drawn from. Behind the mouth the hole's own void is opened, not the prism's,
/// whose roof is nearly the hole's there.
#[test]
fn a_sloping_square_hole_with_a_hair_in_its_roof_builds_from_every_corner() {
    let along_y = frame(p3(0.0, 0.0, 0.0), Vec3::Y, Vec3::X);
    for lean in [0.0, 2.0] {
        for off in [2e-5, 3e-5, 5e-5, -3e-5] {
            let drilled = |start: usize| {
                let mut side = [
                    [5.0, -13.0],
                    [25.0, -9.0],
                    [25.0, -11.0 - off],
                    [5.0, -15.0],
                ];
                side.rotate_left(start);
                extrude_on(&along_y, polygon(&side), vec![], 14.0, 16.0)
            };
            let at = [p3(15.0, 2.0, 10.0)];
            let after = cut(&fillet(&bar(lean), &at, 5.0).unwrap(), &drilled(0));
            let mut faces = None;
            for start in 0..4 {
                let what = format!("lean {lean}, off {off}, start {start}");
                let made = fillet(&cut(&bar(lean), &drilled(start)), &at, 5.0)
                    .unwrap_or_else(|e| panic!("{what}: {e}"));
                full_clean(&made, &what);
                // within 1e-5 of a prism 2 wide and under 10 long
                let (v, w) = (vol(&made), vol(&after));
                assert!((v - w).abs() <= 2e-4, "{what}: {v} against {w}");
                // the roof in the fill may be a plane of its own, off the hole's by that hair
                let n = made.faces().count();
                let more = n.checked_sub(after.faces().count());
                assert!(matches!(more, Some(0 | 1)), "{what}: {n} faces");
                assert_eq!(*faces.get_or_insert(n), n, "{what}");
            }
        }
    }
}
