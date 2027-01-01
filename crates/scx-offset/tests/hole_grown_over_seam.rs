// Written for solidcorex. Apache-2.0.
//! Row PF12950: a hole beside the seam of a round wall, and that wall, offset in one call, so that
//! the hole comes to lie over the seam. The seam stays where it is and is cut at the hole: before,
//! the hole's loop ran over it, and the body was handed back with a face the full check faults.
//!
//! The carriers stand about z, their seam turned by an angle: a shaft (radius 20, z -18 to 8), a
//! cone (radius 28 at z -18, 12 at z 8) and a ball of radius 28 about the origin. The hole or the
//! boss is a cylinder of radius 5 along x at z = -5, from x = 3 on. The volumes are those of the
//! plain carrier and the tool's chords in it, summed over the tool's disc.

#![allow(
    missing_docs,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::{PI, TAU};

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_local::Motion;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath::{acos, asin, cos, sin};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, offset_faces};
use scx_surface::Surface;

const FLOOR: f64 = 3.0;
const HEIGHT: f64 = -5.0;
const END: f64 = 35.0;

#[derive(Clone, Copy, Debug, PartialEq)]
enum Carrier {
    Shaft,
    Cone,
    Ball,
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn run<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The carrier's radius at `z`, its wall moved out by `g`.
fn radius(c: Carrier, g: f64, z: f64) -> f64 {
    let slope: f64 = 16.0 / 26.0;
    match c {
        Carrier::Shaft => 20.0 + g,
        Carrier::Cone => 28.0 - slope * (z + 18.0) + g * (1.0 + slope * slope).sqrt(),
        Carrier::Ball => ((28.0 + g) * (28.0 + g) - z * z).sqrt(),
    }
}

/// The carrier with its wall out by `g`, less a hole or with a boss of radius `r`.
fn want(c: Carrier, boss: bool, g: f64, r: f64) -> f64 {
    let whole = if c == Carrier::Ball {
        let r = 28.0 + g;
        4.0 / 3.0 * PI * r * r * r
    } else {
        let [a, b] = [radius(c, g, -18.0), radius(c, g, 8.0)];
        PI * 26.0 * (a * a + a * b + b * b) / 3.0
    };
    let chord = |rho: f64, turn: f64| {
        let y = rho * cos(turn);
        let x = radius(c, g, HEIGHT + rho * sin(turn));
        let x = (x * x - y * y).sqrt();
        if boss { END - x } else { FLOOR - x }
    };
    // Evenly spaced over the turn and Simpson's rule over the radius.
    let ring = |rho: f64| {
        let sum: f64 = (0..64).map(|i| chord(rho, TAU * f64::from(i) / 64.0)).sum();
        sum * TAU / 64.0 * rho
    };
    let n = 400;
    let h = r / f64::from(n);
    let disc: f64 = (0..=n)
        .map(|i| {
            let weight = if i == 0 || i == n {
                1.0
            } else if i % 2 == 1 {
                4.0
            } else {
                2.0
            };
            weight * ring(h * f64::from(i))
        })
        .sum::<f64>()
        * h
        / 3.0;
    whole + disc
}

fn seam_at(turn: f64) -> Vec3 {
    Vec3::new(cos(turn), sin(turn), 0.0)
}

fn part(c: Carrier, boss: bool, turn: f64) -> Brep {
    let foot = if c == Carrier::Ball { 0.0 } else { -18.0 };
    let at = Frame::new(Point3::new(0.0, 0.0, foot), Vec3::Z, seam_at(turn)).unwrap();
    let out = Frame::new(Point3::new(FLOOR, 0.0, HEIGHT), Vec3::X, Vec3::Y).unwrap();
    run(Proofs::Prove, |cx| {
        let round = match c {
            Carrier::Shaft => {
                scx_make::cylinder(&at, mm(20.0), mm(26.0), cx)
                    .unwrap()
                    .body
            }
            Carrier::Cone => {
                scx_make::cone(&at, [mm(28.0), mm(12.0)], mm(26.0), cx)
                    .unwrap()
                    .body
            }
            Carrier::Ball => scx_make::sphere(&at, mm(28.0), cx).unwrap().body,
        };
        let tool = scx_make::cylinder(&out, mm(5.0), mm(END - FLOOR), cx).unwrap();
        let op = if boss {
            BooleanOp::Union
        } else {
            BooleanOp::Subtract
        };
        boolean(&round, &tool.body, op, cx).unwrap().body
    })
}

fn is_tool(s: &Surface) -> bool {
    matches!(s, Surface::Cylinder(c) if c.radius().mm() < 10.0)
}

fn faces(b: &Brep, pick: impl Fn(&Surface) -> bool) -> Vec<FaceId> {
    b.faces()
        .filter(|f| pick(f.surface()))
        .map(scx_brep::Face::id)
        .collect()
}

fn is_wall(s: &Surface) -> bool {
    !matches!(s, Surface::Plane(_)) && !is_tool(s)
}

/// The carrier's one wall in `b`: its seam still runs along `turn`, and in how many pieces.
fn seam_pieces(b: &Brep, turn: f64) -> usize {
    let walls = faces(b, is_wall);
    assert_eq!(walls.len(), 1, "one wall");
    let wall = b.face(walls[0]).unwrap();
    let frame = match wall.surface() {
        Surface::Cylinder(c) => *c.frame(),
        Surface::Cone(c) => *c.frame(),
        Surface::Sphere(s) => *s.frame(),
        s => panic!("{s:?}"),
    };
    assert!(
        (frame.x().as_vec() - seam_at(turn)).length() < 1e-12,
        "the seam was turned to {:?}",
        frame.x()
    );
    b.edges()
        .filter(|e| e.fins().len() == 2 && e.fins().all(|f| f.face == walls[0]))
        .count()
}

/// The wall by `by[0]` and the tool's by `by[1]`, in both orders of the picks and both modes.
fn moved(c: Carrier, boss: bool, turn: f64, by: [f64; 2]) {
    let given = part(c, boss, turn);
    assert_eq!(seam_pieces(&given, turn), 1, "the hole starts off the seam");
    let r = if boss { 5.0 + by[1] } else { 5.0 - by[1] };
    let want = want(c, boss, by[0], r);
    let mut asks: Vec<(FaceId, Length)> = Vec::new();
    asks.extend(faces(&given, is_wall).iter().map(|&f| (f, mm(by[0]))));
    asks.extend(faces(&given, is_tool).iter().map(|&f| (f, mm(by[1]))));
    let back: Vec<_> = asks.iter().rev().copied().collect();
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for (order, asks) in [&asks, &back].into_iter().enumerate() {
            let mut made = vec![run(proofs, |cx| {
                offset_faces(&given, asks, Join::Extend, cx).unwrap().body
            })];
            if by[0] == by[1] {
                let picks: Vec<_> = asks.iter().map(|a| a.0).collect();
                let by = Motion::Offset(mm(by[0]));
                made.push(run(proofs, |cx| {
                    scx_local::move_faces(&given, &picks, by, cx).unwrap().body
                }));
            }
            for body in made {
                let what = format!("{c:?} boss {boss} seam {turn} by {by:?} {proofs:?}");
                held(&body, proofs, want, &what);
                assert_eq!(body.faces().count(), given.faces().count(), "{what}");
                assert_eq!(seam_pieces(&body, turn), 2, "{what}: cut at the hole");
                // The same step back: the hole leaves the seam, which is whole again. A hole that
                // leaves a ball's seam is still refused by name (`NoPoint`), whatever made the ball.
                if order > 0 || c == Carrier::Ball {
                    continue;
                }
                let mut asks: Vec<(FaceId, Length)> = Vec::new();
                asks.extend(faces(&body, is_wall).iter().map(|&f| (f, mm(-by[0]))));
                asks.extend(faces(&body, is_tool).iter().map(|&f| (f, mm(-by[1]))));
                let back = run(proofs, |cx| {
                    offset_faces(&body, &asks, Join::Extend, cx).unwrap().body
                });
                let what = format!("{what}, and back");
                held(&back, proofs, self::want(c, boss, 0.0, 5.0), &what);
                assert_eq!(seam_pieces(&back, turn), 1, "{what}");
            }
        }
    }
}

/// How far round the carrier's axis the rim of a hole or boss of radius `r` comes, the wall out by `g`.
fn widest(c: Carrier, g: f64, r: f64) -> f64 {
    let at = |t: f64| asin(r * cos(t) / radius(c, g, HEIGHT + r * sin(t)));
    if c == Carrier::Shaft {
        return at(0.0);
    }
    // one highest place on the rim's half towards +y
    let (mut lo, mut hi) = (-0.25 * TAU, 0.25 * TAU);
    for _ in 0..100 {
        let third = (hi - lo) / 3.0;
        if at(lo + third) < at(hi - third) {
            lo += third;
        } else {
            hi -= third;
        }
    }
    at(0.5 * (lo + hi))
}

/// The part's hole or boss of radius 5 grown to 6.5 + `off` and its wall moved in by 1.5, the seam where
/// a rim of radius 6.5 comes farthest round the axis.
fn beside_the_seam(c: Carrier, boss: bool, sign: f64, off: f64) {
    let turn = sign * widest(c, -1.5, 6.5);
    let given = part(c, boss, turn);
    let grown = if boss { 1.5 + off } else { -1.5 - off };
    let mut asks: Vec<(FaceId, Length)> = Vec::new();
    asks.extend(faces(&given, is_wall).iter().map(|&f| (f, mm(-1.5))));
    asks.extend(faces(&given, is_tool).iter().map(|&f| (f, mm(grown))));
    let want = want(c, boss, -1.5, 6.5 + off);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for _ in 0..2 {
            asks.reverse();
            let what = format!("{c:?} boss {boss} seam {turn} rim past it by {off} {proofs:?}");
            let made = run(proofs, |cx| {
                offset_faces(&given, &asks, Join::Extend, cx)
                    .unwrap_or_else(|e| panic!("{what}: {e:?}"))
            });
            held(&made.body, proofs, want, &what);
            assert_eq!(made.body.faces().count(), given.faces().count(), "{what}");
            let pieces = seam_pieces(&made.body, turn);
            if off != 0.0 {
                assert_eq!(pieces, if off > 0.0 { 2 } else { 1 }, "{what}");
            }
        }
    }
}

/// The rim only touches the seam: the hole neither enters it nor leaves it, whichever side it comes from.
#[test]
fn a_hole_or_boss_grown_until_it_touches_the_seam() {
    for c in [Carrier::Shaft, Carrier::Cone, Carrier::Ball] {
        for boss in [false, true] {
            for sign in [1.0, -1.0] {
                beside_the_seam(c, boss, sign, 0.0);
            }
        }
    }
}

/// The area discs of radii `a` and `b` share, their centres `d` apart.
fn shared(a: f64, b: f64, d: f64) -> f64 {
    if d >= a + b {
        return 0.0;
    }
    if d <= (a - b).abs() {
        return PI * a.min(b) * a.min(b);
    }
    let u = ((d * d + a * a - b * b) / (2.0 * d * a)).clamp(-1.0, 1.0);
    let v = ((d * d + b * b - a * a) / (2.0 * d * b)).clamp(-1.0, 1.0);
    let k = ((a + b + d) * (d + a - b) * (d - a + b) * (a + b - d)).max(0.0);
    a * a * acos(u) + b * b * acos(v) - 0.5 * k.sqrt()
}

/// A hole down the cone, along its axis and 22 from it, open at the wall: it and the wall grow until its
/// rim comes to the wall's seam, farthest round the axis at `asin(r / 22)`. The rim lies on the seam's line
/// there for more than the resolution, and is read as one touch: the seam stays, whichever side it is on.
#[test]
fn a_hole_down_a_cone_grown_until_it_touches_the_seam() {
    let (out, r) = (1.5, 4.5);
    // Simpson's rule up the cone.
    let n = 4000;
    let up = |i: i32| -18.0 + 26.0 * f64::from(i) / f64::from(n);
    let hole: f64 = (0..=n)
        .map(|i| {
            let weight = f64::from(if i == 0 || i == n { 1 } else { 2 + 2 * (i % 2) });
            weight * shared(radius(Carrier::Cone, out, up(i)), r, 22.0)
        })
        .sum::<f64>()
        * 26.0
        / f64::from(n)
        / 3.0;
    let [a, b] = [-18.0, 8.0].map(|z| radius(Carrier::Cone, out, z));
    let want = PI * 26.0 * (a * a + a * b + b * b) / 3.0 - hole;
    for turn in [1.0, -1.0].map(|sign| sign * asin(r / 22.0)) {
        let foot = Point3::new(0.0, 0.0, -18.0);
        let at = Frame::new(foot, Vec3::Z, seam_at(turn)).unwrap();
        let down = Frame::new(Point3::new(22.0, 0.0, -60.0), Vec3::Z, Vec3::X).unwrap();
        let given = run(Proofs::Prove, |cx| {
            let cone = scx_make::cone(&at, [mm(28.0), mm(12.0)], mm(26.0), cx).unwrap();
            let tool = scx_make::cylinder(&down, mm(3.0), mm(120.0), cx).unwrap();
            let less = BooleanOp::Subtract;
            boolean(&cone.body, &tool.body, less, cx).unwrap().body
        });
        let mut asks: Vec<(FaceId, Length)> = Vec::new();
        asks.extend(faces(&given, is_wall).iter().map(|&f| (f, mm(out))));
        asks.extend(faces(&given, is_tool).iter().map(|&f| (f, mm(3.0 - r))));
        for proofs in [Proofs::Prove, Proofs::Sample] {
            for _ in 0..2 {
                asks.reverse();
                let what = format!("seam {turn} {proofs:?}");
                let made = run(proofs, |cx| {
                    offset_faces(&given, &asks, Join::Extend, cx)
                        .unwrap_or_else(|e| panic!("{what}: {e:?}"))
                });
                held(&made.body, proofs, want, &what);
                seam_pieces(&made.body, turn);
            }
        }
    }
}

#[test]
fn a_hole_or_boss_grown_to_just_short_of_the_seam_or_just_over_it() {
    for boss in [false, true] {
        for sign in [1.0, -1.0] {
            for off in [-1e-4, -1e-5, 1e-6, 1e-5, 1e-4] {
                beside_the_seam(Carrier::Shaft, boss, sign, off);
            }
        }
    }
}

/// The least budget `moved` builds on, every other one tried on the way being told as spent.
fn least_grant(moved: impl Fn(u64) -> bool) {
    let (mut short, mut enough) = (0, 1 << 32);
    assert!(moved(enough) && !moved(short));
    while enough - short > 1 {
        let limit = u64::midpoint(short, enough);
        if moved(limit) {
            enough = limit;
        } else {
            short = limit;
        }
    }
}

/// Moving the picks turns the shaft's seam away and lays it back: whatever budget the edit is given, that
/// step is within it, and a budget that ends there ends the edit. It never leaves the seam turned.
#[test]
fn a_seam_laid_back_is_paid_for_by_the_edit() {
    let given = part(Carrier::Shaft, false, 0.35);
    let picks: Vec<_> = [faces(&given, is_wall), faces(&given, is_tool)].concat();
    least_grant(|limit| {
        let (doc, settings) = (Document::default(), Settings::new().with_budget(limit));
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        match scx_local::move_faces(&given, &picks, Motion::Offset(mm(-1.5)), &mut cx) {
            Ok(made) => {
                assert_eq!(seam_pieces(&made.body, 0.35), 2, "{limit}");
                true
            }
            Err(e) => {
                assert!(e.spent(), "{limit}: {e:?}");
                false
            }
        }
    });
}

/// A short budget is no word on a loop that touches the seam: it ends the edit as spent, and never as a
/// loop that crosses itself.
#[test]
fn a_touch_of_the_seam_is_told_apart_on_the_edit_s_budget() {
    let turn = widest(Carrier::Cone, -1.5, 6.5);
    let given = part(Carrier::Cone, false, turn);
    let picks: Vec<_> = [faces(&given, is_wall), faces(&given, is_tool)].concat();
    let asks: Vec<_> = picks.iter().map(|&f| (f, mm(-1.5))).collect();
    least_grant(|limit| {
        let (doc, settings) = (Document::default(), Settings::new().with_budget(limit));
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        match offset_faces(&given, &asks, Join::Extend, &mut cx) {
            Ok(_) => true,
            Err(e) => {
                let said = format!("{e:?}");
                assert!(!said.contains("LoopCrossesItself"), "{limit}: {said}");
                assert!(!said.contains("LoopsUnchecked"), "{limit}: {said}");
                false
            }
        }
    });
}

/// `body` is clean under the full check and has volume `want`.
fn held(body: &Brep, proofs: Proofs, want: f64, what: &str) {
    let read = run(proofs, |cx| {
        scx_check::check(body, cx, scx_check::Scope::Full).unwrap()
    });
    assert!(read.is_clean(), "{what}: {read:?}");
    let v = volume(
        body,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    assert!((v - want).abs() < 1e-7 * want, "{what}: {v} for {want}");
}

#[test]
fn a_shaft_and_its_cross_hole_grown_over_the_seam() {
    for turn in [-0.35, 0.35] {
        moved(Carrier::Shaft, false, turn, [-1.5, -1.5]);
        moved(Carrier::Shaft, false, turn, [-0.7, -1.9]);
    }
}

#[test]
fn a_shaft_and_its_cross_boss_grown_over_the_seam() {
    for turn in [-0.35, 0.35] {
        moved(Carrier::Shaft, true, turn, [-1.5, 1.5]);
    }
}

#[test]
fn a_cone_and_its_cross_hole_or_boss_grown_over_the_seam() {
    for turn in [-0.35, 0.35] {
        moved(Carrier::Cone, false, turn, [-1.5, -1.5]);
    }
    moved(Carrier::Cone, true, 0.35, [-1.5, 1.5]);
}

#[test]
fn a_ball_and_its_cross_hole_or_boss_grown_over_the_seam() {
    moved(Carrier::Ball, false, 0.2, [-1.5, -1.5]);
    moved(Carrier::Ball, false, 0.2, [1.5, -1.5]);
    moved(Carrier::Ball, true, 0.2, [-1.5, 1.5]);
}
