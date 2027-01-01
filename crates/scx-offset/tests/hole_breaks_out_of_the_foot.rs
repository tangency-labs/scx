// Written for solidcorex. Apache-2.0.
//! Row PF12950, second part: a hole down a cone along its axis, open through the wall at the top or
//! half way up, and that wall, offset together until the hole breaks out of the foot too. Then the
//! hole's mouth crosses the foot's rim twice, and the edge between the hole and the wall runs through
//! the same two points: all three are cut there, and the wall is open to the foot.
//!
//! The cone stands about z, radius 28 at z -18 and 12 at z 8. The volumes are those of the plain cone
//! and the circles the hole and the cone share, summed up the height.

#![allow(
    missing_docs,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::error::ErrorKind;
use scx_num::fmath::{acos, cos, sin};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, offset_faces};
use scx_surface::Surface;

const FOOT: f64 = -18.0;
const TOP: f64 = 8.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn run<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The cone's radius at `z`, its wall moved out by `g`.
fn radius(g: f64, z: f64) -> f64 {
    let k: f64 = 16.0 / 26.0;
    28.0 - k * (z - FOOT) + g * (1.0 + k * k).sqrt()
}

/// The area two circles share, of radii `a` and `b` and centres `d` apart.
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

/// The volume of the cone with its wall moved out by `g`, less holes of radius `r` at `d` from its
/// axis: `holes` of them, clear of each other.
fn want(g: f64, d: f64, r: f64, holes: f64) -> f64 {
    let n = 20_000;
    let up = |i: i32| FOOT + (TOP - FOOT) * f64::from(i) / f64::from(n);
    let hole: f64 = (0..=n)
        .map(|i| {
            let weight = f64::from(if i == 0 || i == n { 1 } else { 2 + 2 * (i % 2) });
            weight * shared(radius(g, up(i)), r, d)
        })
        .sum::<f64>()
        * (TOP - FOOT)
        / f64::from(n)
        / 3.0;
    let [a, b] = [FOOT, TOP].map(|z| radius(g, z));
    PI * (TOP - FOOT) * (a * a + a * b + b * b) / 3.0 - holes * hole
}

/// The cone with holes of radius `r` at the places `at`; its seam at angle `turn` and each hole's at
/// `own`.
fn part(at: &[[f64; 2]], r: f64, [turn, own]: [f64; 2]) -> Brep {
    let x = |t: f64| Vec3::new(cos(t), sin(t), 0.0);
    let foot = Frame::new(Point3::new(0.0, 0.0, FOOT), Vec3::Z, x(turn)).unwrap();
    run(Proofs::Prove, |cx| {
        let height = mm(TOP - FOOT);
        let mut body = scx_make::cone(&foot, [mm(28.0), mm(12.0)], height, cx)
            .unwrap()
            .body;
        for [a, b] in at {
            let down = Frame::new(Point3::new(*a, *b, -60.0), Vec3::Z, x(own)).unwrap();
            let tool = scx_make::cylinder(&down, mm(r), mm(120.0), cx)
                .unwrap()
                .body;
            body = boolean(&body, &tool, BooleanOp::Subtract, cx).unwrap().body;
        }
        body
    })
}

/// The cone's wall and the holes' sides, each to be offset by its distance.
fn asks(body: &Brep, wall: f64, hole: f64) -> Vec<(FaceId, Length)> {
    let by = |s: &Surface| match s {
        Surface::Cone(_) => Some(wall),
        Surface::Cylinder(_) => Some(hole),
        _ => None,
    };
    body.faces()
        .filter_map(|f| Some((f.id(), by(f.surface())?)))
        .filter(|(_, by)| *by != 0.0)
        .map(|(f, by)| (f, mm(by)))
        .collect()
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

/// A hole of radius `r` at `d` from the axis and the wall, both by `by`, in both modes and orders: the
/// volume, the faces, and the two corners where the hole's mouth meets the rim.
fn breaks_out(d: f64, r: f64, by: f64, seams: [f64; 2]) {
    let given = part(&[[d, 0.0]], r, seams);
    let (rim, r) = (radius(by, FOOT), r - by);
    let want = want(by, d, r, 1.0);
    let x = (d * d + rim * rim - r * r) / (2.0 * d);
    let y = (rim * rim - x * x).sqrt();
    let mut asks = asks(&given, by, by);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for _ in 0..2 {
            asks.reverse();
            let what = format!("hole {r} at {d}, seams {seams:?}, {proofs:?}");
            let made = run(proofs, |cx| {
                offset_faces(&given, &asks, Join::Extend, cx)
                    .unwrap_or_else(|e| panic!("{what}: {e:?}"))
            })
            .body;
            held(&made, proofs, want, &what);
            assert_eq!(made.faces().count(), 4, "{what}");
            for side in [y, -y] {
                let corner = Point3::new(x, side, FOOT);
                let near = |p: Point3| p.distance(corner) < 1e-6;
                let at = made.vertices().filter(|v| near(v.point()));
                assert_eq!(at.count(), 1, "{what}: one corner at {corner:?}");
            }
        }
    }
}

/// Open at the top already: the wall and the hole's side are then each one loop from foot to top.
#[test]
fn a_hole_open_at_the_top_breaks_out_of_the_foot() {
    // under the hole, in its side, and away from it
    for seams in [
        [0.0, 0.0],
        [0.2, 0.613],
        [0.6131, PI],
        [2.0, 0.0],
        [PI, 0.613],
    ] {
        breaks_out(18.0, 7.0, -1.5, seams);
    }
    for turn in [0.0, 2.0] {
        breaks_out(15.0, 10.0, -1.5, [turn, 1.226]);
    }
}

/// Closed inside the wall before: its loop on the wall joins the foot's rim, and the wall still runs
/// round its axis over the hole. A seam of the hole or of the wall below the foot goes.
#[test]
fn a_hole_closed_in_the_wall_breaks_out_of_the_foot() {
    for turn in [0.0, 0.6131, PI] {
        for own in [0.0, 0.613, PI] {
            breaks_out(22.0, 3.0, -1.5, [turn, own]);
        }
    }
}

/// Two holes on two sides break out in one call: the wall comes apart into two faces.
#[test]
fn two_holes_break_out_of_the_foot() {
    let given = part(&[[17.0, 0.0], [0.0, -17.0]], 6.0, [2.0, 0.613]);
    let want = want(-2.5, 17.0, 8.5, 2.0);
    // clear of each other
    assert!(17.0 * 2.0_f64.sqrt() > 2.0 * 8.5);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let made = run(proofs, |cx| {
            offset_faces(&given, &asks(&given, -2.5, -2.5), Join::Extend, cx).unwrap()
        });
        held(&made.body, proofs, want, "two holes");
        assert_eq!(made.body.faces().count(), 6);
    }
}

/// The hole alone grows, the wall stays: 1e-3 short of the rim it is left closed at the foot, 1e-3 past
/// it and well past it breaks out, with the wall's own seam under the hole or away from it.
#[test]
fn a_hole_grown_alone_just_short_of_the_rim_and_past_it() {
    for seams in [[2.0, 0.613], [0.0, PI], [0.0, 0.0]] {
        for d in [-1e-3, 1e-3, 0.7] {
            // the rim is 28 at the foot, and the top's, 12, is far from the hole
            let r = 28.0 - 21.0 + d;
            let given = part(&[[21.0, 0.0]], 6.0, seams);
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let what = format!("{d} past the rim, seams {seams:?}, {proofs:?}");
                let made = run(proofs, |cx| {
                    offset_faces(&given, &asks(&given, 0.0, 6.0 - r), Join::Extend, cx)
                        .unwrap_or_else(|e| panic!("{what}: {e:?}"))
                });
                held(&made.body, proofs, want(0.0, 21.0, r, 1.0), &what);
                assert_eq!(made.body.faces().count(), 4, "{what}");
            }
        }
    }
}

/// Every budget gives the body or says that it was spent, and never that a loop crosses itself.
#[test]
fn a_short_budget_ends_the_breakout_as_spent() {
    let given = part(&[[18.0, 0.0]], 7.0, [2.0, 0.613]);
    let asks = asks(&given, -1.5, -1.5);
    let moved = |limit: u64| {
        let (doc, settings) = (Document::default(), Settings::new().with_budget(limit));
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        match offset_faces(&given, &asks, Join::Extend, &mut cx) {
            Ok(_) => true,
            Err(e) => {
                assert_eq!(e.kind(), ErrorKind::Exhausted, "{limit}: {e:?}");
                false
            }
        }
    };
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

/// The work a breakout reports buys the same breakout, and a unit less does not: the hole alone and
/// both walls, with the cone's seam under the hole, at its side and away from it.
#[test]
fn the_reported_work_buys_the_breakout() {
    for (wall, hole) in [(0.0, -1.7), (-1.5, -1.5)] {
        for turn in [0.0, 0.2, 0.6, 2.0] {
            let given = part(&[[21.0, 0.0]], 6.0, [turn, 0.613]);
            let asks = asks(&given, wall, hole);
            let moved = |limit: u64| {
                let (doc, settings) = (Document::default(), Settings::new().with_budget(limit));
                let (mut scratch, stop) = (Scratch::new(), Stop::new());
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let made = offset_faces(&given, &asks, Join::Extend, &mut cx);
                (made.map(|d| d.report.work), scratch.charged())
            };
            let what = format!("wall {wall}, hole {hole}, seam {turn}");
            let (work, charged) = moved(1 << 32);
            let work = work.unwrap();
            assert_eq!(work, charged, "{what}");
            let (again, _) = moved(work);
            assert_eq!(again.unwrap(), work, "{what}");
            let (short, told) = moved(work - 1);
            assert_eq!(short.unwrap_err().kind(), ErrorKind::Exhausted, "{what}");
            assert!(told >= work, "{what}: {told} told of {work}");
        }
    }
}
