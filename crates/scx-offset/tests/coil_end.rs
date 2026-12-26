// Written for solidcorex. Apache-2.0.
//! The end face of a coil, or of a ring turned part of the way round, moved by Offset Face
//! (row PF8710).
//! A coil's long edges come round to the plane of its own end again in every turn, and an arc of
//! more than half a turn once on its far side. Moved outwards, the end was put on that crossing:
//! one whole turn went off the coil, the body clean (1 turn: 4.00677 for 255.33418).
//!
//! The truth is the volume before and the section times the path of the extension. A plane a
//! distance `d` off the end meets the part at radius `r` an angle `asin(d / r)` round the axis,
//! and the rise along the axis moves material but adds none: `d` past the end adds
//! `int w(r) r asin(d / r) dr`, `w(r)` the section's width along the axis.
#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::{PI, TAU};

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::Scope;
use scx_make::{Screw, ScrewAxis, Turn, revolve, screw};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath::asin;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, offset_faces};
use scx_planar::{Region, Segment};

fn run<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn volume(b: &Brep) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-10).unwrap()).with_about(Point3::ORIGIN);
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    mass(b, &spec, &mut scratch, &mut budget, &Stop::new())
        .unwrap()
        .volume
}

/// A section between the radii 9 and 11, its area, and its width at a radius.
struct Section {
    name: &'static str,
    region: Region,
    area_by_radius: f64,
    width: fn(f64) -> f64,
}

fn polygon(corners: &[[f64; 2]]) -> Region {
    let to = corners.iter().cycle().skip(1);
    let sides = corners
        .iter()
        .zip(to)
        .map(|(a, b)| Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1])));
    Region::new(
        sides.collect(),
        Vec::new(),
        Document::default().resolution(),
    )
    .unwrap()
}

fn square() -> Section {
    Section {
        name: "square",
        region: polygon(&[[9.0, -1.0], [11.0, -1.0], [11.0, 1.0], [9.0, 1.0]]),
        area_by_radius: 40.0,
        width: |_| 2.0,
    }
}

fn round() -> Section {
    let circle = Segment::circle(Point2::new(10.0, 0.0), 1.0, Sense::Forward);
    Section {
        name: "round",
        region: Region::new(vec![circle], Vec::new(), Document::default().resolution()).unwrap(),
        area_by_radius: 10.0 * PI,
        width: |r| 2.0 * (1.0 - (r - 10.0) * (r - 10.0)).max(0.0).sqrt(),
    }
}

/// A thread's trapezium, 2 wide at the root and 0.4 at the crest.
fn thread() -> Section {
    Section {
        name: "thread",
        region: polygon(&[[9.0, -1.0], [11.0, -0.2], [11.0, 0.2], [9.0, 1.0]]),
        // int (2 - 0.8 (r - 9)) r dr over [9, 11]
        area_by_radius: 40.0 - 0.8 * (2.0 * 9.0 + 8.0 / 3.0),
        width: |r| 2.0 - 0.8 * (r - 9.0),
    }
}

/// `int w(r) r asin(d / r) dr` over `[9, 11]`, by the midpoints of `r = 10 - cos(a)`, whose
/// integrand is smooth and periodic for all three sections' ends.
fn added(s: &Section, d: f64) -> f64 {
    let n = 4000;
    let step = PI / f64::from(n);
    (0..n)
        .map(|i| {
            let a = (f64::from(i) + 0.5) * step;
            let r = 10.0 - scx_num::fmath::cos(a);
            (s.width)(r) * r * asin(d / r) * scx_num::fmath::sin(a) * step
        })
        .sum()
}

/// The plane through the axis: its x is the radius and its y the axis.
fn meridian() -> Frame {
    Frame::new(Point3::ORIGIN, Vec3::new(0.0, -1.0, 0.0), Vec3::X).unwrap()
}

fn coil(s: &Section, pitch: f64, turns: f64) -> (Brep, [FaceId; 2]) {
    let motion = Screw {
        pitch,
        turns,
        law: Vec::new(),
    };
    let axis = ScrewAxis {
        origin: Point3::ORIGIN,
        direction: Vec3::Z,
    };
    let made = run(Proofs::Prove, |cx| {
        screw(&s.region, &meridian(), axis, &motion, cx)
    })
    .unwrap();
    let ends = [&made.faces.start, &made.faces.end].map(|f| *f.first().unwrap());
    (made.body, ends)
}

/// The part grown at `picks` by `d`: its volume is `s` through `angle` and each end's extension,
/// and the full check finds nothing.
fn grows(what: &str, body: &Brep, picks: &[FaceId], (s, angle, d): (&Section, f64, f64)) {
    let asks: Vec<_> = picks.iter().map(|&f| (f, Length::from_mm(d))).collect();
    let want = s.area_by_radius * angle + asks.iter().map(|_| added(s, d)).sum::<f64>();
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let what = format!("{} {what} by {d}, {proofs:?}", s.name);
        let made = run(proofs, |cx| offset_faces(body, &asks, Join::Extend, cx));
        let made = made.unwrap_or_else(|e| panic!("{what}: {e:?}")).body;
        let got = volume(&made);
        assert!((got - want).abs() < 1e-4, "{what}: {got} for {want}");
        if proofs == Proofs::Sample {
            // the same surfaces: one full check of a coil takes seconds
            continue;
        }
        let found = run(Proofs::Prove, |cx| scx_check::check(&made, cx, Scope::Full)).unwrap();
        assert!(
            found.list.is_empty() && found.undecided.is_empty(),
            "{what}: {found:?}"
        );
    }
}

/// The report's coil: diameter 20, pitch 8, a square of 2. 255.33418 and 757.98900,
/// and 154.80321 for the 0.6 of a turn that was refused.
#[test]
fn a_coils_end_moved_out_keeps_every_turn() {
    let s = square();
    for (turns, ends) in [(0.6, 2), (1.0, 2), (3.0, 1)] {
        let (body, picks) = coil(&s, 8.0, turns);
        for (&end, d) in picks.iter().zip([1.0, 2.0]).take(ends) {
            let what = format!("{turns} turns");
            grows(&what, &body, &[end], (&s, TAU * turns, d));
        }
    }
}

#[test]
fn both_ends_of_a_left_hand_coil_move_out_at_once_and_in() {
    let s = square();
    let (body, ends) = coil(&s, -8.0, 1.0);
    grows("left hand, both ends", &body, &ends, (&s, TAU, 1.0));
    grows("left hand, both ends", &body, &ends, (&s, TAU, -0.5));
}

/// A round wire's or a thread's walls are no cylinders and run on straight from the end, so its
/// extension is not the coil's (a wire's end is refused outwards, however short the coil): moved
/// in, both keep every turn.
#[test]
fn a_spring_and_a_thread_moved_in_keep_every_turn() {
    for s in [round(), thread()] {
        let (body, [start, _]) = coil(&s, 8.0, 1.0);
        grows("1 turn, start", &body, &[start], (&s, TAU, -0.5));
    }
}

/// The thread moved out by 1 keeps its turn. Its flanks run on straight, as the pin continues them
/// (149.87654 in both), not along the helix: that adds 0.0269 more than the helix would.
#[test]
fn a_thread_moved_out_keeps_every_turn() {
    let s = thread();
    let (body, [start, _]) = coil(&s, 8.0, 1.0);
    let asks = [(start, Length::from_mm(1.0))];
    let made = run(Proofs::Prove, |cx| {
        offset_faces(&body, &asks, Join::Extend, cx)
    });
    let got = volume(&made.unwrap().body) - s.area_by_radius * TAU;
    let want = added(&s, 1.0);
    assert!((got - want).abs() < 0.03, "{got} for {want}");
}

/// Short of half a turn, and past it: the crossing on the far side is on
/// the ring's arcs from there on.
#[test]
fn a_ring_turned_part_of_the_way_round_runs_on_from_its_end() {
    for s in [square(), round()] {
        for degrees in [90.0, 270.0] {
            let to = f64::to_radians(degrees);
            let made = run(Proofs::Prove, |cx| {
                revolve(&s.region, &meridian(), Turn::Partial { from: 0.0, to }, cx)
            })
            .unwrap();
            let ends = [made.faces.start.unwrap(), made.faces.end.unwrap()];
            for d in [1.0, -0.5] {
                grows(
                    &format!("{degrees} degrees"),
                    &made.body,
                    &ends[..1],
                    (&s, to, d),
                );
                grows(
                    &format!("{degrees} degrees"),
                    &made.body,
                    &ends[1..],
                    (&s, to, d),
                );
            }
        }
    }
}
