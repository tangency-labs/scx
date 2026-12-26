// Written for solidcorex. Apache-2.0.
//! The end face of a coil, or of a ring turned part of the way round, moved by Offset Face
//! (rows PF8710, PF8816) and by a face's move (PF8753).
//! A coil's long edges come round to the plane of its own end again in every turn, and an arc of
//! more than half a turn once on its far side. Moved outwards, the end was put on that crossing:
//! one whole turn went off the coil, the body clean (1 turn: 4.00677 for 255.33418).
//!
//! The truth is the volume before and the section times the path of the extension. A plane a
//! distance `d` off the end meets the part at radius `r` an angle `asin(d / r)` round the axis,
//! and the rise along the axis moves material but adds none: `d` past the end adds
//! `int w(r) r asin(d / r) dr`, `w(r)` the section's width along the axis.
//!
//! That is where the walls run on round the axis. A wall that is no cylinder runs on straight, as the
//! pin continues it, and a round wire has no other: its end grows by [`straight`].
#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::{PI, TAU};

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::Scope;
use scx_local::Motion;
use scx_make::{LawPoint, Screw, ScrewAxis, Turn, revolve, screw};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Owed, Proofs};
use scx_num::fmath::asin;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, direct, offset_faces};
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

/// What a wall run on straight adds up to a plane `d` past the end, the section moved `off` from
/// the axis there and moving on by `opens` in each turn past the end. The tangent at radius `r` is `(k, r)` along the
/// radius and round the axis, `k = opens / TAU`: `y` past the end the point stands at the radius
/// `r + k y / r`, and the rise along the axis only shears the slice. So the slice there is
/// `int w (1 - k y / r^2) dr`.
fn straight(s: &Section, off: f64, opens: f64, d: f64) -> f64 {
    let n = 4000;
    let step = PI / f64::from(n);
    (0..n)
        .map(|i| {
            let a = (f64::from(i) + 0.5) * step;
            let x = 10.0 - scx_num::fmath::cos(a);
            let r = x + off;
            let slices = d - opens / TAU * d * d / (2.0 * r * r);
            (s.width)(x) * slices * scx_num::fmath::sin(a) * step
        })
        .sum()
}

/// The plane through the axis: its x is the radius and its y the axis.
fn meridian() -> Frame {
    Frame::new(Point3::ORIGIN, Vec3::new(0.0, -1.0, 0.0), Vec3::X).unwrap()
}

fn coil(s: &Section, pitch: f64, turns: f64) -> (Brep, [FaceId; 2]) {
    coil_opening(s, pitch, turns, 0.0)
}

/// A coil whose section moves off the axis by `opens` in each turn.
fn coil_opening(s: &Section, pitch: f64, turns: f64, opens: f64) -> (Brep, [FaceId; 2]) {
    let at = |turn: f64| LawPoint {
        turn,
        offset: opens * turn,
    };
    let motion = Screw {
        pitch,
        turns,
        law: if opens == 0.0 {
            Vec::new()
        } else {
            vec![at(0.0), at(turns)]
        },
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
/// extension is not the coil's: moved in, both keep every turn.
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

/// `make`'s body has the volume `want`, in both modes, and the full check finds nothing.
fn holds(what: &str, want: f64, make: impl Fn(&mut Cx<'_>) -> Result<Brep, String>) {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let made = run(proofs, &make).unwrap_or_else(|e| panic!("{what}, {proofs:?}: {e}"));
        let got = volume(&made);
        assert!(
            (got - want).abs() < 1e-4,
            "{what}, {proofs:?}: {got} for {want}"
        );
        if proofs == Proofs::Prove {
            let found = run(proofs, |cx| scx_check::check(&made, cx, Scope::Full)).unwrap();
            assert!(
                found.list.is_empty() && found.undecided.is_empty(),
                "{what}: {found:?}"
            );
        }
    }
}

fn offset(b: &Brep, f: FaceId, d: f64, cx: &mut Cx<'_>) -> Result<Brep, String> {
    let made = offset_faces(b, &[(f, Length::from_mm(d))], Join::Extend, cx);
    made.map(|x| x.body).map_err(|e| format!("{e:?}"))
}

/// Row PF8816: one wall closed on itself, whose seam is the only edge at the end's corner. The seam
/// stopped where the coil did: refused under a turn, and from one turn on the whole turn lost
/// (3.14689 for 200.53368, the pin's too).
#[test]
fn a_round_wires_end_moves_out_straight() {
    let s = round();
    for (turns, pitch, d) in [(0.25, 8.0, 4.0), (1.0, 8.0, 1.0), (1.0, -8.0, 1.0)] {
        let (body, ends) = coil(&s, pitch, turns);
        let want = s.area_by_radius * TAU * turns + straight(&s, 0.0, 0.0, d);
        for end in ends {
            let what = format!("{turns} turns, pitch {pitch}, by {d}");
            holds(&what, want, |cx| offset(&body, end, d, cx));
        }
    }
}

/// A conical spring, its radius growing by 1 in the turn: the start runs on inwards and the end
/// outwards (the pin, round: 3.14411 and 3.13951 added). Of a square wire all four walls run on
/// straight, and its corner edges, each between two of them, with them; the pin refuses it.
#[test]
fn a_conical_springs_end_moves_out_straight() {
    for s in [round(), square()] {
        let (body, [start, end]) = coil_opening(&s, 8.0, 1.0, 1.0);
        let before = volume(&body);
        let from = before + straight(&s, 0.0, -1.0, 1.0);
        holds(s.name, from, |cx| offset(&body, start, 1.0, cx));
        let to = before + straight(&s, 1.0, 1.0, 1.0);
        holds(s.name, to, |cx| offset(&body, end, 1.0, cx));
    }
}

/// An auger, 1 thick between the radii 3 and 15. Its flanks were grown by a length read half way
/// out, too short at the inner radius from half a turn on, where nothing asked for more. The pin
/// refuses both ends of the whole turn. A plane past the inner radius misses the shaft: refused.
#[test]
fn an_augers_end_moves_out_at_its_inner_radius_too() {
    let s = Section {
        name: "auger",
        region: polygon(&[[3.0, -0.5], [15.0, -0.5], [15.0, 0.5], [3.0, 0.5]]),
        area_by_radius: 108.0,
        width: |_| 1.0,
    };
    // int r asin(d / r) dr
    let area = |r: f64, d: f64| 0.5 * (r * r * asin(d / r) + d * (r * r - d * d).sqrt());
    for turns in [0.5, 1.0] {
        let (body, ends) = coil(&s, 8.0, turns);
        let want = s.area_by_radius * TAU * turns + area(15.0, 1.0) - area(3.0, 1.0);
        for end in ends {
            holds(&format!("{turns} turns"), want, |cx| {
                offset(&body, end, 1.0, cx)
            });
        }
        run(Proofs::Prove, |cx| offset(&body, ends[0], 4.0, cx)).unwrap_err();
    }
}

/// Row PF8753: a face's move meets a coil's walls as Offset Face does. The end moved by its
/// distance and along its normal, out and in, by the local move and by the direct one; it was
/// refused at every size.
#[test]
fn a_coils_end_moves_as_offset_face_moves_it() {
    for s in [round(), square()] {
        let (body, [start, _]) = coil(&s, 8.0, 0.25);
        for d in [1.0, -0.5] {
            // the start looks along -y; in, both cut the coil itself
            let grown = if s.name == "round" && d > 0.0 {
                straight(&s, 0.0, 0.0, d)
            } else {
                added(&s, d)
            };
            let want = s.area_by_radius * TAU * 0.25 + grown;
            let along = Motion::Translate(Vec3::new(0.0, -d, 0.0));
            for by in [Motion::Offset(Length::from_mm(d)), along] {
                let what = format!("{} {by:?}", s.name);
                holds(&what, want, |cx| {
                    let made = scx_local::move_faces(&body, &[start], by, cx);
                    let made = made.map(|x| x.body).map_err(|e| format!("{e:?}"))?;
                    // the wall left on its fitted net is a debt of the move, as of the offset
                    let owes = |e: scx_brep::Edge<'_>| {
                        e.accuracy().and_then(|r| r.basis.owed()) == Some(Owed::FitNetRead)
                    };
                    assert!(made.edges().any(owes), "{what}: no edge owes FitNetRead");
                    Ok(made)
                });
                holds(&what, want, |cx| {
                    let made = direct::move_faces(&body, &[start], by, cx);
                    made.map(|x| x.body).map_err(|e| format!("{e:?}"))
                });
            }
        }
    }
}
