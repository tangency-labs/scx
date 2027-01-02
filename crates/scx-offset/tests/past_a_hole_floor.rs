// Written for solidcorex. Apache-2.0.
//! A flat face moved in past the floor of a blind hole in it, or a shelf at its outline, and past
//! another face (row PF8465).
//! The space the face sweeps has a gap where the hole is, and the material under the floor stayed
//! in the gap as a step over the moved face: 13536.9006 mm3 for 13533.6796, the body clean. The
//! move is refused by name, in Offset Face and in the plain move; short of the floor it builds.
//! What stands on the face's outer loop is another matter. A boss sunk into its plate cuts its own
//! footprint in both. So does a face past a shelf or an open notch in Offset Face, and what it passes
//! stays (ruling D129, row PF7643); the plain move refuses those (row PF8482).
//! What stands wholly on the wall beside the face is no end of that wall and stays (row PF8580).
//!
//! These hold what a saved move does past an end ([`scx_local::PastEnd::AsBefore`]): what a hole holds goes along. By default it stays
//! (Brett's D211 and D212, `stops_at_an_end.rs`).
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_local::{LocalError, LocalRefusal, Motion, MoveRefusal, move_faces_with};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath::{acos, asin};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, OffsetError, OffsetUnsupported, offset_faces_with, shell};
use scx_surface::Surface;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn run<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn made<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    run(Proofs::Prove, f)
}

fn at([x, y, z]: [f64; 3], way: Vec3, along: Vec3) -> Frame {
    Frame::new(Point3::new(x, y, z), way, along).unwrap()
}

/// An upright cylinder of radius `r` from the middle of its foot.
fn rod(foot: [f64; 3], r: f64, h: f64) -> Brep {
    made(|cx| scx_make::cylinder(&at(foot, Vec3::Z, Vec3::X), mm(r), mm(h), cx))
        .unwrap()
        .body
}

fn ball(middle: [f64; 3], r: f64) -> Brep {
    made(|cx| scx_make::sphere(&at(middle, Vec3::Z, Vec3::X), mm(r), cx))
        .unwrap()
        .body
}

fn block(o: [f64; 3], size: [f64; 3]) -> Brep {
    made(|cx| scx_make::block(&at(o, Vec3::Z, Vec3::X), size.map(mm), cx))
        .unwrap()
        .body
}

fn joined(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    made(|cx| boolean(a, b, op, cx)).unwrap().body
}

fn less(a: &Brep, tools: &[Brep]) -> Brep {
    tools
        .iter()
        .fold(a.clone(), |a, t| joined(&a, t, BooleanOp::Subtract))
}

/// The cylinder r 20, 60 high.
fn whole() -> Brep {
    rod([0.; 3], 20., 60.)
}

/// [`whole`] shelled 2.4 inward, nothing open.
fn hollow() -> Brep {
    made(|cx| shell(&whole(), &[], mm(-2.4), Join::Extend, cx))
        .unwrap()
        .body
}

/// The flat face at the height `z`.
fn level(b: &Brep, z: f64) -> FaceId {
    let all: Vec<FaceId> = b
        .faces()
        .filter(|f| {
            matches!(f.surface(), Surface::Plane(p)
                if p.frame().z().z.abs() > 0.5 && (p.frame().origin().z - z).abs() < 1e-9)
        })
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(all.len(), 1, "{z}");
    all[0]
}

fn clean_volume(b: &Brep, cx: &mut Cx<'_>) -> f64 {
    let c = scx_check::check(b, cx, scx_check::Scope::Full).unwrap();
    assert!(c.is_clean() && c.class == scx_check::Class::Solid, "{c:?}");
    scx_mass::volume(
        b,
        scx_mass::RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The upward faces `picks` moved up by `by` (down where it is negative), by Offset Face and by
/// the plain move, under both proof modes: the volumes.
fn both(b: &Brep, picks: &[FaceId], by: f64) -> Vec<f64> {
    let asks: Vec<_> = picks.iter().map(|&f| (f, mm(by))).collect();
    let mut all = Vec::new();
    for proofs in [Proofs::Prove, Proofs::Sample] {
        all.push(run(proofs, |cx| {
            let made = offset_faces_with(b, &asks, Join::Extend, scx_local::PastEnd::AsBefore, cx);
            let made = made.unwrap_or_else(|e| panic!("{by}: {e:?}"));
            clean_volume(&made.body, cx)
        }));
        all.push(run(proofs, |cx| {
            let made = move_faces_with(
                b,
                picks,
                Motion::Translate(Vec3::Z * by),
                scx_local::PastEnd::AsBefore,
                cx,
            );
            let made = made.unwrap_or_else(|e| panic!("{by}: {e:?}"));
            clean_volume(&made.body, cx)
        }));
    }
    all
}

fn builds(b: &Brep, picks: &[FaceId], by: f64, volume: f64) {
    for got in both(b, picks, by) {
        assert!((got - volume).abs() < 1e-5, "{by}: {got} for {volume}");
    }
}

/// Offset Face cuts the picks' own footprints, and the plain move names the end it would pass.
fn cuts_its_footprint(b: &Brep, picks: &[FaceId], by: f64, volume: f64) {
    let asks: Vec<_> = picks.iter().map(|&f| (f, mm(by))).collect();
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let got = run(proofs, |cx| {
            let made = offset_faces_with(b, &asks, Join::Extend, scx_local::PastEnd::AsBefore, cx);
            let made = made.unwrap_or_else(|e| panic!("{by}: {e:?}"));
            clean_volume(&made.body, cx)
        });
        assert!((got - volume).abs() < 1e-5, "{by}: {got} for {volume}");
        plain_refused(b, picks, by, proofs);
    }
}

/// The plain move names the end it would pass.
fn plain_refused(b: &Brep, picks: &[FaceId], by: f64, proofs: Proofs) {
    let moved = run(proofs, |cx| {
        move_faces_with(
            b,
            picks,
            Motion::Translate(Vec3::Z * by),
            scx_local::PastEnd::AsBefore,
            cx,
        )
        .map(|m| m.body)
    });
    assert!(
        matches!(
            &moved,
            Err(LocalError::Refused(LocalRefusal::Move(MoveRefusal::PassesEnd { faces })))
                if faces == picks
        ),
        "{by}: {:?}",
        moved.map(|b| b.faces().count())
    );
}

/// The area two circles of radii `a` and `b` share, their middles `d` apart.
fn lens(a: f64, b: f64, d: f64) -> f64 {
    let k = (d * d + a * a - b * b) / (2. * d);
    let part = |r: f64, k: f64| r * r * acos(k / r) - k * (r * r - k * k).sqrt();
    part(a, k) + part(b, d - k)
}

/// The hole breaks into the cavity's side, and part of its floor lies in the wall: a notch there, which
/// goes along with the top (row PF8500).
#[test]
fn a_hollow_parts_top_takes_the_floor_of_a_hole_in_its_wall_along() {
    let b = less(&hollow(), &[rod([17., 0., 40.], 2.4, 25.)]);
    let top = [level(&b, 60.)];
    let floor = PI * 2.4 * 2.4 - lens(17.6, 2.4, 17.);
    let cup = |h: f64| PI * (400. * h - 17.6 * 17.6 * (h - 2.4));
    builds(&b, &top, -10., cup(50.) - 10. * floor);
    builds(&b, &top, -19.5, cup(40.5) - 0.5 * floor);
    cuts_its_footprint(&b, &top, -20.5, cup(39.5));
    cuts_its_footprint(&b, &top, -30., cup(30.));
}

/// A solid part's top past a hole's floor and a bore across the way, or past a shoulder in a hole and a
/// ball's void: nothing is left of what it passed (row PF8500).
#[test]
fn a_solid_parts_top_moved_past_a_holes_floor_and_a_bore_leaves_no_step() {
    let along = at([10., -30., 50.], Vec3::Y, Vec3::X);
    let bore = made(|cx| scx_make::cylinder(&along, mm(3.), mm(60.), cx))
        .unwrap()
        .body;
    let blind = less(&whole(), &[rod([-10., 0., 40.], 2.4, 25.), bore]);
    let ledge = less(
        &whole(),
        &[
            rod([-10., 0., 50.], 4., 25.),
            rod([-10., 0., 20.], 2., 45.),
            ball([10., 0., 54.], 2.5),
        ],
    );
    let top = [level(&blind, 60.)];
    builds(&blind, &top, -15., PI * (400. * 45. - 5.76 * 5.));
    let on = [level(&ledge, 60.)];
    builds(&ledge, &on, -9., PI * (400. * 51. - 4. * 30. - 16.));
    for by in [-20.5, -30.] {
        cuts_its_footprint(&blind, &top, by, PI * 400. * (60. + by));
    }
    cuts_its_footprint(&ledge, &on, -15., PI * (400. * 45. - 4. * 25.));
    cuts_its_footprint(&ledge, &on, -45., PI * 400. * 15.);
}

/// Past the floor of a square hole the sweep opens a void round the post under it. The floor goes along, so
/// the post ends level with the face, inside the void.
#[test]
fn a_floor_over_a_ring_shaped_void_goes_along() {
    let ring = less(
        &block([-6., -6., 20.], [12., 12., 15.]),
        &[block([-2., -2., 10.], [4., 4., 40.])],
    );
    let b = less(&whole(), &[block([-2., -2., 40.], [4., 4., 30.]), ring]);
    let top = level(&b, 60.);
    builds(&b, &[top], -10., PI * 400. * 50. - 16. * 10. - 128. * 15.);
    cuts_its_footprint(&b, &[top], -30., PI * 400. * 30. - 128. * 10.);
}

/// What a gap is right for: a boss the face is moved down along, a pin standing in a hole whose
/// floor is not reached, and a hole whose floor goes down with the face.
#[test]
fn a_gap_that_ends_nowhere_on_the_way_is_built() {
    let void = ball([10., 0., 50.], 3.);
    let part = less(&whole(), core::slice::from_ref(&void));
    let boss = joined(&part, &rod([-10., 0., 60.], 3., 10.), BooleanOp::Union);
    builds(
        &boss,
        &[level(&boss, 60.)],
        -15.,
        PI * (400. * 45. + 9. * 25.),
    );
    let pin = joined(
        &less(&part, &[rod([-10., 0., 40.], 4., 25.)]),
        &rod([-10., 0., 40.], 1., 15.),
        BooleanOp::Union,
    );
    builds(
        &pin,
        &[level(&pin, 60.)],
        -15.,
        PI * (400. * 45. - 15. * 5. + 10.),
    );
    let blind = less(&part, &[rod([-10., 0., 40.], 2.4, 25.)]);
    let (top, floor) = (level(&blind, 60.), level(&blind, 40.));
    for picks in [[top, floor], [floor, top]] {
        builds(&blind, &picks, -30., PI * (400. * 30. - 5.76 * 20.));
    }
}

/// The other way about: a plate's top raised past the head of a pin on it. The space keeps the pin's
/// gap, and above the head it would be a pit of 45 pi: the plain move is refused. Offset Face
/// takes the pin off first and builds the block.
#[test]
fn a_top_raised_past_a_pins_head_leaves_no_pit() {
    let plate = block([-20., -20., 0.], [40., 40., 5.]);
    let b = joined(&plate, &rod([0., 0., 5.], 3., 3.), BooleanOp::Union);
    let b = joined(&b, &rod([0., 0., 8.], 6., 2.), BooleanOp::Union);
    let top = [level(&b, 5.)];
    builds(&b, &top, 2., 1600. * 7. + PI * 81.);
    builds(&b, &top, 4., 1600. * 9. + PI * 36.);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let moved = run(proofs, |cx| {
            move_faces_with(
                &b,
                &top,
                Motion::Translate(Vec3::Z * 10.),
                scx_local::PastEnd::AsBefore,
                cx,
            )
            .map(|m| m.body)
        });
        assert!(
            matches!(
                &moved,
                Err(LocalError::Refused(LocalRefusal::Move(MoveRefusal::PassesEnd { faces })))
                    if *faces == top
            ),
            "{:?}",
            moved.map(|b| b.faces().count())
        );
        let got = run(proofs, |cx| {
            let made = offset_faces_with(
                &b,
                &[(top[0], mm(10.))],
                Join::Extend,
                scx_local::PastEnd::AsBefore,
                cx,
            )
            .unwrap();
            clean_volume(&made.body, cx)
        });
        assert!((got - 1600. * 15.).abs() < 1e-5, "{got}");
    }
}

/// A hole that breaks out through the part's side is on the top's outer loop, as a shelf is: in Offset
/// Face what of its floor lies in the wall stays at 40 (ruling D129). The plain move refuses.
#[test]
fn a_top_moved_past_an_open_notch_cuts_its_own_footprint() {
    let notch = less(&hollow(), &[rod([19., 0., 40.], 2.4, 25.)]);
    let cup = |z: f64| PI * (400. * z - 17.6 * 17.6 * (z - 2.4));
    let in_wall = lens(20., 2.4, 19.) - lens(17.6, 2.4, 19.);
    let top = [level(&notch, 60.)];
    cuts_its_footprint(&notch, &top, -20.5, cup(39.5) + 0.5 * in_wall);
    cuts_its_footprint(&notch, &top, -30., cup(30.) + 10. * in_wall);
}

/// A shelf cut into the part's side stands beside the top and nobody picked it: in Offset Face the
/// top cuts its own footprint and the shelf stays at 40 (ruling D129). The plain move refuses.
#[test]
fn a_top_moved_past_a_shelf_cuts_its_own_footprint() {
    let shelf = |void: &Brep| {
        less(
            &whole(),
            &[block([12., -30., 40.], [20., 60., 40.]), void.clone()],
        )
    };
    let shelves = [
        shelf(&ball([0., 0., 50.], 3.)),
        shelf(&block([-2., -2., 45.], [4., 4., 4.])),
    ];
    // The part of the disc past x = 12.
    let past = 400. * acos(0.6) - 12. * 16.;
    for b in &shelves {
        // Past the void, short of the shelf.
        let top = [level(b, 60.)];
        builds(b, &top, -17., PI * 400. * 43. - 3. * past);
    }
    // The disc to the top, and the part under the shelf to 40.
    let kept = |z: f64| PI * 400. * z + (40. - z) * past;
    for b in &shelves {
        let top = [level(b, 60.)];
        cuts_its_footprint(b, &top, -20.5, kept(39.5));
        cuts_its_footprint(b, &top, -30., kept(30.));
    }
    // A pad on the back, its top at 35 under the first top: what of it is outside the disc stays.
    let pad = joined(
        &shelves[0],
        &block([-22., -2., 0.], [4., 4., 35.]),
        BooleanOp::Union,
    );
    let outside = 4. * 22. - (2. * 396_f64.sqrt() + 400. * asin(0.1));
    let top = [level(&pad, 60.)];
    cuts_its_footprint(&pad, &top, -30., kept(30.) + 35. * outside);
}

/// A knob on the part's side stands whole on a wall that goes on past it, so the plain move past
/// part of it builds, with the void on the way gone. A pad that comes up the same wall from the
/// part's foot ends the wall there: passed, it stands whole too, and the move says so (ruling D129).
/// So does a knob at the wall's own edge, whose foot is part of the wall's outline.
#[test]
fn a_top_moved_past_a_knob_on_the_side_leaves_the_knob_whole() {
    let stock = less(
        &block([0.; 3], [40., 40., 60.]),
        &[ball([20., 20., 50.], 3.)],
    );
    let knob = joined(&stock, &block([40., 5., 38.], [6.; 3]), BooleanOp::Union);
    let pad = joined(
        &knob,
        &block([40., 20., 0.], [6., 10., 42.]),
        BooleanOp::Union,
    );
    let corner = joined(&stock, &block([40., 0., 38.], [6.; 3]), BooleanOp::Union);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let got = run(proofs, |cx| {
            let to = Motion::Translate(Vec3::Z * -19.);
            let made = move_faces_with(
                &knob,
                &[level(&knob, 60.)],
                to,
                scx_local::PastEnd::AsBefore,
                cx,
            )
            .unwrap();
            clean_volume(&made.body, cx)
        });
        assert!((got - (1600. * 41. + 216.)).abs() < 1e-6, "{got}");
        for (b, stands) in [(&pad, 216. + 60. * 42.), (&corner, 216.)] {
            let (got, said) = run(proofs, |cx| {
                let to = Motion::Translate(Vec3::Z * -19.);
                let made =
                    move_faces_with(b, &[level(b, 60.)], to, scx_local::PastEnd::AsBefore, cx)
                        .unwrap();
                let left = |w: &scx_brep::op::Warning| {
                    matches!(w.kind, scx_brep::op::WarningKind::LeftStanding { .. })
                };
                let said = made.report.warnings.iter().any(left);
                (clean_volume(&made.body, cx), said)
            });
            assert!((got - (1600. * 41. + stands)).abs() < 1e-6, "{got}");
            assert!(said, "what stands is not said");
        }
    }
}

/// The knob's underside moved down with the top brings the knob onto a pad that ends the wall. Its
/// foot is then no loop in the wall, though its upper edge stands: refused, whichever is asked first.
#[test]
fn a_knob_grown_onto_a_pad_in_the_same_move_is_refused() {
    let stock = less(
        &block([0.; 3], [40., 40., 60.]),
        &[ball([20., 20., 50.], 3.)],
    );
    let knob = joined(&stock, &block([40., 5., 38.], [6.; 3]), BooleanOp::Union);
    let b = joined(
        &knob,
        &block([40., 9., 0.], [8., 7., 36.]),
        BooleanOp::Union,
    );
    let under = level(&b, 38.);
    let top = level(&b, 60.);
    let down = |f: FaceId, z: f64| {
        let at = Frame::new(Point3::new(0., 0., z), Vec3::Z, Vec3::X).unwrap();
        let Surface::Plane(p) = b.face(f).unwrap().surface() else {
            panic!("a flat face")
        };
        let n = p.frame().z().as_vec();
        let at = if n.z < 0. {
            Frame::new(at.origin(), -Vec3::Z, Vec3::X).unwrap()
        } else {
            at
        };
        (f, Surface::Plane(scx_surface::Plane::new(at)))
    };
    let asks = [down(under, 11.), down(top, 33.)];
    let turned = [asks[1].clone(), asks[0].clone()];
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for with in [&asks, &turned] {
            let moved = run(proofs, |cx| {
                scx_local::moved_through::<()>(&b, with, cx)
                    .map(|made| made.map(|m| clean_volume(&m.body, cx)))
            });
            assert!(
                matches!(
                    &moved,
                    Err(LocalError::Refused(LocalRefusal::Move(
                        MoveRefusal::PassesEnd { .. }
                    )))
                ),
                "{moved:?}"
            );
        }
    }
}

/// A boss sunk into its plate past a void. Of planes alone, Offset Face builds the pocket it leaves,
/// whole or as a notch where the boss is flush with the plate's side. Past a ball, and from a round
/// boss, both commands build the pocket: the foot runs all round the boss in the plate's top.
#[test]
fn a_boss_sunk_into_its_plate_past_a_void() {
    let plate = block([0.; 3], [40., 40., 20.]);
    let boss = |x: f64| joined(&plate, &block([x, 15., 20.], [10.; 3]), BooleanOp::Union);
    for x in [15., 0.] {
        for (z, by, volume) in [(12., -22., 30800.), (23., -14., 31600.)] {
            let b = less(&boss(x), &[block([x + 3., 18., z], [4.; 3])]);
            let top = level(&b, 30.);
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let got = run(proofs, |cx| {
                    let made = offset_faces_with(
                        &b,
                        &[(top, mm(by))],
                        Join::Extend,
                        scx_local::PastEnd::AsBefore,
                        cx,
                    )
                    .unwrap();
                    clean_volume(&made.body, cx)
                });
                assert!((got - volume).abs() < 1e-5, "{x} {by}: {got} for {volume}");
            }
        }
    }
    let square = less(&boss(15.), &[ball([20., 20., 14.], 2.)]);
    builds(&square, &[level(&square, 30.)], -22., 30800.);
    let round = joined(&plate, &rod([20., 20., 20.], 6., 20.), BooleanOp::Union);
    let round = less(&round, &[ball([20., 20., 30.], 3.)]);
    let pocket = PI * 36. * 5.;
    builds(&round, &[level(&round, 40.)], -25., 32000. - pocket);
}

/// Two bosses sunk in one plain move leave a pocket each: neither comes to the other's foot. Where
/// another face of the move comes down round the foot, a boss is refused, as what has no foot in one
/// plate is.
#[test]
fn two_bosses_sunk_at_once_leave_two_pockets() {
    let plate = block([0.; 3], [40., 40., 20.]);
    let boss = joined(
        &plate,
        &block([15., 15., 20.], [10., 10., 20.]),
        BooleanOp::Union,
    );
    let first = less(&boss, &[ball([20., 20., 30.], 3.)]);
    let go = |b: &Brep, picks: &[FaceId], proofs: Proofs| {
        run(proofs, |cx| {
            let to = Motion::Translate(Vec3::Z * -25.);
            let made = move_faces_with(b, picks, to, scx_local::PastEnd::AsBefore, cx)?;
            Ok::<_, LocalError>(clean_volume(&made.body, cx))
        })
    };
    let two = joined(
        &first,
        &block([30., 30., 20.], [6., 6., 20.1]),
        BooleanOp::Union,
    );
    let tops = [level(&two, 40.), level(&two, 40.1)];
    // An arm on a leg behind the boss reaches round it on both sides, clear of its walls.
    let arm = less(
        &block([12., 11., 26.], [21., 18., 10.]),
        &[block([11., 14., 25.], [16., 12., 12.])],
    );
    let leg = block([29., 18., 20.], [3., 4., 6.]);
    let round = joined(
        &joined(&first, &leg, BooleanOp::Union),
        &arm,
        BooleanOp::Union,
    );
    let under = [level(&round, 40.), level(&round, 26.)];
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for turned in [false, true] {
            let order = |mut p: [FaceId; 2]| {
                if turned {
                    p.reverse();
                }
                p
            };
            let got = go(&two, &order(tops), proofs).unwrap();
            let want = 32000. - 100. * 5. - 36. * 4.9;
            assert!((got - want).abs() < 1e-5, "{got} for {want}");
            let got = go(&round, &order(under), proofs);
            assert!(
                matches!(
                    got,
                    Err(LocalError::Refused(LocalRefusal::Move(
                        MoveRefusal::PassesEnd { .. }
                    )))
                ),
                "{got:?}"
            );
        }
    }
}

/// A step's lower face raised past the riser, a bar over the riser on the way: the step stands the
/// other way about. The added side over the riser is no pit, so the outline of an add is not asked.
#[test]
fn a_step_raised_past_its_riser_stands_the_other_way_about() {
    let step = joined(
        &block([0.; 3], [40., 40., 20.]),
        &block([0., 0., 20.], [20., 40., 20.]),
        BooleanOp::Union,
    );
    let along = at([19., 20., 35.], Vec3::X, Vec3::Y);
    let bar = made(|cx| scx_make::cylinder(&along, mm(2.), mm(26.), cx))
        .unwrap()
        .body;
    let b = joined(&step, &bar, BooleanOp::Union);
    // What stands out of the bar past the side at x = 40, 5 long.
    let past = PI * 4. * 5.;
    builds(&b, &[level(&b, 20.)], 25., 68000. + past);
}

/// The cylinder with a leaning blind hole r 2.4 from (-10, 0, 40), and a closed ball of 3 beside it.
fn leaning() -> Brep {
    let along = at([-10., 0., 40.], Vec3::new(0.28, 0., 0.96), Vec3::Y);
    let hole = made(|cx| scx_make::cylinder(&along, mm(2.4), mm(30.), cx))
        .unwrap()
        .body;
    less(&whole(), &[hole, ball([10., 0., 50.], 3.)])
}

/// No space is made beside a leaning hole's wall, and the join left the void the top went past
/// standing outside, its 113.0973 off twice (row PF8428's fault): 56341.3226 for 56454.4200.
#[test]
fn a_leaning_holes_top_offset_past_a_void_is_refused() {
    let b = leaning();
    let top = [level(&b, 60.)];
    builds(&b, &top, -5., PI * (400. * 55. - 36. - 5.76 * 15. / 0.96));
    for by in [-15., -20.] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let got = run(proofs, |cx| {
                offset_faces_with(
                    &b,
                    &[(top[0], mm(by))],
                    Join::Extend,
                    scx_local::PastEnd::AsBefore,
                    cx,
                )
                .map(|m| m.body)
            });
            assert!(
                matches!(
                    got,
                    Err(OffsetError::Unsupported(
                        OffsetUnsupported::TopologyChanges { .. }
                    ))
                ),
                "{by}: {:?}",
                got.err()
            );
        }
    }
}

/// The plain move of the same top (row PF8477): right, or refused. At -20 the top lies through the
/// middle of the hole's leaning floor, and half of the floor's wedge is left of the hole.
#[test]
fn a_leaning_holes_top_moved_past_a_void_is_right_or_refused() {
    let b = leaning();
    let top = [level(&b, 60.)];
    let wedge = 2. / 3. * 2.4 * 2.4 * 2.4 * 0.28 / 0.96;
    for (by, volume) in [
        (-15., PI * (400. * 45. - 5.76 * 5. / 0.96)),
        (-20., PI * 400. * 40. - wedge),
    ] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let got = run(proofs, |cx| {
                move_faces_with(
                    &b,
                    &top,
                    Motion::Translate(Vec3::Z * by),
                    scx_local::PastEnd::AsBefore,
                    cx,
                )
                .map(|m| clean_volume(&m.body, cx))
            });
            println!("PF8477 {by} {proofs:?}: {got:?} for {volume}");
            if let Ok(got) = got {
                assert!((got - volume).abs() < 1e-5, "{by}: {got} for {volume}");
            }
        }
    }
}
