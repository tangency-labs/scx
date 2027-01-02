// Written for solidcorex. Apache-2.0.
//! Offset Face on bodies where a hole, a boss or a neck closes on the way (row PF8509).
//! Walls that had passed their opposites both ways across left the hole open again, turned inside
//! out twice: every face of a block with a hole 6 x 6 out by 4 left one 2 x 2, the body clean and
//! nothing said. The volumes are by hand: a gap `w` wide is `w - 2 d` wide after, or gone.
//! What closed must not be counted by what comes past the same place later, nor by how faces are
//! split.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, Imprint, boolean, imprint};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings, Warning, WarningKind};
use scx_brep::{Brep, Document, Entity, FaceId};
use scx_check::Finding;
use scx_local::Motion;
use scx_make::{Span, extrude};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::error::ErrorKind;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, OffsetError, OffsetUnsupported, direct, offset_faces};
use scx_planar::{Region, Segment};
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

/// The box from corner to corner.
fn block(lo: [f64; 3], hi: [f64; 3]) -> Brep {
    let at = Frame::new(Point3::new(lo[0], lo[1], lo[2]), Vec3::Z, Vec3::X).unwrap();
    let size = [0, 1, 2].map(|i| mm(hi[i] - lo[i]));
    run(Proofs::Prove, |cx| scx_make::block(&at, size, cx))
        .unwrap()
        .body
}

fn all(start: &Brep, tools: &[Brep], op: BooleanOp) -> Brep {
    tools.iter().fold(start.clone(), |b, t| {
        run(Proofs::Prove, |cx| boolean(&b, t, op, cx))
            .unwrap()
            .body
    })
}

/// The block 60 x 40 x 30 less `tools`.
fn holed(tools: &[Brep]) -> Brep {
    all(&block([0.; 3], [60., 40., 30.]), tools, BooleanOp::Subtract)
}

/// That block's volume with every face out by `d`.
fn grown(d: f64) -> f64 {
    (60. + 2. * d) * (40. + 2. * d) * (30. + 2. * d)
}

/// The hole 6 x 6 down the middle, from `z` up.
fn square(z: f64) -> Brep {
    block([27., 17., z], [33., 23., 35.])
}

/// What is left of a gap or a piece `w` wide whose sides each come in by `d`.
fn left(w: f64, d: f64) -> f64 {
    (w - 2. * d).max(0.)
}

/// The area left of a square gap or piece `w` wide.
fn square_left(w: f64, d: f64) -> f64 {
    left(w, d) * left(w, d)
}

fn turned(b: &Brep) -> Brep {
    let doc = Document::default();
    let turn = Affine::rotation(Point3::new(3., -7., 11.), Vec3::new(1., 2., 3.), 0.7).unwrap();
    let mut draft = b.edit();
    draft.transform(&turn, &doc).unwrap();
    draft.finish(&doc).unwrap().0
}

fn volume_of(b: &Brep) -> f64 {
    let accuracy = scx_mass::RelAccuracy::new(1e-10).unwrap();
    let (scratch, budget) = (&mut Scratch::new(), &mut Budget::unlimited());
    scx_mass::volume(b, accuracy, scratch, budget, &Stop::new())
        .unwrap()
        .value
}

/// `asks` offset under both proof modes: checked in full, one lump, and the volume.
fn builds(b: &Brep, asks: &[(FaceId, f64)], volume: f64) {
    parts(b, asks, volume, 1, 0);
}

/// [`builds`], in as many lumps as `lumps`, which touch each other at `touches` corners: the check
/// says each, and nothing else, and the result warns of each (row PF9027).
/// Return the face count in each mode so a disappearing wall can be checked even
/// when its volume falls below the accuracy of the mass integral.
fn parts(
    b: &Brep,
    asks: &[(FaceId, f64)],
    volume: f64,
    lumps: usize,
    touches: usize,
) -> [usize; 2] {
    let to: Vec<_> = asks.iter().map(|&(f, d)| (f, mm(d))).collect();
    [Proofs::Prove, Proofs::Sample].map(|proofs| {
        run(proofs, |cx| {
            let done = offset_faces(b, &to, Join::Extend, cx).unwrap();
            let pinched = |w: &&Warning| matches!(w.kind, WarningKind::Pinched { .. });
            let warned = done.report.warnings.iter().filter(pinched).count();
            assert_eq!(warned, touches, "{asks:?}");
            let made = done.body;
            let check = scx_check::check(&made, cx, scx_check::Scope::Full).unwrap();
            let touch = |f: &Finding| matches!(f, Finding::VertexNotManifold { pieces: 2, .. });
            assert!(
                check.undecided.is_empty()
                    && check.list.len() == touches
                    && check.list.iter().all(touch),
                "{asks:?}: {check:?}"
            );
            let got = volume_of(&made);
            assert_eq!(made.lumps().count(), lumps, "{asks:?}");
            assert!((got - volume).abs() < 1e-5, "{asks:?}: {got} for {volume}");
            made.faces().len()
        })
    })
}

fn post(at: Point3, axis: Vec3, radius: f64, height: f64) -> Brep {
    let (s, c) = scx_num::fmath::sin_cos(37_f64.to_radians());
    let along = if axis == Vec3::Z {
        Vec3::new(c, s, 0.)
    } else {
        Vec3::Y
    };
    let frame = Frame::new(at, axis, along).unwrap();
    run(Proofs::Prove, |cx| {
        scx_make::cylinder(&frame, mm(radius), mm(height), cx)
    })
    .unwrap()
    .body
}

// #650. A through bore ends at its axis just as a slot ends at its middle.
// Before then the seventh face must remain, even for the last 0.0001 mm.
#[test]
fn round_and_straight_openings_close() {
    let plate = block([0.; 3], [20., 20., 10.]);
    let drill = |z| post(Point3::new(10., 10., z), Vec3::Z, 2., 11. - z);
    let through = all(&plate, &[drill(-1.)], BooleanOp::Subtract);
    let blind = all(&plate, &[drill(5.)], BooleanOp::Subtract);
    let slot = all(
        &plate,
        &[block([8., -1., 5.], [12., 21., 14.])],
        BooleanOp::Subtract,
    );
    for d in [1_f64, 1.9999, 2., 2.0001, 2.5] {
        let height = 10. + 2. * d;
        let side = 20. + 2. * d;
        let full = side * side * height;
        let radius = (2. - d).max(0.);
        let volume = full - PI * radius * radius * height;
        let count = |b: &Brep, want| {
            let asks: Vec<_> = b.faces().map(|f| (f.id(), d)).collect();
            parts(b, &asks, want, 1, 0)
        };
        assert_eq!(count(&through, volume), [if d < 2. { 7 } else { 6 }; 2]);
        if d >= 2. {
            assert_eq!(count(&blind, full), [6; 2]);
            assert_eq!(count(&slot, full), [6; 2]);
        }
    }
}

// A block has twelve edges to prove convex once the bore is set aside.
// The check must reach the meter even when the first edge runs out of budget.
#[test]
fn closing_the_wall_reports_its_distance_and_work() {
    let b = all(
        &block([0.; 3], [20., 20., 10.]),
        &[post(Point3::new(10., 10., -1.), Vec3::Z, 2., 12.)],
        BooleanOp::Subtract,
    );
    let wall = b
        .faces()
        .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .unwrap()
        .id();
    let one = [(wall, mm(2.5))];
    let every: Vec<_> = b.faces().map(|f| (f.id(), mm(2.))).collect();
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let deleted = run(proofs, |cx| scx_local::delete_picks_alone(&b, &[wall], cx)).unwrap();
        for asks in [&one[..], &every[..]] {
            let mut budget = Budget::unlimited();
            let done = run(proofs, |cx| {
                cx.metered(&mut budget, |inner| {
                    offset_faces(&b, asks, Join::Extend, inner)
                })
            })
            .unwrap();
            assert!(budget.used() >= 12);
            if asks.len() == 1 {
                // 42 of the 55 read whether the bore stops at an end, on the edges of the plates beside it; one is
                // the pick, no flat that a piece of round could be cut off from (#4947).
                assert_eq!(done.report.work, deleted.report.work + 55);
            }
            let mut events = done
                .report
                .warnings
                .iter()
                .filter(|w| matches!(w.kind, WarningKind::FaceUsedUp { .. }));
            let warning = events.next().unwrap();
            assert!(events.next().is_none());
            assert_eq!(warning.entity, Entity::Face(wall));
            let WarningKind::FaceUsedUp {
                at,
                after: Some(after),
                ..
            } = warning.kind
            else {
                panic!("{warning:?}");
            };
            assert_eq!(after, scx_brep::op::Mm::new(2.));
            assert_eq!(at, [10., 10., 5.].map(scx_brep::op::Mm::new));
        }
        let mut empty = Budget::new(0);
        let err = run(proofs, |cx| {
            cx.metered(&mut empty, |inner| {
                offset_faces(&b, &one, Join::Extend, inner)
            })
        })
        .unwrap_err();
        assert_eq!(err.kind(), ErrorKind::Exhausted);
        assert_eq!(empty.used(), 1);
    }
}

#[test]
fn a_round_boss_can_lose_its_radius_or_its_height() {
    let plate = block([-10., -10., -10.], [10., 10., 0.]);
    let boss = |r, h| {
        all(
            &plate,
            &[post(Point3::new(0., 0., 0.), Vec3::Z, r, h)],
            BooleanOp::Union,
        )
    };
    let tall = boss(2., 5.);
    let wall = tall
        .faces()
        .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .unwrap()
        .id();
    for d in [2., 2.0001, 2.5] {
        assert_eq!(parts(&tall, &[(wall, -d)], 4000., 1, 0), [6; 2]);
    }
    let low = boss(4., 2.);
    let top = low
        .faces()
        .find(|f| matches!(f.surface(), Surface::Plane(p) if p.frame().origin().z > 1.))
        .unwrap()
        .id();
    assert_eq!(parts(&low, &[(top, -2.)], 4000., 1, 0), [6; 2]);
}

/// The plate 20 x 20 x 10 with a wall of radius 2 at (10, 10): a hole through it, one 5 deep, and a
/// boss 5 high; each with its wall, how the wall moves to close (1 out into the void, -1 into the
/// material) and the end that goes with it.
fn round_walls() -> [(Brep, FaceId, f64, Option<FaceId>); 3] {
    let plate = block([0.; 3], [20., 20., 10.]);
    let at = |z: f64, h: f64| post(Point3::new(10., 10., z), Vec3::Z, 2., h);
    [
        (at(-1., 12.), BooleanOp::Subtract, 1., None),
        (at(5., 6.), BooleanOp::Subtract, 1., Some(5.)),
        (at(10., 5.), BooleanOp::Union, -1., Some(15.)),
    ]
    .map(|(tool, op, way, end)| {
        let b = all(&plate, &[tool], op);
        let find = |is: &dyn Fn(&Surface) -> bool| {
            let mut found = b.faces().filter(|f| is(f.surface()));
            found.next().unwrap().id()
        };
        let wall = find(&|s| matches!(s, Surface::Cylinder(_)));
        let end = end.map(|z: f64| {
            find(&|s| matches!(s, Surface::Plane(p) if (p.frame().origin().z - z).abs() < 1e-9))
        });
        (b, wall, way, end)
    })
}

/// A wall asked alone goes at its axis and past it, as the four walls of a square hole or boss do
/// (Brett, D128), and one warning names it, with the end it takes along: every face that went is
/// gone from the changes, so a later pick of it is told so. What is left thinner than the resolution
/// goes the same way; just over it the wall stands.
#[test]
fn a_wall_alone_goes_past_its_axis_and_is_named() {
    for (b, wall, way, end) in round_walls() {
        let faces = b.faces().len();
        for d in [1.999_995, 1.999_999, 2., 2.000_001, 2.000_1, 2.5, 30.] {
            assert_eq!(parts(&b, &[(wall, way * d)], 4000., 1, 0), [6; 2]);
            let done = run(Proofs::Prove, |cx| {
                offset_faces(&b, &[(wall, mm(way * d))], Join::Extend, cx)
            })
            .unwrap();
            let [warning] = done.report.warnings.as_slice() else {
                panic!("{:?}", done.report.warnings);
            };
            assert_eq!(warning.entity, Entity::Face(wall));
            let WarningKind::FaceUsedUp { after, others, .. } = warning.kind else {
                panic!("{warning:?}");
            };
            assert_eq!(after, Some(scx_brep::op::Mm::new(d.min(2.))));
            assert_eq!(others, usize::from(end.is_some()));
            for f in core::iter::once(wall).chain(end) {
                assert!(done.changes.faces.kept(f).is_empty(), "{f:?}");
            }
        }
        let left = PI * 2e-5 * 2e-5 * if end.is_some() { 5. } else { 10. };
        let volume = 4000. - way * left;
        assert_eq!(
            parts(&b, &[(wall, way * 1.999_98)], volume, 1, 0),
            [faces; 2]
        );
    }
}

/// Every face out leaves the hole a radius under the resolution: it goes, the planes where asked.
#[test]
fn a_hole_left_under_the_resolution_goes_with_every_face_moved() {
    for (b, _, _, _) in &round_walls()[..2] {
        for d in [1.999_995, 1.999_999] {
            let asks: Vec<_> = b.faces().map(|f| (f.id(), d)).collect();
            let side = 20. + 2. * d;
            assert_eq!(parts(b, &asks, side * side * (10. + 2. * d), 1, 0), [6; 2]);
        }
    }
}

/// Every face out past a blind hole's radius: one event names the wall and counts the floor, which
/// was asked too, and the changes hold both as gone and every other face as kept.
#[test]
fn a_blind_hole_passed_by_every_face_moved_is_said_once() {
    let [_, (b, wall, _, floor), _] = round_walls();
    let gone = [wall, floor.unwrap()];
    for d in [2., 2.000_1, 2.5, 7.] {
        let asks: Vec<_> = b.faces().map(|f| (f.id(), mm(d))).collect();
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let done = run(proofs, |cx| offset_faces(&b, &asks, Join::Extend, cx)).unwrap();
            assert_eq!(done.body.faces().len(), 6);
            let [warning] = done.report.warnings.as_slice() else {
                panic!("{:?}", done.report.warnings);
            };
            assert_eq!(warning.entity, Entity::Face(wall));
            let WarningKind::FaceUsedUp { after, others, .. } = warning.kind else {
                panic!("{warning:?}");
            };
            assert_eq!(after, Some(scx_brep::op::Mm::new(2.)));
            assert_eq!(others, 1);
            for f in b.faces().map(scx_brep::Face::id) {
                let kept = done.changes.faces.kept(f).len();
                assert_eq!(kept, usize::from(!gone.contains(&f)), "{d} {f:?}");
            }
        }
    }
}

/// The look at the shape, the deletion, the planes' offset and its check spend one grant: whatever it
/// is, the answer is the same body or `Exhausted`, and the meter passes the grant by no more than
/// the charge that ran out, the edges of one face. Where the look declines the wall, the join has what is left.
#[test]
fn a_closing_wall_spends_its_grant_once() {
    let hole = post(Point3::new(10., 10., -1.), Vec3::Z, 2., 12.);
    let step = block([15., -1., 5.], [21., 21., 11.]);
    let plate = block([0.; 3], [20., 20., 10.]);
    let through = all(&plate, core::slice::from_ref(&hole), BooleanOp::Subtract);
    let stepped = all(&plate, &[hole, step], BooleanOp::Subtract);
    for (b, builds) in [(&through, true), (&stepped, false)] {
        let is = |s: &Surface| matches!(s, Surface::Cylinder(_));
        let wall = b.faces().find(|f| is(f.surface())).unwrap().id();
        let every: Vec<_> = b.faces().map(|f| (f.id(), mm(2.))).collect();
        for asks in [&[(wall, mm(2.5))][..], &every[..]] {
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let spent = |grant: u64| {
                    let mut budget = Budget::new(grant);
                    let made = run(proofs, |cx| {
                        cx.metered(&mut budget, |cx| offset_faces(b, asks, Join::Extend, cx))
                    });
                    (made, budget.used())
                };
                let (free, whole) = spent(1 << 30);
                assert_eq!(free.is_ok(), builds);
                if let Ok(done) = &free {
                    assert_eq!(done.report.work, whole);
                }
                // The most any step sets aside before it spends it is under a thousand here.
                for grant in (0..=24).chain([80, 92, 128, whole, 2 * whole, 2000]) {
                    let (made, used) = spent(grant);
                    match made {
                        Ok(done) => {
                            assert!(builds && used == whole && whole <= grant);
                            assert_eq!((done.body.faces().len(), done.report.work), (6, whole));
                        }
                        Err(e) if e.kind() == ErrorKind::Exhausted => assert!(grant < 2000),
                        Err(e) => {
                            assert_eq!(e.kind(), ErrorKind::Refused, "{e:?}");
                            assert!(!builds && whole <= grant);
                        }
                    }
                    // Past the 12 of the look, the join a declined wall is left to has its own ways of
                    // looking for a reason once it has failed.
                    if builds || asks.len() == 1 || grant <= 12 {
                        // The last charge is made whole: the gate comes to a face by its loops and uses.
                        assert!(used <= grant + 11, "{grant} {used}");
                    }
                }
            }
        }
    }
}

/// A stop ends the offset wherever a wall comes to its axis, on a body that is declined too.
#[test]
fn a_closing_wall_stops_when_asked() {
    let doc = Document::default();
    let settings = Settings::new();
    let stop = Stop::new();
    stop.set();
    let crossed = all(
        &block([0.; 3], [20., 20., 10.]),
        &[
            post(Point3::new(10., 10., -1.), Vec3::Z, 2., 12.),
            post(Point3::new(4., 4., -1.), Vec3::Z, 1., 12.),
        ],
        BooleanOp::Subtract,
    );
    let [(through, wall, ..), ..] = round_walls();
    let second = crossed
        .faces()
        .find(|f| matches!(f.surface(), Surface::Cylinder(_)));
    for (b, wall) in [(&through, wall), (&crossed, second.unwrap().id())] {
        let every: Vec<_> = b.faces().map(|f| (f.id(), mm(2.))).collect();
        for asks in [&[(wall, mm(2.5))][..], &every[..]] {
            let mut scratch = Scratch::new();
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let err = offset_faces(b, asks, Join::Extend, &mut cx).unwrap_err();
            assert_eq!(err.kind(), ErrorKind::Cancelled, "{err:?}");
        }
    }
}

/// What may reach into the space that closes is told only where the body is convex without the
/// wall: a plate with a second hole, and one with a step, keep the refusal that names the wall.
#[test]
fn a_wall_on_a_body_not_convex_without_it_is_refused() {
    let hole = post(Point3::new(10., 10., -1.), Vec3::Z, 2., 12.);
    let second = post(Point3::new(4., 4., -1.), Vec3::Z, 1., 12.);
    let step = block([15., -1., 5.], [21., 21., 11.]);
    for other in [second, step] {
        let b = all(
            &block([0.; 3], [20., 20., 10.]),
            &[hole.clone(), other],
            BooleanOp::Subtract,
        );
        let is = |s: &Surface| matches!(s, Surface::Cylinder(c) if c.radius().mm() > 1.5);
        let wall = b.faces().find(|f| is(f.surface())).unwrap().id();
        let asks = [(wall, mm(2.5))];
        let err = run(Proofs::Prove, |cx| {
            offset_faces(&b, &asks, Join::Extend, cx)
        })
        .unwrap_err();
        assert_eq!(err.kind(), ErrorKind::Refused, "{err:?}");
        assert!(format!("{err:?}").contains(&format!("{wall:?}")), "{err:?}");
    }
}

// A crossing R3 bore still has a millimetre of radius after the R2 bore closes.
// The wall is interrupted, so keep the named refusal.
#[test]
fn a_cross_bore_is_not_filled_in() {
    let b = all(
        &block([0.; 3], [20., 20., 10.]),
        &[
            post(Point3::new(10., 10., -1.), Vec3::Z, 2., 12.),
            post(Point3::new(-1., 10., 5.), Vec3::X, 3., 22.),
        ],
        BooleanOp::Subtract,
    );
    let asks: Vec<_> = b.faces().map(|f| (f.id(), mm(2.))).collect();
    for proofs in [Proofs::Prove, Proofs::Sample] {
        run(proofs, |cx| {
            let err = offset_faces(&b, &asks, Join::Extend, cx).unwrap_err();
            assert!(
                matches!(err.kind(), ErrorKind::Refused | ErrorKind::Unsupported),
                "{err:?}"
            );
        });
    }
}

/// The block 60 x 40 x 30 centred on the z axis, with a hole 6 x 6 down it, less `tools`.
fn centred(tools: &[Brep]) -> Brep {
    let hole = block([-3., -3., -5.], [3., 3., 35.]);
    let b = all(
        &block([-30., -20., 0.], [30., 20., 30.]),
        &[hole],
        BooleanOp::Subtract,
    );
    all(&b, tools, BooleanOp::Subtract)
}

/// Each end round the hole split in four along its corners' diagonals.
fn mitred(b: &Brep) -> Brep {
    let mut b = b.clone();
    for along in [Vec3::new(1., -1., 0.), Vec3::new(-1., 1., 0.)] {
        let at = Frame::new(Point3::new(0., 0., -10.), Vec3::Z, along).unwrap();
        let quarter = run(Proofs::Prove, |cx| {
            scx_make::block(&at, [mm(90.), mm(90.), mm(60.)], cx)
        })
        .unwrap()
        .body;
        b = run(Proofs::Prove, |cx| {
            imprint(&b, &quarter, Imprint::Edges, cx)
        })
        .unwrap()
        .body;
    }
    b
}

/// Every face of `b` moved by each of `by`.
fn every(b: &Brep, by: &[f64], volume: impl Fn(f64) -> f64) {
    for &d in by {
        let asks: Vec<_> = b.faces().map(|f| (f.id(), d)).collect();
        builds(b, &asks, volume(d));
    }
}

/// Short of closing, just closed, and past it, straight and turned.
#[test]
fn a_hole_through_a_block_closes() {
    let b = holed(&[square(-5.)]);
    let volume = |d: f64| grown(d) - square_left(6., d) * (30. + 2. * d);
    every(&b, &[2.9, 3., 3.1, 4., 7., 25.], volume);
    every(&turned(&b), &[2.9, 3., 4.], volume);
}

#[test]
fn a_blind_hole_closes() {
    every(&holed(&[square(10.)]), &[2., 3., 4., 11.], |d| {
        grown(d) - square_left(6., d) * 20.
    });
}

/// Two holes, of which one closes first; then both, each at its own time.
#[test]
fn two_holes_close_one_after_the_other() {
    let b = holed(&[square(-5.), block([10., 10., -5.], [18., 18., 35.])]);
    every(&b, &[3.5, 5.], |d| {
        grown(d) - (square_left(6., d) + square_left(8., d)) * (30. + 2. * d)
    });
}

/// A hole through both walls of a square tube.
#[test]
fn a_hole_through_two_walls_closes_in_both() {
    let b = holed(&[block([-5., 5., 5.], [65., 35., 25.]), square(-5.)]);
    every(&b, &[2., 4.], |d| {
        let bore = (60. + 2. * d) * left(30., d) * left(20., d);
        grown(d) - bore - 2. * square_left(6., d) * (5. + 2. * d)
    });
}

/// Once the mouth has closed, the chamber's ceiling is whole and comes down whole.
#[test]
fn a_mouth_closes_and_the_chamber_under_it_stays() {
    let b = holed(&[block([20., 10., 5.], [40., 30., 20.]), square(15.)]);
    every(&b, &[2., 4., 7.], |d| {
        let chamber = square_left(20., d) * left(15., d);
        grown(d) - chamber - square_left(6., d) * (10. + 2. * d)
    });
}

/// The hole in a counterbore's floor closes, then the counterbore does.
#[test]
fn a_counterbore_closes_after_its_hole() {
    let b = holed(&[block([20., 10., 20.], [40., 30., 35.]), square(-5.)]);
    every(&b, &[2., 4., 11.], |d| {
        grown(d) - square_left(20., d) * 10. - square_left(6., d) * (20. + 2. * d)
    });
}

/// An L of two legs 6 wide and 20 long: past 3 nothing is left of it, however far.
#[test]
fn a_hole_with_a_corner_closes() {
    let leg = block([20., 10., -5.], [26., 30., 35.]);
    let b = holed(&[block([20., 10., -5.], [40., 16., 35.]), leg]);
    every(&b, &[2., 4., 11.], |d| {
        let (long, wide) = (left(20., d), left(6., d));
        grown(d) - (2. * long * wide - wide * wide) * (30. + 2. * d)
    });
}

/// A closed chamber 9 x 7 x 4 with an arm 2 wide into its side. The arm closes at 1, as another of
/// its walls comes level with the chamber's; the chamber goes on and closes at 2.
#[test]
fn an_arm_of_a_chamber_closes_and_the_chamber_stays() {
    let arm = block([12., 9., 4.], [16., 11., 8.]);
    let b = holed(&[arm, block([4., 4., 7.], [13., 11., 11.])]);
    every(&b, &[1., 1.5, 2.5], |d| {
        grown(d) - left(9., d) * left(7., d) * left(4., d)
    });
}

/// The other way round: a boss moved in from all its sides is gone, and its plate is flat there.
#[test]
fn a_boss_is_gone() {
    let plate = block([0.; 3], [60., 40., 20.]);
    let boss = block([27., 17., 20.], [33., 23., 40.]);
    let b = all(&plate, &[boss], BooleanOp::Union);
    every(&b, &[-2., -3., -4., -7.], |d| {
        let plate = (60. + 2. * d) * (40. + 2. * d) * (20. + 2. * d);
        plate + square_left(6., -d) * 20.
    });
}

/// The hole closes the same where each end round it is four faces, split along the diagonals.
#[test]
fn a_hole_closes_under_split_faces() {
    let whole = all(
        &block([-20., -20., 0.], [20., 20., 30.]),
        &[block([-3., -3., -5.], [3., 3., 35.])],
        BooleanOp::Subtract,
    );
    // On the longer block the cuts also part its two long sides, across the ends' own cuts.
    for (whole, long, more) in [(whole, 40., 6), (centred(&[]), 60., 10)] {
        let b = mitred(&whole);
        assert_eq!(b.faces().count(), whole.faces().count() + more);
        let volume =
            |d: f64| ((long + 2. * d) * (40. + 2. * d) - square_left(6., d)) * (30. + 2. * d);
        every(&b, &[-2., 1., 2., 3., 4., 7.], volume);
        every(&turned(&b), &[4.], volume);
    }
}

/// Two crossed bars under one top, moved in: the narrower one is gone first, and by then more of
/// the top's outline is inside out than not. What is left of the top is still the top, named after
/// it, and goes on down.
#[test]
fn a_top_that_is_mostly_inside_out_keeps_its_name() {
    let b = all(
        &block([9., 8., 6.], [16., 11., 16.]),
        &[block([10., 6., 9.], [14., 16., 16.])],
        BooleanOp::Union,
    );
    let by = |k: f64| -> Vec<(FaceId, Length)> {
        b.faces()
            .map(|f| {
                let ps: Vec<Point3> = f.uses().map(|u| u.start().point()).collect();
                let flat =
                    |r: fn(&Point3) -> f64| ps.iter().all(|p| (r(p) - r(&ps[0])).abs() < 1e-9);
                let d = if flat(|p| p.x) {
                    3.
                } else if flat(|p| p.y) {
                    1.
                } else {
                    2.
                };
                (f.id(), mm(-d * k))
            })
            .collect()
    };
    let top = b
        .faces()
        .find(|f| f.uses().all(|u| (u.start().point().z - 16.).abs() < 1e-9))
        .unwrap()
        .id();
    for (k, volume) in [(0.77, 2.38 * 1.46 * 6.92), (1., 6.)] {
        run(Proofs::Prove, |cx| {
            let made = offset_faces(&b, &by(k), Join::Extend, cx).unwrap();
            assert_eq!(made.changes.faces.kept(top).len(), 1, "{k}");
        });
        let asks: Vec<_> = by(k).iter().map(|&(f, d)| (f, d.mm())).collect();
        builds(&b, &asks, volume);
    }
}

/// A hole a few zones longer than wide closes across a hair after it closes along: which comes
/// first is not told, and it is refused by name. Sixty zones longer, it is.
#[test]
fn closings_too_near_to_order_are_refused() {
    let zone = block([0.; 3], [1.; 3]).resolution().zone().mm();
    let hole = |more: f64| holed(&[block([27., 17., -5.], [33. + more * zone, 23., 35.])]);
    let near = hole(5.);
    let asks: Vec<_> = near.faces().map(|f| (f.id(), mm(4.))).collect();
    let made = run(Proofs::Prove, |cx| {
        offset_faces(&near, &asks, Join::Extend, cx).map(|m| m.body)
    });
    assert!(
        matches!(
            made,
            Err(OffsetError::Unsupported(
                OffsetUnsupported::TopologyChanges { .. }
            ))
        ),
        "{made:?}"
    );
    every(&hole(60.), &[4.], grown);
}

/// The hole's walls by unlike distances along x and y, the outside by the same.
#[test]
fn a_hole_closes_by_unlike_distances_along_x_and_y() {
    let b = holed(&[square(-5.)]);
    for (x, y) in [(4., 3.5), (12., 4.), (4., 1.)] {
        let asks: Vec<_> = b
            .faces()
            .map(|f| {
                let p = f.uses().next().unwrap().start().point();
                let flat = |r: fn(&Point3) -> f64| {
                    f.uses()
                        .all(|u| (r(&u.start().point()) - r(&p)).abs() < 1e-9)
                };
                let d = if flat(|p| p.x) {
                    x
                } else if flat(|p| p.y) {
                    y
                } else {
                    1.
                };
                (f.id(), d)
            })
            .collect();
        builds(&b, &asks, (60. + 2. * x) * (40. + 2. * y) * 32.);
    }
}

/// A top pushed down past a closed void while the rest goes out a little is no such move: it is
/// made in one go, and the void is gone with what was over it.
#[test]
fn a_top_pushed_past_a_void_takes_it_along() {
    let b = all(
        &block([0.; 3], [20., 20., 30.]),
        &[block([5., 5., 10.], [15., 15., 20.])],
        BooleanOp::Subtract,
    );
    let asks: Vec<_> = b
        .faces()
        .map(|f| {
            let top = f.uses().all(|u| (u.start().point().z - 30.).abs() < 1e-9);
            (f.id(), if top { -25. } else { 0.1 })
        })
        .collect();
    builds(&b, &asks, 20.2 * 20.2 * 5.1);
}

/// Two cubes that overlap at a corner, moved in by more than 1, come apart (row PF9091): nothing
/// stays between them where their corners have passed each other. At 1 the two corners are one
/// point.
#[test]
fn two_cubes_come_apart() {
    let b = all(
        &block([4.; 3], [14.; 3]),
        &[block([12.; 3], [20.; 3])],
        BooleanOp::Union,
    );
    let cube = |x: f64| x * x * x;
    for (d, lumps, touches) in [
        (0.9, 1, 0),
        (1., 1, 1),
        (1.1, 2, 0),
        (1.5, 2, 0),
        (1.9, 2, 0),
    ] {
        let asks: Vec<_> = b.faces().map(|f| (f.id(), -d)).collect();
        let volume = cube(10. - 2. * d) + cube(8. - 2. * d) - cube(left(2., d));
        parts(&b, &asks, volume, lumps, touches);
    }
}

/// Two halls 4 high and a neck between them, 4 wide and 4 high: all of it closes at 2, the halls down
/// and the neck both ways across. The neck has no edge across it.
#[test]
fn a_neck_between_two_halls_closes_with_them() {
    let b = holed(&[
        block([5., 10., 10.], [20., 30., 14.]),
        block([40., 10., 10.], [55., 30., 14.]),
        block([15., 18., 10.], [45., 22., 14.]),
    ]);
    every(&b, &[1., 2., 2.5, 4.], |d| {
        let (halls, neck) = (
            2. * left(15., d) * left(20., d),
            (20. + 2. * d) * left(4., d),
        );
        grown(d) - (halls + neck) * left(4., d)
    });
}

/// A chamber of four crossed boxes: on the way what is left is a leg and its foot, with a neck between
/// them that closes as they do, both ways across. By 4 nothing is left.
#[test]
fn a_leg_and_its_foot_close_at_once() {
    let b = all(
        &block([0.; 3], [20.; 3]),
        &[
            block([7., 7., 10.], [16., 9., 16.]),
            block([5., 5., 4.], [13., 14., 8.]),
            block([8., 7., 4.], [15., 16., 10.]),
            block([8., 4., 4.], [14., 12., 14.]),
        ],
        BooleanOp::Subtract,
    );
    every(&b, &[4., 5.], |d| {
        let side = 20. + 2. * d;
        side * side * side
    });
}

/// Four boxes joined, moved in by 3, 1 and 2 along x, y and z. On the way a floor and an
/// underside come level and touch at a corner alone, as something else closes, and part again.
/// By hand: the boxes hold all of x 9 to 16, y 8 to 12, z 5 to 12 together, which leaves
/// 1 x 2 x 3, and nothing beside it is wide enough every way.
#[test]
fn a_floor_and_an_underside_that_touch_at_a_corner_part() {
    let b = all(
        &block([11., 8., 5.], [16., 12., 12.]),
        &[
            block([3., 8., 8.], [11., 13., 12.]),
            block([9., 5., 5.], [12., 15., 10.]),
            block([10., 10., 3.], [14., 14., 13.]),
        ],
        BooleanOp::Union,
    );
    let asks: Vec<_> = b
        .faces()
        .map(|f| {
            let ps: Vec<Point3> = f.uses().map(|u| u.start().point()).collect();
            let flat = |r: fn(&Point3) -> f64| ps.iter().all(|p| (r(p) - r(&ps[0])).abs() < 1e-9);
            let d = if flat(|p| p.x) {
                3.
            } else if flat(|p| p.y) {
                1.
            } else {
                2.
            };
            (f.id(), -d)
        })
        .collect();
    builds(&b, &asks, 6.);
}

/// The prism over the polygon `p`, given counterclockwise, from `lo` to `hi`.
fn prism(p: &[[f64; 2]], lo: f64, hi: f64) -> Brep {
    let to = |q: [f64; 2]| Point2::new(q[0], q[1]);
    let ring = (0..p.len())
        .map(|i| Segment::line(to(p[i]), to(p[(i + 1) % p.len()])))
        .collect();
    let r = Region::new(ring, vec![], Document::default().resolution()).unwrap();
    let at = Frame::new(Point3::new(0., 0., 0.), Vec3::Z, Vec3::X).unwrap();
    run(Proofs::Prove, |cx| {
        extrude(&r, &at, Span::new(mm(lo), mm(hi)), cx)
    })
    .unwrap()
    .body
}

/// The right triangle with legs `w` along x and y.
fn corner(w: f64) -> Vec<[f64; 2]> {
    vec![[0., 0.], [w, 0.], [0., w]]
}

/// What is left of its area when its three walls come in by `d`.
fn corner_left(w: f64, d: f64) -> f64 {
    let w = (w - (2. + 2_f64.sqrt()) * d).max(0.);
    0.5 * w * w
}

/// A triangular throat between two wider pockets that share two of its walls. Its three walls meet
/// on one line at one moment; no two of them face each other, and at its ends one edge alone turns
/// round.
#[test]
fn a_triangular_throat_closes() {
    let tool = all(
        &prism(&corner(6.), -20., 20.),
        &[
            prism(&corner(16.), 10., 20.),
            prism(&corner(16.), -20., -10.),
        ],
        BooleanOp::Union,
    );
    let b = all(
        &block([-10., -10., -19.], [30., 30., 19.]),
        &[tool],
        BooleanOp::Subtract,
    );
    assert_eq!(b.faces().count(), 13);
    let shut = 6. / (2. + 2_f64.sqrt());
    let volume = |d: f64| {
        let side = 40. + 2. * d;
        side * side * (38. + 2. * d)
            - 18. * corner_left(16., d)
            - (20. + 2. * d) * corner_left(6., d)
    };
    every(&b, &[1., 1.7, shut, 1.8, 2., 3., 5.], volume);
    every(&turned(&b), &[1.7, 2., 3.], volume);
}

/// The other way round: a triangular post between two plates that share two of its walls parts them.
#[test]
fn a_triangular_post_parts() {
    let b = all(
        &prism(&corner(6.), -20., 20.),
        &[
            prism(&corner(30.), 10., 20.),
            prism(&corner(30.), -20., -10.),
        ],
        BooleanOp::Union,
    );
    for (d, lumps) in [(1., 1), (1.7, 1), (1.8, 2), (2.5, 2)] {
        let asks: Vec<_> = b.faces().map(|f| (f.id(), -d)).collect();
        let volume =
            2. * (10. - 2. * d) * corner_left(30., d) + (20. + 2. * d) * corner_left(6., d);
        parts(&b, &asks, volume, lumps, 0);
    }
}

/// The triangular throat's walls by 1 along x and y and by 4 along the line between them, for each 1 the
/// ends go. No convex shape reaches that far in those ways, and the throat closes as soon as its
/// walls meet all the same.
#[test]
fn a_triangular_throat_closes_by_distances_no_convex_shape_has() {
    let b = all(
        &block([-10., -10., -19.], [30., 30., 19.]),
        &[
            prism(&corner(6.), -20., 20.),
            prism(&corner(16.), 10., 20.),
            prism(&corner(16.), -20., -10.),
        ],
        BooleanOp::Subtract,
    );
    let area = |w: f64, d: f64| {
        let w = (w - (2. + 4. * 2_f64.sqrt()) * d).max(0.);
        0.5 * w * w
    };
    for d in [0.5, 0.8, 1., 2., 2.5] {
        let asks: Vec<_> = b
            .faces()
            .map(|f| {
                let n = f.outward_flat().unwrap().1;
                let leans = n.x.abs() > 0.1 && n.y.abs() > 0.1;
                (f.id(), if leans { 4. * d } else { d })
            })
            .collect();
        let side = 40. + 2. * d;
        let volume =
            side * side * (38. + 2. * d) - 18. * area(16., d) - (20. + 2. * d) * area(6., d);
        builds(&b, &asks, volume);
    }
}

/// A throat with a gabled section, five walls, between two pockets that go deeper on one side. Its two
/// upright walls close to nothing first, then the triangle that is left closes, then the pockets.
#[test]
fn a_gabled_throat_closes_in_turn() {
    let gable = |low: f64| vec![[-3., low], [3., low], [3., 1.], [0., 4.], [-3., 1.]];
    let b = all(
        &block([-20., -20., -19.], [20., 20., 19.]),
        &[
            prism(&gable(-3.), -20., 20.),
            prism(&gable(-8.), 10., 20.),
            prism(&gable(-8.), -20., -10.),
        ],
        BooleanOp::Subtract,
    );
    let area = |low: f64, d: f64| {
        let (root, floor) = (2_f64.sqrt(), low + d);
        let (half, top) = (left(6., d) / 2., 4. - root * d);
        // Where the gable stands on the walls.
        let eaves = top - half;
        if eaves > floor {
            2. * half * (eaves - floor) + half * half
        } else {
            let high = (top - floor).max(0.);
            high * high
        }
    };
    every(&b, &[1., 2.8, 2.86, 2.95, 3.2, 5.], |d| {
        let side = 40. + 2. * d;
        side * side * (38. + 2. * d) - 18. * area(-8., d) - (20. + 2. * d) * area(-3., d)
    });
}

/// A notch with a bevel in its corner, moved by Move Face: one wall and an end, both walls, or all
/// three, short of the place where the bevel closes, at it and past it. When both walls advance
/// the bevel's width goes down twice as fast.
#[test]
fn an_inside_bevel_closes_with_a_moving_end_or_two_moving_sides() {
    let b = prism(
        &[
            [0., 0.],
            [20., 0.],
            [20., 10.],
            [10.25, 10.],
            [10., 10.25],
            [10., 20.],
            [0., 20.],
        ],
        0.,
        20.,
    );
    let at = |n: Vec3, d: f64| {
        let mut on = b.faces().filter(|f| {
            let (o, m) = f.outward_flat().unwrap();
            (m - n).length() < 1e-9 && (o.to_vec().dot(n) - d).abs() < 1e-9
        });
        on.next().unwrap().id()
    };
    let (wall, other, end) = (at(Vec3::X, 10.), at(Vec3::Y, 10.), at(-Vec3::Z, 0.));
    let half = 0.5_f64.sqrt();
    let bevel = at(Vec3::new(half, half, 0.), 20.25 * half);
    for (both, cap) in [(false, true), (true, false), (true, true)] {
        let mut picks = vec![wall];
        if both {
            picks.push(other);
        }
        if cap {
            picks.push(end);
        }
        let width = if both { 0.125 } else { 0.25 };
        // 0.9 of a zone short, two walls leave legs of 1.8 zones, and a bevel 2.5 wide.
        let near = if both { width - 9e-6 } else { width - 1e-5 };
        for d in [-0.3, width - 1e-5, near, width, width + 1e-5, 0.5] {
            let y = if both { d } else { 0. };
            let lower = if cap { d } else { 0. };
            let left = (0.25_f64 - d - y).max(0.);
            let area = 400. - (10. - d) * (10. - y) + left * left / 2.;
            let orders = if picks.len() == 3 { 6 } else { 2 };
            for order in 0..orders {
                for proofs in [Proofs::Prove, Proofs::Sample] {
                    run(proofs, |cx| {
                        let by = Motion::Offset(mm(d));
                        let out = direct::move_faces(&b, &picks, by, cx).unwrap();
                        let check = scx_check::check(&out.body, cx, scx_check::Scope::Full);
                        assert!(check.unwrap().is_clean(), "{picks:?} by {d}");
                        let got = volume_of(&out.body);
                        let want = area * (20. + lower);
                        assert!(
                            (got - want).abs() < 1e-6,
                            "{picks:?} by {d}: {got} for {want}"
                        );
                        // Up to a zone short of the closing the bevel is 1.4 zones wide or more: it stays.
                        let gone = d >= width;
                        assert_eq!(out.body.faces().len(), if gone { 8 } else { 9 });
                        for f in out.changes.faces.kept(bevel) {
                            let f = out.body.face(f).unwrap();
                            let long = f
                                .uses()
                                .map(|u| (u.end().point() - u.start().point()).length());
                            let wide = long.fold(f64::INFINITY, f64::min);
                            assert!((wide - left * 2.0_f64.sqrt()).abs() < 1e-9, "{wide}");
                        }
                        assert_eq!(out.changes.faces.kept(bevel).is_empty(), gone);
                        assert_eq!(out.report.warnings.len(), usize::from(gone));
                        if gone {
                            let warning = &out.report.warnings[0];
                            assert_eq!(warning.entity, Entity::Face(bevel));
                            assert!(matches!(warning.kind, WarningKind::FaceUsedUp { .. }));
                        }
                        for &id in &picks {
                            assert_eq!(out.changes.faces.kept(id), [id]);
                        }
                    });
                }
                if order % 2 == 0 {
                    picks.swap(0, 1);
                } else if picks.len() == 3 {
                    picks.swap(1, 2);
                }
            }
        }
    }
}

/// A block 20 x 20 x 20 with a bevel 1 x 3 along an edge, and a groove across it half as deep as
/// the bevel. The bevelled side comes in, and the bevel closes on the way. Up to the zone before
/// or after that, the corners left lie where the faces left meet. One stood on the bevel's old
/// edge, up to the zone off the side: the volume was off by it, and at the zone itself the check
/// could not decide.
#[test]
fn a_bevel_closes_with_a_groove_across_it() {
    let bar = prism(
        &[[-10., -10.], [10., -10.], [10., 7.], [9., 10.], [-10., 10.]],
        -10.,
        10.,
    );
    let groove = block([-11., 8.5, -2.], [11., 11., 3.]);
    let b = all(&bar, &[groove], BooleanOp::Subtract);
    let mut on = b.faces().filter(|f| {
        f.outward_flat()
            .is_some_and(|(_, n)| (n - Vec3::X).length() < 1e-9)
    });
    let side = on.next().unwrap().id();
    for by in [-1e-6, 0., 1e-7, 1e-6, 1e-5, 0.4] {
        let d = 1. + by;
        builds(&b, &[(side, -d)], (20. - d) * (400. - 5. * 1.5));
    }
}
