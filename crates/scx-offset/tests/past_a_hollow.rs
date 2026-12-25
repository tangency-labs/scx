// Written for solidcorex. Apache-2.0.
//! Faces pushed wholly past a slot, a bore or a closed void they share no edge with (row
//! PF8428). No two faces cross once the wall is past, so the hollow used to stay in the space
//! the wall had cut, and its volume came off twice: 2412 mm3 for 2460 on plain planes.
//!
//! The plate is 30 x 20 x 5 with a 6 x 6 opening, x 8 to 14. The hollow is 4 x 4, x 19 to 23, so
//! the opening's wall at x = 14 reaches it at 5, is past it at 9 and out of the plate at 16.
#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_local::{LocalError, LocalRefusal, Motion, MoveRefusal};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath::hypot;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, OffsetError, OffsetUnsupported, direct, offset_faces};
use scx_surface::Surface;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// `f` under `proofs`, nets read as the planes they are where `promote`.
fn run<T>(proofs: Proofs, promote: bool, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new()
        .with_proofs(proofs)
        .with_geometry_promotion_disabled(!promote);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn made<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    run(Proofs::Prove, true, f)
}

fn at([x, y, z]: [f64; 3]) -> Frame {
    Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap()
}

fn block(o: [f64; 3], size: [f64; 3]) -> Brep {
    made(|cx| scx_make::block(&at(o), size.map(mm), cx))
        .unwrap()
        .body
}

fn joined(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    made(|cx| boolean(a, b, op, cx)).unwrap().body
}

/// The plate with its opening, less `hollows`.
fn plate(hollows: &[([f64; 3], [f64; 3])]) -> Brep {
    let mut b = block([0.; 3], [30., 20., 5.]);
    for &(o, size) in [([8., 7., -1.], [6., 6., 8.])].iter().chain(hollows) {
        b = joined(&b, &block(o, size), BooleanOp::Subtract);
    }
    b
}

const SLOT: ([f64; 3], [f64; 3]) = ([19., 8., -1.], [4., 4., 8.]);
const VOID: ([f64; 3], [f64; 3]) = ([19., 8., 1.], [4., 4., 3.]);

fn nets(b: &Brep) -> Brep {
    scx_bodyq::nurbs_twin(b, &[]).unwrap().body
}

/// The faces all of whose corners are `on`.
fn faces(b: &Brep, on: impl Fn(Point3) -> bool) -> Vec<FaceId> {
    b.faces()
        .filter(|f| {
            f.uses()
                .all(|u| on(u.start().point()) && on(u.end().point()))
        })
        .map(scx_brep::Face::id)
        .collect()
}

fn wall_at(b: &Brep, x: f64) -> Vec<FaceId> {
    faces(b, |p| (p.x - x).abs() < 1e-6)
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

/// `picks` pushed in by `by` with Offset Face, under both proof modes and in both orders of the
/// picks: the volume of the clean body, or the refusal.
fn pushed(b: &Brep, picks: &[FaceId], by: f64, promote: bool) -> Result<f64, OffsetError> {
    let mut all = Vec::new();
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for back in [false, true] {
            let mut asks: Vec<_> = picks.iter().map(|&f| (f, mm(-by))).collect();
            if back {
                asks.reverse();
            }
            all.push(run(proofs, promote, |cx| {
                offset_faces(b, &asks, Join::Extend, cx).map(|m| clean_volume(&m.body, cx))
            }));
        }
    }
    let first = all.remove(0);
    for other in all {
        match (&first, &other) {
            (Ok(a), Ok(b)) => assert!((a - b).abs() < 1e-6, "{by}: {a} and {b}"),
            (Err(a), Err(b)) => assert_eq!(a.name(), b.name(), "{by}: {a:?} and {b:?}"),
            _ => panic!("{by}: {first:?} and {other:?}"),
        }
    }
    first
}

/// The same push by the direct move.
fn moved(b: &Brep, picks: &[FaceId], by: f64, promote: bool) -> Result<f64, OffsetError> {
    run(Proofs::Sample, promote, |cx| {
        let made = direct::move_faces(b, picks, Motion::Offset(mm(-by)), cx)?;
        Ok(clean_volume(&made.body, cx))
    })
}

fn builds(b: &Brep, picks: &[FaceId], by: f64, promote: bool, volume: f64) {
    let got = pushed(b, picks, by, promote).unwrap_or_else(|e| panic!("{by}: {e:?}"));
    assert!((got - volume).abs() < 1e-6, "{by}: {got} for {volume}");
}

/// The right volume or a refusal by name, never another body.
fn right_or_refused(got: Result<f64, OffsetError>, volume: f64, what: &str) {
    match got {
        Ok(v) => assert!((v - volume).abs() < 1e-6, "{what}: {v} for {volume}"),
        Err(
            OffsetError::Unsupported(OffsetUnsupported::TopologyChanges { .. })
            | OffsetError::Local(LocalError::Refused(LocalRefusal::Move(MoveRefusal::PassesAsNet {
                ..
            }))),
        ) => {}
        Err(e) => panic!("{what}: {e:?}"),
    }
}

/// One wall alone leaves no hole to fill, so the push is refused where the nets are not read as
/// planes; solidcore refuses it from 5 on too.
#[test]
fn a_net_wall_pushed_past_a_slot_is_right_or_refused() {
    let b = nets(&plate(&[SLOT]));
    let wall = wall_at(&b, 14.);
    // The opening grows by 30 a millimetre, of which 20 were the slot's between 5 and 9.
    let left = |by: f64| 2740. - 30. * by + 20. * (by - 5.).clamp(0., 4.);
    for by in [1., 4.99] {
        builds(&b, &wall, by, false, left(by));
    }
    for by in [5., 6., 9., 9.01, 12., 15.99] {
        for promote in [false, true] {
            let what = format!("{by}, promoted {promote}");
            right_or_refused(pushed(&b, &wall, by, promote), left(by), &what);
        }
    }
}

/// All the walls of a hole do leave one to fill, so it is cut by the grown hole.
#[test]
fn a_net_hole_grown_past_another_takes_it_in() {
    let plate = block([0.; 3], [40., 40., 5.]);
    let opening = joined(
        &plate,
        &block([18., 18., -1.], [4., 4., 8.]),
        BooleanOp::Subtract,
    );
    let both = joined(
        &opening,
        &block([25., 19., -1.], [2., 2., 8.]),
        BooleanOp::Subtract,
    );
    let b = nets(&both);
    let near = |v: f64| (17.9..22.1).contains(&v);
    let walls = faces(&b, |p| near(p.x) && near(p.y));
    assert_eq!(walls.len(), 4);
    builds(&b, &walls, 2., false, 8000. - 5. * 64. - 20.);
    for by in [6., 10.] {
        builds(
            &b,
            &walls,
            by,
            false,
            8000. - 5. * (4. + 2. * by) * (4. + 2. * by),
        );
    }

    let bore = |x: f64, r: f64| {
        made(|cx| scx_make::cylinder(&at([x, 20., -1.]), mm(r), mm(8.), cx))
            .unwrap()
            .body
    };
    let bored = joined(&plate, &bore(20., 2.), BooleanOp::Subtract);
    let b = nets(&joined(&bored, &bore(25., 1.), BooleanOp::Subtract));
    let wall = faces(&b, |p| (hypot(p.x - 20., p.y - 20.) - 2.).abs() < 1e-6);
    for by in [5., 8.] {
        builds(
            &b,
            &wall,
            by,
            false,
            8000. - 5. * PI * (2. + by) * (2. + by),
        );
    }
}

/// A closed void shares no face with the opening, so nothing at all crosses once the wall is past
/// it. Just short of it, ending on its far side and just beside it stay as they were.
#[test]
fn a_wall_pushed_past_a_closed_void_takes_it_in() {
    let b = plate(&[VOID]);
    let left = |by: f64| 2772. - 30. * by + 12. * (by - 5.).clamp(0., 4.);
    for by in [-3., 4.99, 7., 9., 9.01, 12., 15.9, 16.] {
        builds(&b, &wall_at(&b, 14.), by, true, left(by));
        let direct = moved(&b, &wall_at(&b, 14.), by, true).unwrap();
        assert!((direct - left(by)).abs() < 1e-6, "direct, {by}: {direct}");
    }
    // The outer wall at x = 30 reaches the void at 7 and is past it at 11.
    for by in [8., 12., 15.] {
        let void = 12. * (by - 7_f64).clamp(0., 4.);
        builds(&b, &wall_at(&b, 30.), by, true, 2772. - 100. * by + void);
    }
    // The void's own wall is no hollow passed.
    builds(&b, &wall_at(&b, 19.), 3., true, 2772. - 36.);

    let beside = plate(&[([19., 13.5, 1.], [4., 3., 3.])]);
    builds(&beside, &wall_at(&beside, 14.), 12., true, 2784. - 360.);

    let two = plate(&[([16., 8., 1.], [1., 4., 3.]), VOID]);
    builds(&two, &wall_at(&two, 14.), 4., true, 2760. - 120. + 12.);
    builds(&two, &wall_at(&two, 14.), 12., true, 2760. - 360. + 60.);
}

/// A void inside a boss whose top is pushed down past it.
#[test]
fn a_boss_pushed_down_past_its_void_takes_it_in() {
    let boss = joined(
        &block([0.; 3], [20., 20., 5.]),
        &block([5., 5., 4.], [10., 10., 11.]),
        BooleanOp::Union,
    );
    let b = joined(&boss, &block([8.; 3], [4.; 3]), BooleanOp::Subtract);
    let top = faces(&b, |p| (p.z - 15.).abs() < 1e-6);
    for (by, volume) in [(-2., 3136.), (2., 2736.), (5., 2468.), (9., 2100.)] {
        builds(&b, &top, by, true, volume);
    }
}

/// The nets of the plate with the void, promotion off: never the void left standing.
#[test]
fn a_net_wall_pushed_past_a_closed_void_is_right_or_refused() {
    let b = nets(&plate(&[VOID]));
    let wall = wall_at(&b, 14.);
    builds(&b, &wall, 2., false, 2712.);
    for by in [7_f64, 9.01, 12., 15.9] {
        let volume = 2772. - 30. * by + 12. * (by - 5.).clamp(0., 4.);
        for promote in [false, true] {
            let what = format!("{by}, promoted {promote}");
            right_or_refused(pushed(&b, &wall, by, promote), volume, &what);
            right_or_refused(moved(&b, &wall, by, promote), volume, &what);
        }
    }
}

/// Holes grown on all sides past a closed void: a square opening, and a ball in the solid, whose
/// one face is offset by a route of its own.
#[test]
fn a_hole_grown_past_a_closed_void_takes_it_in() {
    let near = |v: f64| (17.9..22.1).contains(&v);
    let plate = block([0.; 3], [40., 40., 5.]);
    let opening = joined(
        &plate,
        &block([18., 18., -1.], [4., 4., 8.]),
        BooleanOp::Subtract,
    );
    let b = joined(
        &opening,
        &block([25., 19., 1.], [2., 2., 3.]),
        BooleanOp::Subtract,
    );
    let walls = faces(&b, |p| near(p.x) && near(p.y));
    assert_eq!(walls.len(), 4);
    builds(&b, &walls, 2., true, 8000. - 320. - 12.);
    builds(&b, &walls, 6., true, 8000. - 5. * 256.);
    let twin = nets(&b);
    let walls = faces(&twin, |p| near(p.x) && near(p.y));
    for promote in [false, true] {
        right_or_refused(pushed(&twin, &walls, 6., promote), 6720., "nets");
    }

    let ball = |c: [f64; 3], r: f64| made(|cx| scx_make::sphere(&at(c), mm(r), cx)).unwrap().body;
    let solid = block([0.; 3], [40.; 3]);
    let one = joined(&solid, &ball([20.; 3], 2.), BooleanOp::Subtract);
    let b = joined(&one, &ball([26., 20., 20.], 1.), BooleanOp::Subtract);
    let of = |r: f64| 4. / 3. * PI * r * r * r;
    let first: Vec<FaceId> = b
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Sphere(s) if s.radius().mm() > 1.5))
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(first.len(), 1);
    builds(&b, &first, 2., true, 64000. - of(4.) - of(1.));
    right_or_refused(pushed(&b, &first, 8., true), 64000. - of(10.), "ball");
}

/// Three sides moved in together past a ball: what is left has one corner within the ball's box.
#[test]
fn a_corner_moved_in_past_a_ball_takes_it_in() {
    let cube = block([-5.; 3], [10.; 3]);
    let ball = made(|cx| scx_make::sphere(&at([0.; 3]), mm(1.), cx))
        .unwrap()
        .body;
    let b = joined(&cube, &ball, BooleanOp::Subtract);
    let mut sides = wall_at(&b, -5.);
    sides.extend(faces(&b, |p| (p.y - 5.).abs() < 1e-6));
    sides.extend(faces(&b, |p| (p.z - 5.).abs() < 1e-6));
    assert_eq!(sides.len(), 3);
    builds(&b, &sides, 1., true, 729. - 4. / 3. * PI);
    right_or_refused(
        pushed(&b, &sides, 5.7, true),
        4.3 * 4.3 * 4.3,
        "past the ball",
    );
}
