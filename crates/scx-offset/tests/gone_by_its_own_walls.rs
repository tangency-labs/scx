// Written for solidcorex. Apache-2.0.
//! Offset Face on bodies of planes with a distance of its own for each face (row PF9262). Only the end
//! places count: a hole, a boss or a void whose own walls have passed each other is gone, and counts
//! for nothing where something else ends up at the same place; a face that is only passed does
//! nothing. The volumes are those of the boxes at their end places, by hand.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_boolean::{BooleanOp, Imprint, boolean, imprint};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document, FaceId, FaceSide};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, OffsetError, OffsetUnsupported, offset_faces};
use scx_surface::Surface;

/// A box, low and high along each axis.
type Bx = [[f64; 2]; 3];

/// The block most bodies here are cut from: 72000 mm3.
const PLATE: Bx = [[0., 60.], [0., 40.], [0., 30.]];
/// A hole 6 x 6 through it.
const HOLE: Bx = [[27., 33.], [17., 23.], [0., 30.]];

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn run<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn block(b: Bx) -> Brep {
    let at = Frame::new(Point3::new(b[0][0], b[1][0], b[2][0]), Vec3::Z, Vec3::X).unwrap();
    let size = b.map(|s| mm(s[1] - s[0]));
    run(Proofs::Prove, |cx| scx_make::block(&at, size, cx))
        .unwrap()
        .body
}

fn with(b: &Brep, tool: Bx, op: BooleanOp) -> Brep {
    run(Proofs::Prove, |cx| boolean(b, &block(tool), op, cx))
        .unwrap()
        .body
}

fn less(b: &Brep, tool: Bx) -> Brep {
    with(b, tool, BooleanOp::Subtract)
}

/// `b` narrower by `x` and `y` on each side.
fn narrow(b: Bx, x: f64, y: f64) -> Bx {
    [[b[0][0] + x, b[0][1] - x], [b[1][0] + y, b[1][1] - y], b[2]]
}

fn slid(b: Bx, x: f64) -> Bx {
    [[b[0][0] + x, b[0][1] + x], b[1], b[2]]
}

/// The asks that take each side of a box to its place in the second one. A face on sides of two boxes
/// goes with the last.
fn asks(b: &Brep, goes: &[(Bx, Bx)]) -> Vec<(FaceId, Length)> {
    let mut out = Vec::new();
    for f in b.faces() {
        let pts: Vec<[f64; 3]> = f
            .uses()
            .map(|u| u.start().point())
            .map(|p| [p.x, p.y, p.z])
            .collect();
        let near = |p: f64, q: f64| (p - q).abs() < 1e-9;
        let a = (0..3)
            .find(|&a| pts.iter().all(|p| near(p[a], pts[0][a])))
            .unwrap();
        let Surface::Plane(pl) = f.surface() else {
            panic!("a face that is no plane")
        };
        let z = pl.frame().z().as_vec();
        let back = f.shell(FaceSide::Back).region().is_solid();
        let n = [z.x, z.y, z.z][a] * if back { 1. } else { -1. };
        let within = |b: &Bx| {
            let on = |p: &[f64; 3], k: usize| p[k] >= b[k][0] - 1e-9 && p[k] <= b[k][1] + 1e-9;
            (0..3).all(|k| k == a || pts.iter().all(|p| on(p, k)))
        };
        let by = goes
            .iter()
            .filter(|(from, _)| within(from))
            .flat_map(|(from, to)| [0, 1].map(|s| (from[a][s], to[a][s])))
            .filter(|&(from, _)| near(from, pts[0][a]))
            .map(|(from, to)| to - from)
            .next_back()
            .unwrap();
        if by != 0. {
            out.push((f.id(), mm(by * n)));
        }
    }
    out
}

fn volume(b: &Brep) -> f64 {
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

fn turned(b: &Brep, by: Vec3) -> Brep {
    let doc = Document::default();
    let turn = Affine::rotation(Point3::new(3., -7., 11.), Vec3::new(1., 2., 3.), 0.7).unwrap();
    let mut draft = b.edit();
    draft.transform(&turn, &doc).unwrap();
    draft.transform(&Affine::translation(by), &doc).unwrap();
    draft.finish(&doc).unwrap().0
}

/// `goes` made on `b`, as it stands and turned, under both proof modes: checked in full, in `lumps`
/// lumps with `faces` faces, and the volume.
fn builds(b: &Brep, goes: &[(Bx, Bx)], want: f64, lumps: usize, faces: usize) {
    let asks = asks(b, goes);
    for b in [b.clone(), turned(b, Vec3::ZERO)] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            run(proofs, |cx| {
                let made = offset_faces(&b, &asks, Join::Extend, cx).unwrap().body;
                let check = scx_check::check(&made, cx, scx_check::Scope::Full).unwrap();
                assert!(check.is_clean(), "{goes:?}: {check:?}");
                let got = volume(&made);
                assert!((got - want).abs() < 1e-5, "{goes:?}: {got} for {want}");
                assert_eq!(made.lumps().count(), lumps, "{goes:?}");
                assert_eq!(made.faces().count(), faces, "{goes:?}");
            });
        }
    }
}

/// `goes` refused by name on `b`, as it stands and turned, under both proof modes.
fn refused(b: &Brep, goes: &[(Bx, Bx)]) {
    let asks = asks(b, goes);
    for b in [b.clone(), turned(b, Vec3::ZERO)] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let made = run(proofs, |cx| offset_faces(&b, &asks, Join::Extend, cx));
            assert!(
                matches!(
                    made,
                    Err(OffsetError::NoRoom { .. }
                        | OffsetError::Unsupported(OffsetUnsupported::TopologyChanges { .. }))
                ),
                "{goes:?}: {:?}",
                made.map(|m| volume(&m.body))
            );
        }
    }
}

/// Walls by 4, 4 and 3.5, or by 12 and 4, or closed one way only: no hole is left, whatever the
/// outside does.
#[test]
fn a_hole_closed_by_its_own_walls_is_gone() {
    let b = less(&block(PLATE), HOLE);
    for (x, y) in [(4., 4.), (4., 3.5), (12., 4.), (4., 0.), (3., 3.)] {
        for o in [0., 1., -1., -4.] {
            let to = PLATE.map(|s| [s[0] - o, s[1] + o]);
            let mut hole = narrow(HOLE, x, y);
            hole[2] = to[2];
            let want = (60. + 2. * o) * (40. + 2. * o) * (30. + 2. * o);
            builds(&b, &[(PLATE, to), (HOLE, hole)], want, 1, 6);
        }
    }
}

/// A second hole ends over the place where one closed: it is all there, 6 x 6 x 30 = 1080. The closed
/// one, turned inside out one way, would fill 2 mm of it.
#[test]
fn a_hole_moved_over_a_closed_one_is_open() {
    let second = slid(HOLE, 13.);
    let b = less(&less(&block(PLATE), HOLE), second);
    for y in [0., 4.] {
        let goes = [
            (PLATE, PLATE),
            (HOLE, narrow(HOLE, 4., y)),
            (second, slid(second, -11.)),
        ];
        builds(&b, &goes, 72000. - 1080., 1, 10);
    }
}

#[test]
fn a_boss_and_a_void_closed_by_their_own_walls_are_gone() {
    let boss: Bx = [[27., 33.], [17., 23.], [30., 38.]];
    let b = with(&block(PLATE), boss, BooleanOp::Union);
    let void: Bx = [[27., 33.], [17., 23.], [10., 16.]];
    let hollow = less(&block(PLATE), void);
    for (x, y) in [(4., 4.), (4., 0.), (4., 3.5)] {
        builds(
            &b,
            &[(PLATE, PLATE), (boss, narrow(boss, x, y))],
            72000.,
            1,
            6,
        );
        let goes = [(PLATE, PLATE), (void, narrow(void, x, y))];
        builds(&hollow, &goes, 72000., 1, 6);
    }
}

/// A through L, arms 2 and 6 wide, its sides in by 1.1: the narrow arm closes, and the wide one is left
/// 3.8 wide and 27.8 long.
#[test]
fn an_l_keeps_its_wide_arm() {
    let wide: Bx = [[10., 16.], [5., 35.], [0., 30.]];
    let thin: Bx = [[10., 40.], [5., 7.], [0., 30.]];
    let b = less(&less(&block(PLATE), wide), thin);
    let goes = [
        (PLATE, PLATE),
        (thin, narrow(thin, 1.1, 1.1)),
        (wide, narrow(wide, 1.1, 1.1)),
    ];
    builds(&b, &goes, 72000. - 3.8 * 27.8 * 30., 1, 10);
}

/// The stem 4 x 4 closes, the recess stays 14 x 14 x 10, its floor whole.
#[test]
fn a_counterbore_keeps_its_recess() {
    let recess: Bx = [[20., 40.], [10., 30.], [20., 30.]];
    let stem: Bx = [[28., 32.], [18., 22.], [0., 20.]];
    let b = less(&less(&block(PLATE), recess), stem);
    let goes = [
        (PLATE, PLATE),
        (recess, narrow(recess, 3., 3.)),
        (stem, narrow(stem, 3., 3.)),
    ];
    builds(&b, &goes, 72000. - 1960., 1, 11);
}

/// A recess that closes takes the stem's mouth away. Where the stem closes too, both are gone. Where
/// it stands and the recess closed one way, it is left up to the recess's floor: 2 x 2 x 20 = 80.
/// Closed both ways that is not made yet, and refused.
#[test]
fn a_recess_closes_over_its_stem() {
    let recess: Bx = [[20., 30.], [15., 25.], [20., 30.]];
    let stem: Bx = [[24., 26.], [19., 21.], [0., 20.]];
    let b = less(&less(&block(PLATE), recess), stem);
    let goes = |x: f64, y: f64, by: f64| {
        [
            (PLATE, PLATE),
            (recess, narrow(recess, x, y)),
            (stem, narrow(stem, by, by)),
        ]
    };
    builds(&b, &goes(5.5, 5.5, 1.5), 72000., 1, 6);
    builds(&b, &goes(5.5, 0., 0.), 72000. - 80., 1, 11);
    refused(&b, &goes(5.5, 5.5, 0.));
}

/// A pit that closes round a boss on its floor. The boss up to 36 stands 6 over the plate: 24 mm3. One
/// inside the pit is in the stock that closed over it, and that is refused where the pit closed both ways.
#[test]
fn a_pit_closes_round_a_boss() {
    let pit: Bx = [[20., 30.], [15., 25.], [10., 30.]];
    let dug = less(&block(PLATE), pit);
    let low: Bx = [[24., 26.], [19., 21.], [10., 20.]];
    let high: Bx = [[24., 26.], [19., 21.], [10., 36.]];
    let goes = |boss: Bx, x: f64, y: f64| [(PLATE, PLATE), (pit, narrow(pit, x, y)), (boss, boss)];
    let b = with(&dug, low, BooleanOp::Union);
    builds(&b, &goes(low, 5.5, 0.), 72000., 1, 6);
    refused(&b, &goes(low, 5.5, 5.5));
    let b = with(&dug, high, BooleanOp::Union);
    builds(&b, &goes(high, 5.5, 5.5), 72000. + 24., 1, 11);
    refused(&b, &goes(high, 7., 7.));
}

/// A chamber 20 x 20 x 15 with a neck 6 x 6 x 10 up to the top: 72000 - 6000 - 360. The neck closes one way,
/// and the chamber is a void: 72000 - 6000. Closed both ways the neck is all that joins the chamber to the
/// open, and that is refused. Where the chamber closes with it nothing is left.
#[test]
fn a_neck_closes_and_the_chamber_stays() {
    let chamber: Bx = [[20., 40.], [10., 30.], [5., 20.]];
    let neck: Bx = [[27., 33.], [17., 23.], [20., 30.]];
    let b = less(&less(&block(PLATE), chamber), neck);
    let goes = |x: f64, y: f64, by: f64| {
        [
            (PLATE, PLATE),
            (chamber, narrow(chamber, by, by)),
            (neck, narrow(neck, x, y)),
        ]
    };
    builds(&b, &goes(4., 0., 0.), 72000. - 6000., 1, 12);
    refused(&b, &goes(4., 4., 0.));
    builds(&b, &goes(4., 4., 11.), 72000., 1, 6);
}

/// Two blocks joined by a bar 6 x 6 x 10: 20 x 20 x 20 each. The bar closes one way, and they are two.
#[test]
fn a_bar_closes_and_its_blocks_are_two() {
    let (left, right): (Bx, Bx) = (
        [[0., 20.], [0., 20.], [0., 20.]],
        [[30., 50.], [0., 20.], [0., 20.]],
    );
    let bar: Bx = [[20., 30.], [7., 13.], [7., 13.]];
    let b = with(&block(left), right, BooleanOp::Union);
    let b = with(&b, bar, BooleanOp::Union);
    let goes = |y: f64, z: f64| {
        let to = [bar[0], [7. + y, 13. - y], [7. + z, 13. - z]];
        [(left, left), (right, right), (bar, to)]
    };
    builds(&b, &goes(4., 0.), 16000., 2, 12);
    refused(&b, &goes(4., 4.));
}

/// A bore opens from the wall of a pit that closes. Closed one way, the wall across from it ends at 25.5
/// and is the bore's end there: 34.5 x 2 x 2 = 138 are open. Closed both ways the count would leave the
/// pit's walls, and that is refused.
#[test]
fn a_pit_closes_across_a_bore_in_its_wall() {
    let pit: Bx = [[20., 30.], [15., 25.], [10., 30.]];
    let bore: Bx = [[30., 60.], [19., 21.], [15., 17.]];
    let b = less(&less(&block(PLATE), pit), bore);
    let goes = |y: f64| {
        [
            (PLATE, PLATE),
            (pit, narrow(pit, 5.5, y)),
            (bore, [[24.5, 60.], bore[1], bore[2]]),
        ]
    };
    builds(&b, &goes(0.), 72000. - 138., 1, 11);
    refused(&b, &goes(5.5));
}

/// A top pushed below a void's floor ends where it was asked to: 20 x 20 x 5. The void's own walls did
/// not close it; it went with what was over it.
#[test]
fn a_top_goes_past_a_voids_floor() {
    let tall: Bx = [[0., 20.], [0., 20.], [0., 30.]];
    let void: Bx = [[5., 15.], [5., 15.], [10., 20.]];
    let b = less(&block(tall), void);
    let to: Bx = [[0., 20.], [0., 20.], [0., 5.]];
    builds(&b, &[(tall, to), (void, void)], 2000., 1, 6);
}

/// A hole moved out of its solid takes nothing from the one beside it, whether that stands or moves:
/// 60 x 40 x 30 whole, and 27 x 40 x 30 grown by 0, 1 and -1 along x and y.
#[test]
fn a_hole_moved_out_of_its_solid_cuts_no_neighbour() {
    let next: Bx = [[63., 90.], [0., 40.], [0., 30.]];
    let b = with(&less(&block(PLATE), HOLE), next, BooleanOp::Union);
    for (by, volume) in [(0., 32400.), (1., 29. * 42. * 30.), (-1., 25. * 38. * 30.)] {
        for far in [36., 45.] {
            let goes = [
                (PLATE, PLATE),
                (HOLE, slid(HOLE, far)),
                (next, narrow(next, -by, -by)),
            ];
            builds(&b, &goes, 72000. + volume, 2, 12);
        }
    }
}

/// A part left thinner than the resolution (4e-6 of 1e-5) is gone, named and recorded; one of 1.2e-5 is
/// kept; walls that meet leave nothing to name. Read alike 160 m from the origin, in a turned frame.
#[test]
fn a_part_thinner_than_the_resolution_is_named() {
    let b = less(&block(PLATE), HOLE);
    for (left, faces, named) in [(0., 6, false), (4e-6, 6, true), (1.2e-5, 10, false)] {
        let d = 3. - 0.5 * left;
        let asks = asks(&b, &[(PLATE, PLATE), (HOLE, narrow(HOLE, d, d))]);
        for by in [Vec3::ZERO, Vec3::new(123_456.789, -98_765.432, 54_321.1)] {
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let made = run(proofs, |cx| {
                    offset_faces(&turned(&b, by), &asks, Join::Extend, cx)
                })
                .unwrap();
                assert_eq!(made.body.faces().count(), faces, "{left}");
                let says = made
                    .report
                    .warnings
                    .iter()
                    .any(|w| matches!(w.kind, WarningKind::FeatureRemoved { .. }));
                assert_eq!(says, named, "{left}: {:?}", made.report.warnings);
                // At most 4e-6 x 4e-6 x 30 is left out, far under what the record allows for.
                let bound: f64 = made.body.removed().iter().map(|r| r.bound).sum();
                assert_eq!(bound >= left * left * 30. && bound > 0., named, "{left}");
            }
        }
    }
}

/// `b` with the outline of `tool` on its faces.
fn marked(b: &Brep, tool: Bx) -> Brep {
    run(Proofs::Prove, |cx| {
        imprint(b, &block(tool), Imprint::Edges, cx)
    })
    .unwrap()
    .body
}

/// What splits the hole's walls, and the faces the plate has without the hole: all of them and the plate's
/// own sides in two, the four in three, and one in three with a patch round its corners on both beside it.
const SPLITS: [(Bx, usize, usize); 3] = [
    ([[-10., 70.], [-10., 50.], [15., 50.]], 10, 8),
    ([[20., 40.], [10., 30.], [10., 20.]], 6, 12),
    ([[20., 40.], [20., 30.], [10., 20.]], 6, 8),
];

/// Pieces of a wall on one plane that go equally far are one wall (row PF10050): the hole closes as the
/// one with whole walls does, both ways or one.
#[test]
fn a_hole_with_split_walls_is_gone_as_a_whole_one_is() {
    for (tool, faces, _) in SPLITS {
        let b = marked(&less(&block(PLATE), HOLE), tool);
        for (x, y) in [(4., 4.), (4., 3.5), (12., 4.), (3., 3.), (4., 0.)] {
            let goes = [(PLATE, PLATE), (HOLE, narrow(HOLE, x, y))];
            builds(&b, &goes, 72000., 1, faces);
        }
    }
}

/// Walls in by 1 or 2 leave the hole 4 x 4 or 2 x 2, and every piece of them.
#[test]
fn a_hole_with_split_walls_that_is_not_used_up_stays() {
    for (tool, faces, walls) in SPLITS {
        let b = marked(&less(&block(PLATE), HOLE), tool);
        for d in [1., 2.] {
            let goes = [(PLATE, PLATE), (HOLE, narrow(HOLE, d, d))];
            let left = (6. - 2. * d) * (6. - 2. * d) * 30.;
            builds(&b, &goes, 72000. - left, 1, faces + walls);
        }
    }
}

/// The wall at y 23 stands in all its pieces while the one across from it comes up to it, or past it, and
/// the two beside them close in too: gone, as from a wall in one piece. Short of it the hole stays.
#[test]
fn a_split_wall_that_stands_closes_a_hole_as_a_whole_one_does() {
    for (tool, faces, walls) in SPLITS {
        let b = marked(&less(&block(PLATE), HOLE), tool);
        for (x, y) in [(1., 7.), (4., 7.), (0., 9.), (1., 6.), (4., 2.)] {
            let to = [[27. + x, 33. - x], [17. + y, 23.], HOLE[2]];
            builds(&b, &[(PLATE, PLATE), (HOLE, to)], 72000., 1, faces);
        }
        let to = [[28., 32.], [19., 23.], HOLE[2]];
        builds(
            &b,
            &[(PLATE, PLATE), (HOLE, to)],
            72000. - 480.,
            1,
            faces + walls,
        );
    }
}

/// Pieces that go differently far part, and are no one wall: the middle third in by 2 and the rest by 1
/// leave 4 x 4 x 20 and 2 x 2 x 10.
#[test]
fn pieces_of_a_wall_that_go_differently_far_part() {
    let b = marked(&less(&block(PLATE), HOLE), SPLITS[1].0);
    let middle: Bx = [HOLE[0], HOLE[1], [10., 20.]];
    let goes = [
        (PLATE, PLATE),
        (HOLE, narrow(HOLE, 1., 1.)),
        (middle, narrow(middle, 2., 2.)),
    ];
    builds(&b, &goes, 72000. - 320. - 40., 1, 20);
}

/// A face pushed in past the far side of its arm takes nothing from a block under the arm. The arm goes, the
/// block it is on is 19 x 20 x 9 after its own sides moved by 1, and the one beside is 6 x 10 x 8.
#[test]
fn a_face_takes_nothing_from_a_solid_beside_its_own() {
    let main: Bx = [[0., 20.], [0., 20.], [10., 20.]];
    let arm: Bx = [[20., 30.], [0., 20.], [10., 14.]];
    let under: Bx = [[22., 28.], [5., 15.], [0., 8.]];
    let b = with(&block(main), arm, BooleanOp::Union);
    let b = with(&b, under, BooleanOp::Union);
    // The sides the arm shares with its block stay.
    let both: Bx = [[0., 30.], main[1], main[2]];
    let goes = [
        (both, both),
        (arm, [arm[0], arm[1], [10., 5.]]),
        (main, [[1., 20.], main[1], [10., 19.]]),
        (under, under),
    ];
    builds(&b, &goes, 3420. + 480., 2, 12);
}

/// A through hole 6 x 6 with a corner cut off along `0.6 x + 0.8 y = 3.4` from its middle, two walls in by
/// 2.999998: 4e-6 wide, and gone, whatever the cut that stands does.
#[test]
fn a_cut_corner_keeps_no_closed_hole_open() {
    let (n, along) = (Vec3::new(0.6, 0.8, 0.), Vec3::new(0.8, -0.6, 0.));
    // What lies beyond the cut, 20 wide along it and through the whole height.
    let corner = Vec3::new(30., 20., -5.) + n * 3.4 - along * 10.;
    let frame = Frame::new(corner.to_point(), n, Vec3::Z).unwrap();
    let past = run(Proofs::Prove, |cx| {
        scx_make::block(&frame, [mm(40.), mm(20.), mm(20.)], cx)
    })
    .unwrap()
    .body;
    let tool = run(Proofs::Prove, |cx| {
        boolean(&block(HOLE), &past, BooleanOp::Subtract, cx)
    })
    .unwrap()
    .body;
    let b = run(Proofs::Prove, |cx| {
        boolean(&block(PLATE), &tool, BooleanOp::Subtract, cx)
    })
    .unwrap()
    .body;
    assert_eq!(b.faces().count(), 11);
    let on = |f: &scx_brep::Face<'_>, x: f64| {
        let near = |p: Point3| (p.x - x).abs() < 1e-9;
        f.uses().all(|u| near(u.start().point()))
    };
    let walls: Vec<_> = b
        .faces()
        .filter(|f| on(f, 27.) || on(f, 33.))
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(walls.len(), 2);
    let asks: Vec<_> = walls.iter().map(|&f| (f, mm(2.999998))).collect();
    for b in [b.clone(), turned(&b, Vec3::ZERO)] {
        let made = run(Proofs::Prove, |cx| {
            offset_faces(&b, &asks, Join::Extend, cx)
        })
        .unwrap();
        assert_eq!(made.body.faces().count(), 6);
        assert!((volume(&made.body) - 72000.).abs() < 1e-5);
        let warned =
            |w: &scx_brep::op::Warning| matches!(w.kind, WarningKind::FeatureRemoved { .. });
        assert!(made.report.warnings.iter().any(warned));
    }
}

/// A hole whose planes leave 1.01e-5 between them is open, though its corners are recorded 1e-7 inside
/// them, which leaves 9.9e-6 between the corners' places. With 9e-6 between the planes it is gone.
#[test]
fn an_opening_is_as_wide_as_its_planes_leave_it() {
    let b = less(&block(PLATE), HOLE);
    let mut draft = b.edit();
    let ids: Vec<_> = b
        .vertices()
        .filter(|v| (v.point().x - 30.).abs() < 4. && (v.point().y - 20.).abs() < 4.)
        .map(scx_brep::Vertex::id)
        .collect();
    assert_eq!(ids.len(), 8);
    for id in ids {
        let v = draft.vertex_mut(id).unwrap();
        v.point.x += (30. - v.point.x).signum() * 1e-7;
        v.point.y += (20. - v.point.y).signum() * 1e-7;
    }
    let loose = draft.finish(&Document::default()).unwrap().0;
    for (left, faces) in [(1.01e-5, 10), (9e-6, 6)] {
        let d = 3. - 0.5 * left;
        let asks = asks(&b, &[(PLATE, PLATE), (HOLE, narrow(HOLE, d, d))]);
        for b in [&b, &loose] {
            for b in [b.clone(), turned(b, Vec3::ZERO)] {
                let made = run(Proofs::Prove, |cx| {
                    offset_faces(&b, &asks, Join::Extend, cx)
                })
                .unwrap();
                assert_eq!(made.body.faces().count(), faces, "{left}");
            }
        }
    }
}

/// A shelf raised past the next one: the wall between them turns round between two faces that look the
/// same way, and stands facing the other way. Nothing closed: 20 x 20 x 15 + 20 x 20 x 10. As it stands
/// and turned.
#[test]
fn a_shelf_raised_past_the_next_one_stands() {
    let low: Bx = [[0., 20.], [0., 20.], [0., 5.]];
    let high: Bx = [[20., 40.], [0., 20.], [0., 10.]];
    let b = with(&block(low), high, BooleanOp::Union);
    let to: Bx = [low[0], low[1], [0., 15.]];
    // The sides the two share stay.
    let both: Bx = [[0., 40.], [0., 20.], [0., 10.]];
    let goes = [(both, both), (high, high), (low, to)];
    builds(&b, &goes, 6000. + 4000., 1, 8);
}
