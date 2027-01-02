// Written for solidcorex. Apache-2.0.
//! Shells of blocks whose tunnel or pit closes by the wall (row PF11527). Walled out, a square
//! tunnel narrower than twice the wall is filled; its walls pass each other both ways across, and
//! once came back as a tunnel turned inside out, clean and unsaid, wherever a face of the body was
//! open. The volumes are those of the boxes, by hand.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, NotHonoured, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document, Entity, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, OffsetError, shell};

/// A box, low and high along each axis.
type Bx = [[f64; 2]; 3];

const CUBE: Bx = [[0., 12.], [0., 12.], [0., 12.]];

fn run<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn block(b: Bx) -> Brep {
    let at = Frame::new(Point3::new(b[0][0], b[1][0], b[2][0]), Vec3::Z, Vec3::X).unwrap();
    let size = b.map(|s| Length::from_mm(s[1] - s[0]));
    run(Proofs::Prove, |cx| scx_make::block(&at, size, cx))
        .unwrap()
        .body
}

fn with(b: &Brep, tool: Bx, op: BooleanOp) -> Brep {
    run(Proofs::Prove, |cx| boolean(b, &block(tool), op, cx))
        .unwrap()
        .body
}

fn turned(b: &Brep) -> Brep {
    let doc = Document::default();
    let turn = Affine::rotation(Point3::new(3., -7., 11.), Vec3::new(1., 2., 3.), 0.7).unwrap();
    let mut draft = b.edit();
    draft.transform(&turn, &doc).unwrap();
    draft.finish(&doc).unwrap().0
}

/// The faces of `b` all of whose corners have coordinate `k` at `at`.
fn on(b: &Brep, k: usize, at: f64) -> Vec<FaceId> {
    let lies = |p: Point3| ([p.x, p.y, p.z][k] - at).abs() < 1e-9;
    let faces = b
        .faces()
        .filter(|f| f.uses().all(|u| lies(u.start().point())));
    let found: Vec<FaceId> = faces.map(scx_brep::Face::id).collect();
    assert!(!found.is_empty());
    found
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

/// `b` with `open` open and the wall `t`, as it stands and turned, under both proof modes.
fn each(b: &Brep, open: &[FaceId], t: f64, mut f: impl FnMut(Result<Brep, OffsetError>)) {
    for b in [b.clone(), turned(b)] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            run(proofs, |cx| {
                let made = shell(&b, open, Length::from_mm(t), Join::Extend, cx);
                if let Ok(made) = &made {
                    let check = scx_check::check(&made.body, cx, scx_check::Scope::Full).unwrap();
                    assert!(check.is_clean(), "{open:?} {t}: {check:?}");
                }
                f(made.map(|m| m.body));
            });
        }
    }
}

fn builds(b: &Brep, open: &[FaceId], t: f64, want: f64) {
    each(b, open, t, |made| {
        let got = volume(&made.unwrap());
        assert!((got - want).abs() < 1e-6, "{open:?} {t}: {got} for {want}");
    });
}

/// A tunnel 4 x 4 along x through a cube of 12, with a side, a mouth, two sides, or the four round
/// it open. At 1.5 it is 1 x 1 inside the wall, from 2 on there is none.
#[test]
fn a_tunnel_the_wall_fills_is_gone_whatever_is_open() {
    let b = with(
        &block(CUBE),
        [[0., 12.], [4., 8.], [4., 8.]],
        BooleanOp::Subtract,
    );
    for (open, less) in [
        (vec![(1, 12.)], [0., 1., 0.]),
        (vec![(0, 12.)], [1., 0., 0.]),
        (vec![(1, 12.), (2, 0.)], [0., 1., 1.]),
        (vec![(0, 0.), (0, 12.)], [2., 0., 0.]),
        (vec![(1, 0.), (1, 12.), (2, 0.), (2, 12.)], [0., 2., 2.]),
    ] {
        let faces: Vec<FaceId> = open.iter().flat_map(|&(k, at)| on(&b, k, at)).collect();
        for t in [1.5, 2., 2.5, 3., 5.] {
            let long = less.map(|n: f64| 12. + (2. - n) * t);
            let left = f64::max(4. - 2. * t, 0.);
            let outer = long[0] * (long[1] * long[2] - left * left);
            builds(&b, &faces, t, outer - 12. * (144. - 16.));
        }
    }
}

/// A pit 4 x 4 x 6 is filled too. With its floor open the wall round it closes the opening, and the
/// shell says so of that face, as of any opening the other walls close; the top open besides, that one stays.
/// By a wall of 1 the opening is left 2 x 2.
#[test]
fn a_pit_the_wall_fills_is_gone_and_an_opening_in_it_is_said_to_be() {
    let b = with(
        &block(CUBE),
        [[4., 8.], [4., 8.], [6., 12.]],
        BooleanOp::Subtract,
    );
    let body = 1728. - 96.;
    builds(&b, &on(&b, 1, 12.), 3., 18. * 15. * 18. - body);
    let floor = on(&b, 2, 6.);
    builds(&b, &floor, 1., 14. * 14. * 14. - 4. * 7. - body);
    builds(&b, &floor, 3., 18. * 18. * 18. - body);
    let both = [floor.clone(), on(&b, 1, 12.)].concat();
    builds(&b, &both, 3., 18. * 15. * 18. - body);
    for open in [&floor, &both] {
        run(Proofs::Prove, |cx| {
            let made = shell(&b, open, Length::from_mm(3.), Join::Extend, cx).unwrap();
            let sealed = WarningKind::PickNotHonoured {
                why: NotHonoured::ShellSealed,
            };
            let said = made.report.warnings.iter().filter(|w| w.kind == sealed);
            let said: Vec<Entity> = said.map(|w| w.entity).collect();
            assert_eq!(said, [Entity::Face(floor[0])]);
        });
    }
}

/// Three blocks joined, a stub 4 x 4 on their far side, shelled inwards by 3 with the face `y = 12`
/// open. The stub holds no cavity, being thinner than two walls: 1728 less 108 under the top and 72
/// at the opening's foot. With a wall of 1 the stub has its own.
#[test]
fn a_stub_thinner_than_two_walls_holds_no_cavity() {
    let mut b = block([[4., 12.], [0., 12.], [4., 16.]]);
    for more in [
        [[12., 16.], [0., 16.], [8., 16.]],
        [[0., 16.], [4., 8.], [8., 12.]],
    ] {
        b = with(&b, more, BooleanOp::Union);
    }
    let open = on(&b, 1, 12.);
    builds(&b, &open, -3., 1728. - 108. - 72.);
}

/// The tunnel 4 x 4 through the cube stays where more than the resolution is left between its walls. With
/// less left it is gone; so it is with exactly that, as no body holds an edge that short.
#[test]
fn a_tunnel_stays_where_more_than_the_resolution_is_left() {
    let b = with(
        &block(CUBE),
        [[0., 12.], [4., 8.], [4., 8.]],
        BooleanOp::Subtract,
    );
    let open = on(&b, 1, 12.);
    for (t, faces) in [(1.999_994, 19), (1.999_995, 15), (1.999_996, 15), (2., 15)] {
        each(&b, &open, t, |made| {
            assert_eq!(made.unwrap().faces().count(), faces, "{t}");
        });
    }
}

/// Tunnels that are no convex hole: one that is 4 x 4 for half its way and 8 x 8 from there on, and two
/// that cross. Of the wide half 2 x 2 is left, behind the wall on its floor.
#[test]
fn a_tunnel_that_closes_in_part_and_two_that_cross() {
    let cube = block([[0., 16.]; 3]);
    let narrow = with(
        &cube,
        [[0., 16.], [6., 10.], [6., 10.]],
        BooleanOp::Subtract,
    );
    let stepped = with(
        &narrow,
        [[8., 16.], [4., 12.], [4., 12.]],
        BooleanOp::Subtract,
    );
    let solid = 4096. - 128. - 512.;
    let outer = 22. * 19. * 22.;
    builds(&stepped, &on(&stepped, 1, 16.), 3., outer - 4. * 8. - solid);
    let crossed = with(
        &narrow,
        [[6., 10.], [0., 16.], [6., 10.]],
        BooleanOp::Subtract,
    );
    let solid = 4096. - 2. * 256. + 64.;
    builds(&crossed, &on(&crossed, 2, 16.), 3., outer - solid);
}

/// Two tunnels of unlike widths, and one that runs slanted: the closed ones are gone, and the wider
/// keeps what the wall leaves of it.
#[test]
fn two_tunnels_and_a_slanted_one() {
    let b = block([[0., 12.], [0., 24.], [0., 12.]]);
    let b = with(&b, [[0., 12.], [4., 8.], [4., 8.]], BooleanOp::Subtract);
    let b = with(&b, [[0., 12.], [12., 20.], [2., 10.]], BooleanOp::Subtract);
    let solid = 12. * (24. * 12. - 16. - 64.);
    builds(&b, &on(&b, 2, 12.), 3., 18. * (30. * 15. - 2. * 2.) - solid);
    // 4 x 4 across, along (3, 1, 0) through the middle of a cube of 16
    let along = Vec3::new(3., 1., 0.).normalized().unwrap().as_vec();
    let side = Vec3::Z.cross(along);
    let corner = Point3::new(8., 8., 8.) - along * 30. - (side + Vec3::Z) * 2.;
    let at = Frame::new(corner, along, side).unwrap();
    let size = [4., 4., 60.].map(Length::from_mm);
    let tool = run(Proofs::Prove, |cx| scx_make::block(&at, size, cx))
        .unwrap()
        .body;
    let cube = block([[0., 16.]; 3]);
    let b = run(Proofs::Prove, |cx| {
        boolean(&cube, &tool, BooleanOp::Subtract, cx)
    })
    .unwrap()
    .body;
    let solid = 4096. - 16. * 16. * f64::sqrt(10.) / 3.;
    builds(&b, &on(&b, 1, 16.), 3., 22. * 19. * 22. - solid);
}

/// Blocks 30 x 24 x 20 with slots across each other, closed, wall 1.5: a corner of a deeper slot stands in a
/// shallower one, near its side, and comes out past that side as the walls grow. There the shallower
/// slot's floor is the cavity's roof. Such a face, turned over with nothing closed, was once refused
/// as the trace of a hole that had. The volumes are those of the slots' sections grown by the wall, each floor
/// lowered by it. A slot is its middle, length, width, angle in degrees and floor.
#[test]
fn a_slot_s_corner_past_the_side_of_a_shallower_one_is_shelled() {
    let cases: [(&[[f64; 6]], f64); 2] = [
        (
            &[
                [16., 16., 10., 4., 105., -3.],
                [21., 11., 8., 4., 120., -3.],
                [12., 14., 18., 3., 0., 14.],
            ],
            6027.723852,
        ),
        (
            &[
                [18., 10., 8., 4., 15., 12.],
                [22., 9., 10., 6., 45., -3.],
                [21., 16., 12., 6., 120., 14.],
                [20., 13., 12., 3., -20., 12.],
            ],
            5773.778073,
        ),
    ];
    for (slots, want) in cases {
        let mut b = block([[0., 30.], [0., 24.], [0., 20.]]);
        for &[x, y, long, wide, angle, floor] in slots {
            let (sin, cos) = scx_num::fmath::sincosd(angle);
            let (along, across) = (Vec3::new(cos, sin, 0.), Vec3::new(-sin, cos, 0.));
            let from = Point3::new(x, y, floor) - along * (0.5 * long) - across * (0.5 * wide);
            let at = Frame::new(from, Vec3::Z, along).unwrap();
            let size = [long, wide, 29. - floor].map(Length::from_mm);
            b = run(Proofs::Prove, |cx| {
                let tool = scx_make::block(&at, size, cx).unwrap().body;
                boolean(&b, &tool, BooleanOp::Subtract, cx).unwrap().body
            });
        }
        each(&b, &[], -1.5, |made| {
            let got = volume(&made.unwrap());
            assert!((got - want).abs() < 2e-6, "{got} for {want}");
        });
    }
}

/// A ledge of a block asked open, and two pockets that run into one another at an angle beside it. The filling of
/// the pockets grows with its cap standing, in stages; one of its corners runs along a slope that cuts a rim, and
/// an edge elsewhere has turned round, which takes nothing from it (once refused for that). With the ledge 2 under
/// the block's top, a wall of 2.5 passes the opening there, and is whole all the same (row `PF14065`); one of 1.9 does not.
#[test]
fn a_filling_whose_corner_runs_along_a_slope_is_grown_in_stages() {
    let pocket = |b: &Brep, [x, y, long, wide, turn, floor]: [f64; 6]| {
        let (sin, cos) = scx_num::fmath::sincosd(turn);
        let (l, w) = (0.5 * long, 0.5 * wide);
        let at = Point3::new(x - cos * l + sin * w, y - sin * l - cos * w, floor);
        let at = Frame::new(at, Vec3::Z, Vec3::new(cos, sin, 0.)).unwrap();
        let size = [long, wide, 29. - floor].map(Length::from_mm);
        run(Proofs::Prove, |cx| {
            let tool = scx_make::block(&at, size, cx).unwrap().body;
            boolean(b, &tool, BooleanOp::Subtract, cx).unwrap().body
        })
    };
    let b = with(
        &block([[0., 30.], [0., 24.], [0., 20.]]),
        [[20., 50.], [-18., 42.], [18., 29.]],
        BooleanOp::Subtract,
    );
    let b = pocket(&b, [17., 14., 10., 2., 45., 12.]);
    let b = pocket(&b, [22., 13., 8., 3., 105., 8.]);
    each(&b, &on(&b, 2, 18.), -2.5, |made| {
        // as with the roof 2 thick beside the opening, 8128.653945, and the half more over what the grown pockets leave
        // of the strip 2.5 by 19 behind the step, 17.679962 by the areas of the outlines
        let got = volume(&made.unwrap());
        assert!((got - 8_137.493_926).abs() < 1e-5, "{got}");
    });
    each(&b, &on(&b, 2, 18.), -1.9, |made| {
        let made = made.unwrap();
        // the block less the pockets grown by the wall, layer by layer, from the areas of their outlines
        let got = volume(&made);
        assert!((got - 6_361.897_161_526).abs() < 1e-5, "{got}");
    });
}
