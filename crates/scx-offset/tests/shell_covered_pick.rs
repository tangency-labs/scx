// Written for solidcorex. Apache-2.0.
//! A face asked open that the walls beside it cover completely (row PF11994). It can't be opened: the shell is the one
//! without that pick, the full wall behind the face too, and says which face stayed closed. A face that opens at
//! all is open.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings, Warning, WarningKind};
use scx_brep::{Brep, Document, Entity, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::error::ErrorKind;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, shell};

/// A box, low and high along each axis.
type Bx = [[f64; 2]; 3];

fn run<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The union of cylinders round lines through the origin, each given by its direction, radius and ends, and of blocks.
fn joined(bars: &[(Vec3, f64, [f64; 2])], blocks: &[Bx]) -> Brep {
    run(Proofs::Prove, |cx| {
        let mut parts = Vec::new();
        for &(way, r, [lo, hi]) in bars {
            let side = if way == Vec3::X { Vec3::Y } else { Vec3::X };
            let at = Frame::new(Point3::ORIGIN + way * lo, way, side.cross(way)).unwrap();
            let [r, long] = [r, hi - lo].map(Length::from_mm);
            parts.push(scx_make::cylinder(&at, r, long, cx).unwrap().body);
        }
        for b in blocks {
            let at = Frame::new(Point3::new(b[0][0], b[1][0], b[2][0]), Vec3::Z, Vec3::X).unwrap();
            let size = b.map(|s| Length::from_mm(s[1] - s[0]));
            parts.push(scx_make::block(&at, size, cx).unwrap().body);
        }
        let whole = parts
            .into_iter()
            .reduce(|a, b| boolean(&a, &b, BooleanOp::Union, cx).unwrap().body);
        whole.unwrap()
    })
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
    let acc = scx_mass::RelAccuracy::new(1e-10).unwrap();
    let budget = &mut Budget::unlimited();
    let v = scx_mass::volume(b, acc, &mut Scratch::new(), budget, &Stop::new());
    v.unwrap().value
}

/// `b` walled `t` inward with `open` asked open, of which exactly `covered` stay closed: the very body of the
/// shell without them, of volume `want`, as it stands and turned, under both proof modes, the picks in either order.
fn covers(b: &Brep, open: &[FaceId], covered: &[FaceId], t: f64, want: f64) {
    let rest: Vec<FaceId> = (open.iter().copied())
        .filter(|f| !covered.contains(f))
        .collect();
    let back: Vec<FaceId> = open.iter().rev().copied().collect();
    let mut named: Vec<Entity> = covered.iter().map(|&f| Entity::Face(f)).collect();
    named.sort();
    for b in [b.clone(), turned(b)] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let walled = |open: &[FaceId]| {
                run(proofs, |cx| {
                    let made = shell(&b, open, Length::from_mm(-t), Join::Extend, cx).unwrap();
                    let check = scx_check::check(&made.body, cx, scx_check::Scope::Full).unwrap();
                    assert!(check.is_clean(), "{open:?} {t}: {check:?}");
                    made
                })
            };
            let unpicked = walled(&rest);
            for open in [open, &back] {
                let made = walled(open);
                let same = format!("{:?}", made.body) == format!("{:?}", unpicked.body);
                assert!(same, "{open:?} {t}: not the shell without {covered:?}");
                let got = volume(&made.body);
                assert!((got - want).abs() < 1e-6, "{open:?} {t}: {got} for {want}");
                // sealed by the walls beside it, or not opened where another face's wall may stand behind it
                let said = (made.report.warnings.iter())
                    .filter(|w| matches!(w.kind, WarningKind::PickNotHonoured { .. }));
                let mut said: Vec<Entity> = said.map(|w| w.entity).collect();
                said.sort();
                assert_eq!(said, named, "{t}");
            }
        }
    }
}

/// A step `w` deep beside a block 8 higher, its top asked open at a wall of 2. The step's outer wall leaves `w - 2` of it
/// to open. Up to the resolution, 1e-5, nothing is left: covered, 2 of stock over the cavity under it. At 2e-5 it opens, and
/// the cavity goes up to its plane. By hand.
#[test]
fn a_step_is_covered_up_to_the_resolution_and_open_from_there() {
    for (w, shut) in [
        (1.5, true),
        (2., true),
        (2. + 5e-6, true),
        (2. + 2e-5, false),
        (3., false),
    ] {
        let b = joined(
            &[],
            &[
                [[0., 30.], [0., 20.], [0., 20.]],
                [[30., 30. + w], [0., 20.], [0., 12.]],
            ],
        );
        let step = on(&b, 2, 12.);
        let side = on(&b, 0, 0.);
        let high = if shut { 8. } else { 10. };
        let left = 30. * 400. + w * 240. - 26. * 256. - w * 16. * high;
        let covered: &[FaceId] = if shut { &step } else { &[] };
        covers(&b, &step, covered, 2., left);
        // and with the block's far side open, which stays so
        let both = [step.clone(), side].concat();
        covers(&b, &both, covered, 2., left - 2. * 256.);
    }
}

/// Two steps, one as deep as the wall and one deeper: the first is covered, the second opens. Where neither is deeper
/// the shell is a closed hollow, and names both.
#[test]
fn of_two_steps_only_the_covered_one_stays_closed() {
    let (body, cavity) = (30. * 400. + 2. * 240., 26. * 256. + 2. * 128.);
    let steps = |deep: f64| {
        let b = joined(
            &[],
            &[
                [[0., 30.], [0., 20.], [0., 20.]],
                [[30., 32.], [0., 20.], [0., 12.]],
                [[-deep, 0.], [0., 20.], [0., 12.]],
            ],
        );
        let tops = on(&b, 2, 12.);
        assert_eq!(tops.len(), 2);
        let near: Vec<FaceId> = (tops.iter().copied())
            .filter(|&f| b.face(f).unwrap().bounding_box().unwrap().min().x > 29.)
            .collect();
        (b, tops, near)
    };
    let (b, tops, near) = steps(5.);
    covers(&b, &tops, &near, 2., body + 5. * 240. - cavity - 5. * 160.);
    let (b, tops, _) = steps(1.);
    covers(&b, &tops, &tops, 2., body + 240. - cavity - 128.);
    let made = run(Proofs::Prove, |cx| {
        shell(&b, &tops, Length::from_mm(-2.), Join::Extend, cx)
    });
    // the outside, the stock and the hollow
    assert_eq!(made.unwrap().body.regions().len(), 3);
}

/// A bar of radius 6 along x through one side of a block, wall 1.5, open where the block ends beside the bar, and at the
/// bar's ends too or not. The bar's wall covers the first. The volumes are integrals over slices of the bar and
/// the block, each moved in.
#[test]
fn a_flat_beside_a_bar_that_its_wall_covers_keeps_a_whole_wall() {
    let b = joined(
        &[(Vec3::X, 6., [0., 14.])],
        &[[[-3., 7.], [-3., 1.], [-3., 7.]]],
    );
    let [near, step, far] = [0., 7., 14.].map(|x| on(&b, 0, x));
    covers(
        &b,
        &[&near[..], &step, &far].concat(),
        &step,
        1.5,
        829.7094678,
    );
    covers(&b, &step, &step, 1.5, 1011.7450203);
}

/// A block 5 high on a wider one, the ledge 4 wide beside it asked open at a wall of 5: 3900 by hand. The cavity went up to the
/// ledge's plane, 4 from its edge (3780).
#[test]
fn a_ledge_under_a_wall_wider_than_it_keeps_that_wall() {
    let ledge = [[0., 16.], [0., 16.], [0., 12.]];
    let b = joined(&[], &[ledge, [[0., 16.], [0., 12.], [12., 17.]]]);
    let top = on(&b, 2, 12.);
    covers(&b, &top, &top, 5., 3900.);
}

/// How a ledge is split decides nothing. 8 wide, it opens next to the higher block, and the piece past that, under the outer
/// wall, is the rim of that opening, no covered face of its own: the volume of the ledge in one piece. 4 wide, both its halves are
/// covered.
#[test]
fn a_piece_of_a_ledge_that_opens_is_not_covered() {
    let step = |y: f64, at: [f64; 3], across: Vec3| {
        let low = [[0., 16.], [0., y], [0., 12.]];
        let b = joined(&[], &[low, [[0., 16.], [0., 12.], [12., 17.]]]);
        let b = crate::past_an_end::split(&b, ([8., 12.5, 12.], Vec3::Z), (at, across));
        let tops = on(&b, 2, 12.);
        assert_eq!(tops.len(), 2);
        (b, tops)
    };
    let (b, tops) = step(20., [8., 15.5, 12.], Vec3::Y);
    for open in [[tops[0], tops[1]], [tops[1], tops[0]]] {
        let made = run(Proofs::Prove, |cx| {
            shell(&b, &open, Length::from_mm(-5.), Join::Extend, cx).unwrap()
        });
        let got = volume(&made.body);
        assert!((got - 4380.).abs() < 1e-6, "{got}");
    }
    let (b, tops) = step(16., [8., 14., 12.], Vec3::X);
    covers(&b, &tops, &tops, 5., 3900.);
}

/// The rule of a dome cut off flat (`capsule_wall.rs`), whose picked rest runs on smoothly from the closed wall that covers it, is no
/// way round this one. A ledge smooth with a small closed round on its outer edge, and the picked half of a ledge whose other half is
/// closed, are flat: they get their whole wall.
#[test]
fn a_covered_ledge_smooth_with_a_closed_face_keeps_a_whole_wall() {
    let low = [[0., 16.], [0., 16.], [0., 12.]];
    let b = joined(&[], &[low, [[0., 16.], [0., 12.], [12., 17.]]]);
    let halved =
        crate::past_an_end::split(&b, ([8., 12.5, 12.], Vec3::Z), ([8., 14., 12.], Vec3::X));
    let half = on(&halved, 2, 12.)[0];
    covers(&halved, &[half], &[half], 5., 3900.);
    let edge = (b.edges())
        .find(|e| {
            let ends = [e.start().point(), e.end().point()];
            ends.iter()
                .all(|p| (p.y - 16.).abs() < 1e-9 && (p.z - 12.).abs() < 1e-9)
        })
        .unwrap()
        .id();
    let round = scx_blend::BlendAsk {
        edges: vec![edge],
        size: scx_blend::Size::Radius(Length::from_mm(1.)),
        section: scx_surface::blend::Section::Circle,
    };
    let b = run(Proofs::Prove, |cx| {
        scx_blend::blend(&b, &[round], cx).unwrap().done.body
    });
    let ledge = on(&b, 2, 12.);
    // the round takes a square of 1 less a quarter disc off, 16 long, and has gone under a wall of 5
    let off = 16. * (1. - core::f64::consts::FRAC_PI_4);
    covers(&b, &ledge, &ledge, 5., 3900. - off);
}

/// A rod of radius 5 along z with a ball end round (0, 0, 10), cut off flat at 13.1, and its flat and what is left of the ball.
fn cut_ball_end() -> (Brep, Vec<FaceId>) {
    let ball = run(Proofs::Prove, |cx| {
        let at = Frame::new(Point3::new(0., 0., 10.), Vec3::Z, Vec3::X).unwrap();
        scx_make::sphere(&at, Length::from_mm(5.), cx).unwrap().body
    });
    let rod = joined(&[(Vec3::Z, 5., [0., 10.])], &[]);
    let above = joined(&[], &[[[-9., 9.], [-9., 9.], [13.1, 20.]]]);
    let b = run(Proofs::Prove, |cx| {
        let whole = boolean(&rod, &ball, BooleanOp::Union, cx).unwrap().body;
        boolean(&whole, &above, BooleanOp::Subtract, cx)
            .unwrap()
            .body
    });
    let high = |f: &scx_brep::Face<'_>| f.bounding_box().unwrap().max().z > 13.;
    let open: Vec<FaceId> = (b.faces().filter(high)).map(scx_brep::Face::id).collect();
    (b, open)
}

/// A rod of radius 5 with a ball end cut off flat at 3.1 over the ball's middle, the flat and what is left of the ball asked open
/// at a wall of 2. The rod's wall runs up to the outside (`capsule_wall.rs`; Brett, D126, D202), so the ring stays closed, and it is said how thick the wall
/// behind it is at least. By hand: from the ring's rim to the cavity's, level with it at the flat.
#[test]
fn the_ring_of_a_cut_ball_end_says_how_thick_its_wall_is_at_least() {
    let (b, open) = cut_ball_end();
    let made = run(Proofs::Prove, |cx| {
        shell(&b, &open, Length::from_mm(-2.), Join::Extend, cx).unwrap()
    });
    let told: Vec<_> = (made.report.warnings.iter())
        .filter_map(|w| match w.kind {
            WarningKind::ThinBehindPick { at_least, .. } => {
                Some((w.entity, at_least.unwrap().mm()))
            }
            _ => None,
        })
        .collect();
    let want = (25_f64 - 3.1 * 3.1).sqrt() - 3.;
    assert!(!told.is_empty(), "{:?}", made.report.warnings);
    for (ring, least) in told {
        let Entity::Face(ring) = ring else {
            panic!("{ring:?}")
        };
        assert!(matches!(
            b.face(ring).unwrap().surface(),
            scx_surface::Surface::Sphere(_)
        ));
        assert!(
            least <= want + 1e-9 && least > want - 1e-5,
            "{least} for {want}"
        );
    }
}

/// `b` walled 2 inward with `open` open, on just the work it takes and on less: the very shell within its grant, or the budget is spent, and
/// never a shell that tells more than it was given, also where a bound was reached by then. The same for a caller with
/// a balance of its own, which has it all taken from there.
pub(crate) fn only_paid_in_full(b: &Brep, open: &[FaceId]) {
    let doc = Document::default();
    let walled = |cx: &mut Cx<'_>| shell(b, open, Length::from_mm(-2.), Join::Extend, cx);
    let alone = |limit: u64| {
        let mut p = PlainCx::with_budget(limit);
        let made = walled(&mut p.cx(&doc));
        (made, p.cx(&doc).scratch.overruns())
    };
    let metered = |limit: u64| {
        let (mut p, mut budget) = (PlainCx::new(), Budget::new(limit));
        let made = p.cx(&doc).metered(&mut budget, walled);
        (made, p.cx(&doc).scratch.overruns(), budget.used())
    };
    let full = alone(u64::MAX).0.unwrap();
    let whole = full.report.work;
    let (made, overruns) = alone(whole);
    let made = made.unwrap();
    assert_eq!((made.report.work, overruns), (whole, 0));
    assert_eq!(made.report.warnings, full.report.warnings);
    let (made, overruns, used) = metered(whole);
    assert_eq!(made.unwrap().report.warnings, full.report.warnings);
    assert_eq!((overruns, used), (0, whole));
    let less = [1, 2, 10, 74, 250].into_iter();
    let less = less.chain((1..=8).map(|k| whole * k / 8));
    for less in less.filter(|&l| l <= whole) {
        let limit = whole - less;
        for made in [alone(limit).0, metered(limit).0] {
            let Err(e) = made else {
                panic!("{limit} of {whole}: {:?}", made.map(|d| d.report));
            };
            assert_eq!(e.kind(), ErrorKind::Exhausted, "{limit} of {whole}: {e:?}");
        }
    }
}

/// The work a shell of `b` tells, all of it charged and none of it left as in no report.
pub(crate) fn told_whole(b: &Brep, open: &[FaceId]) -> u64 {
    told_by(b, open, -2.)
}

/// [`told_whole`] of a wall `t`.
pub(crate) fn told_by(b: &Brep, open: &[FaceId], t: f64) -> u64 {
    let doc = Document::default();
    let mut p = PlainCx::new();
    let done = shell(b, open, Length::from_mm(t), Join::Extend, &mut p.cx(&doc)).unwrap();
    let scratch = p.cx(&doc).scratch;
    let work = done.report.work;
    assert_eq!((scratch.charged(), scratch.unreported()), (work, 0));
    work
}

/// A step whose shell is refused first and then made without the step's pick: the refused one's work is told with the other's and
/// paid for once, so the last look has what is left and no more. With the block's far side open too, and beside
/// them a step 2.25 wide, which opens at once (review 1411C).
#[test]
fn a_shell_refused_for_a_covered_pick_is_paid_for_with_the_one_made_after_it() {
    let part = |w: f64| {
        let block = [[0., 30.], [0., 20.], [0., 20.]];
        let b = joined(&[], &[block, [[30., 30. + w], [0., 20.], [0., 12.]]]);
        let step = on(&b, 2, 12.);
        let both = [step.clone(), on(&b, 0, 0.)].concat();
        (b, step, both)
    };
    let told = [1.25, 2.25].map(|w| {
        let (b, step, both) = part(w);
        // the grant of all of it and one unit less, alone and for a caller with a balance of its own
        only_paid_in_full(&b, &step);
        only_paid_in_full(&b, &both);
        (w, told_whole(&b, &step), told_whole(&b, &both))
    });
    // 17 units of each are for reading the two loops of a face that is opened and its edges' fins: none for a covered pick.
    // 24 for each look at whether its rim can be written: its two loops of four, and each edge of one against each of the other.
    // A unit for each face that is asked goes to the look for a round's radius law: 7 and 6 in the
    // refused shell of the first with 8 and 7 in the one made after it, 7 and 6 in the second's.
    // A unit for each of the 8 faces goes to the look for a round at a hole's rim, in each shell: twice in the
    // first, once in the second (row PF12382).
    // 30 are for its 18 edges and 12 corners, each looked at once for a split. 36 go to each gate asked, for
    // the corners of the faces: whether an edge runs back there. Two in the refused shell of the first, one in
    // the second's.
    // The look for a hole across a round bar takes a unit for each place of a face, 13 in all, and so does the one
    // for bores that meet.
    // 8 are a unit for each face of a cavity, looked at for a round between two bars (issue #4755): in the
    // refused shell of the first and in the one made after it, once in the second's.
    assert_eq!(told, [(1.25, 1730, 2336), (2.25, 1327, 1594)]);
}

/// Shells made by a route taken after the faces' offset was refused: the refused work is paid for with them. A pin that the wall
/// fills, on a block; and an L whose step asked open is reached past by the cavity, which the Boolean makes after the direct writer.
#[test]
fn a_shell_made_after_a_refused_way_is_paid_for_with_it() {
    let block = [[-10., 10.], [-10., 10.], [-12., 5.]];
    let pin = joined(&[(Vec3::Z, 1.5, [0., 15.])], &[block]);
    let ell = joined(
        &[],
        &[
            [[0., 30.], [0., 20.], [0., 20.]],
            [[30., 45.], [0., 20.], [0., 12.]],
        ],
    );
    let step = on(&ell, 2, 12.);
    for (b, open) in [(&pin, &[][..]), (&pin, &on(&pin, 2, -12.)), (&ell, &step)] {
        told_whole(b, open);
        only_paid_in_full(b, open);
    }
}

/// The ring of a cut ball end.
#[test]
fn a_ring_s_thin_wall_is_said_only_where_the_look_is_paid_in_full() {
    let (b, open) = cut_ball_end();
    only_paid_in_full(&b, &open);
}

/// Where the shell with a whole wall behind a covered pick can't be built, the thin one is given only with a wall proved there. A
/// rod of radius 6 from x = -1 has a block from -2 to 3 around the lower part of that end, up to z = 2. A wall of 4 leaves a bore of radius 2,
/// and with the rod's end asked open it runs up to that end's plane: it touches what is out in the open of the end, at (-1, 0, 2). That is
/// refused, though other picks open.
#[test]
fn a_covered_pick_that_the_cavity_touches_is_refused() {
    let b = joined(
        &[(Vec3::X, 6., [-1., 14.])],
        &[[[-2., 3.], [-5., 4.], [-8., 2.]]],
    );
    let open: Vec<FaceId> = [-2., -1., 3., 14.]
        .into_iter()
        .flat_map(|x| on(&b, 0, x))
        .collect();
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let made = run(proofs, |cx| {
            shell(&b, &open, Length::from_mm(-4.), Join::Extend, cx)
        });
        assert!(made.is_err(), "{:?}", made.map(|d| d.report.warnings));
    }
}

/// A block x 2 to 9 with a rod of radius 4 through it, all ends asked open at a wall of 1. The rod parts the block's side at x = 2 into a large face, which
/// opens, and a small one in the corner, which does not. The two meet at a point, and what the opening leaves of the
/// large one is no wall behind the small one: the shell is given, or a whole wall is behind it.
#[test]
fn the_rim_of_an_opening_that_meets_a_covered_pick_is_no_wall_behind_it() {
    let b = joined(
        &[(Vec3::X, 4., [0., 11.])],
        &[[[2., 9.], [-4., 5.], [-7., 1.]]],
    );
    let mut open: Vec<FaceId> = [2., 9., 11.]
        .into_iter()
        .flat_map(|x| on(&b, 0, x))
        .collect();
    open.extend(on(&b, 1, 5.));
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let made = run(proofs, |cx| {
            shell(&b, &open, Length::from_mm(-1.), Join::Extend, cx).unwrap()
        });
        let got = volume(&made.body);
        assert!((got - 305.7968762).abs() < 1e-5, "{got}");
    }
}

/// A bar of radius 5 along y through a block, one side of the block and its underside asked open at a wall of 3. The opening in the block's side
/// ends at x = -5, where the bar is widest: its edge touches the bar's circle there, and no wall is behind the rim it leaves. The wall behind the
/// part of the side in the corner, which stays closed, is 2 by hand: from its edge at (4, 1, -3) to the edge of the opening below, at x = 2. The
/// body meets itself in the point of the touch, as the report says.
#[test]
fn a_rim_that_touches_the_circle_beside_it_is_no_wall() {
    let block = joined(&[], &[[[-8., 5.], [1., 11.], [-3., 7.]]]);
    // the seams of both bars at their underside
    let b = run(Proofs::Prove, |cx| {
        let [up, down] = [(Vec3::Y, 10.), (-Vec3::Y, 2.)].map(|(way, long)| {
            let at = Frame::new(Point3::ORIGIN, way, -Vec3::Z).unwrap();
            let [r, long] = [5., long].map(Length::from_mm);
            scx_make::cylinder(&at, r, long, cx).unwrap().body
        });
        let bar = boolean(&up, &down, BooleanOp::Union, cx).unwrap().body;
        boolean(&bar, &block, BooleanOp::Union, cx).unwrap().body
    });
    let open = [on(&b, 1, 1.), on(&b, 2, -3.)].concat();
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let made = run(proofs, |cx| {
            shell(&b, &open, Length::from_mm(-3.), Join::Extend, cx).unwrap()
        });
        let said = &made.report.warnings;
        let least: Vec<f64> = (said.iter())
            .filter_map(|w| match w.kind {
                WarningKind::ThinBehindPick { at_least, .. } => Some(at_least.unwrap().mm()),
                _ => None,
            })
            .collect();
        let [least] = least.as_slice() else {
            panic!("{said:?}");
        };
        assert!(*least <= 2. + 1e-9 && *least > 2. - 1e-5, "{least}");
        assert!(
            said.iter()
                .any(|w| matches!(w.kind, WarningKind::Pinched { .. }))
        );
    }
}

/// A slab 4 thick between a ledge and its top, walled 5: the wall under the top is whole, though the ledge is only 4
/// wide beside the opening. A second bar over the front of the slab ends the cavity 3 behind the ledge, before the 5
/// at which the ledge's wall would end, and changes nothing in that. No thin wall is said.
#[test]
fn a_wall_beside_an_opening_is_whole_where_another_wall_ends_the_cavity_first() {
    let slab: [Bx; 4] = [
        [[0., 12.], [12., 16.], [4., 12.]],
        [[8., 16.], [8., 16.], [0., 12.]],
        [[4., 8.], [4., 16.], [8., 12.]],
        [[4., 16.], [0., 12.], [0., 16.]],
    ];
    let bar: Bx = [[4., 20.], [4., 8.], [8., 20.]];
    // by hand: 2944 and 3328 of the bars less the cavity's 100, 2 wide, counted by unit cubes: every cube no
    // nearer than 5 to any that is outside, but for what is outside in front of the openings
    for (blocks, want) in [
        (slab.to_vec(), 2844.0),
        ([slab.as_slice(), &[bar]].concat(), 3228.0),
    ] {
        let b = joined(&[], &blocks);
        let ledge = on(&b, 2, 12.0);
        let open = [on(&b, 1, 0.0), ledge.clone()].concat();
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let done = run(proofs, |cx| {
                shell(&b, &open, Length::from_mm(-5.0), Join::Extend, cx).unwrap()
            });
            assert!((volume(&done.body) - want).abs() < 1e-6, "{want}");
            let thin = |w: &&Warning| matches!(w.kind, WarningKind::ThinBesideOpening { .. });
            let said = done.report.warnings.iter().find(thin);
            assert!(said.is_none(), "{want}: {said:?}");
        }
    }
}
