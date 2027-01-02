// Written for solidcorex. Apache-2.0.
//! Offset Face and the direct move on bodies of planes, the face taken past the floor of a hole in it (row PF8476)
//! or the top of a boss on it (row PF8492). The floor or the top goes along, so no post is left
//! under a hole and no pit over a boss. The volumes are by hand, from the sections' areas.
//!
//! These hold what a saved move does past an end ([`scx_local::PastEnd::AsBefore`]): what a hole holds goes along. By default it stays
//! (Brett's D211 and D212, `stops_at_an_end.rs`).
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, Tool, boolean, split_faces};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId, FaceSide};
use scx_local::{LocalError, LocalRefusal, Motion, MoveRefusal};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, OffsetError, direct, offset_faces_with};
use scx_surface::Surface;

pub(crate) fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

pub(crate) fn run<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The box from corner to corner.
pub(crate) fn block(lo: [f64; 3], hi: [f64; 3]) -> Brep {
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

pub(crate) fn less(b: &Brep, tools: &[Brep]) -> Brep {
    all(b, tools, BooleanOp::Subtract)
}

pub(crate) fn with(b: &Brep, tools: &[Brep]) -> Brep {
    all(b, tools, BooleanOp::Union)
}

/// `b` with its faces in the plane through `on` across the axis `z` cut by the plane through `at` across `n`.
pub(crate) fn split(b: &Brep, (on, z): ([f64; 3], Vec3), (at, n): ([f64; 3], Vec3)) -> Brep {
    let point = |p: [f64; 3]| Point3::new(p[0], p[1], p[2]);
    let flat = |f: &scx_brep::Face<'_>| {
        let Surface::Plane(p) = f.surface() else {
            return false;
        };
        let (o, w) = (p.frame().origin(), p.frame().z().as_vec());
        w.dot(z).abs() > 1. - 1e-9 && (o - point(on)).dot(z).abs() < 1e-9
    };
    let faces: Vec<FaceId> = b.faces().filter(flat).map(scx_brep::Face::id).collect();
    let along = if n.x.abs() < 0.5 { Vec3::X } else { Vec3::Y };
    let tool = Surface::Plane(scx_surface::Plane::new(
        Frame::new(point(at), n, along).unwrap(),
    ));
    let made = run(Proofs::Prove, |cx| {
        split_faces(b, &faces, &[Tool::Surface(&tool)], cx)
    })
    .unwrap()
    .body;
    assert!(made.faces().count() > b.faces().count(), "nothing was cut");
    made
}

/// The block 40 x 30 x 60.
fn stock() -> Brep {
    block([0.; 3], [40., 30., 60.])
}

/// The plate 40 x 40 x 20.
pub(crate) fn plate() -> Brep {
    block([0.; 3], [40., 40., 20.])
}

/// The plate with a boss 10 x 10 on its middle, its top at 40.
fn bossed() -> Brep {
    with(&plate(), &[block([15., 15., 20.], [25., 25., 40.])])
}

/// The face at the height `z` whose material is under it and that reaches nearest the origin.
pub(crate) fn top(b: &Brep, z: f64) -> FaceId {
    let near = |f: scx_brep::Face<'_>| {
        f.uses()
            .map(|u| u.start().point().x + u.start().point().y)
            .fold(f64::INFINITY, f64::min)
    };
    b.faces()
        .filter(|f| {
            let Surface::Plane(p) = f.surface() else {
                return false;
            };
            let n = p.frame().z().as_vec().z;
            let under = f.shell(FaceSide::Back).region().is_solid();
            (p.frame().origin().z - z).abs() < 1e-9 && n.abs() > 0.9 && (n > 0.) == under
        })
        .min_by(|a, b| near(*a).total_cmp(&near(*b)))
        .unwrap()
        .id()
}

/// The full check clean, and the volume.
fn holds(made: &Brep, volume: f64, what: &str, cx: &mut Cx<'_>) {
    let check = scx_check::check(made, cx, scx_check::Scope::Full).unwrap();
    assert!(check.is_clean(), "{what}: {check:?}");
    let got = scx_mass::volume(
        made,
        scx_mass::RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    assert_eq!(made.lumps().count(), 1, "{what}");
    assert!((got - volume).abs() < 1e-5, "{what}: {got} for {volume}");
}

/// `asks` offset, and a face alone moved by the direct move too, under both proof modes.
pub(crate) fn builds(b: &Brep, asks: &[(FaceId, f64)], volume: f64) {
    let to: Vec<_> = asks.iter().map(|&(f, d)| (f, mm(d))).collect();
    for proofs in [Proofs::Prove, Proofs::Sample] {
        run(proofs, |cx| {
            let made = offset_faces_with(b, &to, Join::Extend, scx_local::PastEnd::AsBefore, cx)
                .unwrap()
                .body;
            holds(&made, volume, &format!("offset {asks:?}"), cx);
            if let &[(f, d)] = asks {
                let by = Motion::Offset(mm(d));
                let made = direct::move_faces_with(b, &[f], by, scx_local::PastEnd::AsBefore, cx)
                    .unwrap()
                    .body;
                holds(&made, volume, &format!("direct {asks:?}"), cx);
            }
        });
    }
}

/// The top face at `z` moved up by `by`.
pub(crate) fn moved(b: &Brep, z: f64, by: f64, volume: f64) {
    builds(b, &[(top(b, z), by)], volume);
}

/// A hole 6 x 6 down to 40: short of its floor, on it, just past it and well past.
#[test]
fn a_top_moved_past_a_square_holes_floor_leaves_no_post() {
    let b = less(&stock(), &[block([8., 8., 40.], [14., 14., 70.])]);
    moved(&b, 60., -15., 1200. * 45. - 36. * 5.);
    moved(&b, 60., -20., 1200. * 40.);
    moved(&b, 60., -20.5, 1200. * 39.5);
    moved(&b, 60., -30., 1200. * 30.);
}

/// A block with a square hole cut into it and the same block shelled open at its top are one shape,
/// and come out alike: short of the floor, on it, past it and all the way through.
#[test]
fn a_cup_and_a_block_with_a_hole_are_one_shape() {
    let whole = block([0.; 3], [30., 20., 10.]);
    let cut = less(&whole, &[block([1.5, 1.5, 1.5], [28.5, 18.5, 30.])]);
    let shelled = run(Proofs::Prove, |cx| {
        scx_offset::shell(&whole, &[top(&whole, 10.)], mm(-1.5), Join::Extend, cx)
    })
    .unwrap()
    .body;
    for b in [&cut, &shelled] {
        moved(b, 10., -8.4, 600. * 1.6 - 459. * 0.1);
        for by in [8.5, 8.6, 9.9] {
            moved(b, 10., -by, 600. * (10. - by));
        }
        for by in [10., 12.] {
            let (f, by) = (top(b, 10.), mm(-by));
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let offset = run(proofs, |cx| {
                    offset_faces_with(
                        b,
                        &[(f, by)],
                        Join::Extend,
                        scx_local::PastEnd::AsBefore,
                        cx,
                    )
                    .err()
                });
                let direct = run(proofs, |cx| {
                    direct::move_faces_with(
                        b,
                        &[f],
                        Motion::Offset(by),
                        scx_local::PastEnd::AsBefore,
                        cx,
                    )
                    .err()
                });
                for said in [offset, direct] {
                    assert!(
                        matches!(
                            said,
                            Some(OffsetError::NoRoom { .. } | OffsetError::NoSolid)
                        ),
                        "{said:?}"
                    );
                }
            }
        }
    }
}

/// A hole in a hole's floor, and floors at two heights beside each other.
#[test]
fn floors_at_several_heights_join_one_by_one() {
    let nested = less(
        &stock(),
        &[
            block([8., 8., 40.], [20., 20., 70.]),
            block([11., 11., 35.], [17., 17., 70.]),
        ],
    );
    moved(&nested, 60., -22., 1200. * 38. - 36. * 3.);
    moved(&nested, 60., -30., 1200. * 30.);
    let stepped = less(
        &stock(),
        &[
            block([8., 8., 40.], [14., 14., 70.]),
            block([14., 8., 45.], [20., 14., 70.]),
        ],
    );
    moved(&stepped, 60., -17., 1200. * 43. - 36. * 3.);
    moved(&stepped, 60., -30., 1200. * 30.);
}

/// A pin 4 x 4 from the hole's floor to 50 was never in the face's way: it stands out of the
/// face once the floor has joined.
#[test]
fn a_pin_in_the_hole_stays() {
    let wide = less(&stock(), &[block([8., 8., 40.], [20., 20., 70.])]);
    let b = with(&wide, &[block([12., 12., 40.], [16., 16., 50.])]);
    moved(&b, 60., -30., 1200. * 30. + 16. * 20.);
}

/// A bar across the hole, over its floor: no piece of it is left loose over the face.
#[test]
fn a_bar_across_the_hole_goes_with_it() {
    let wide = less(&stock(), &[block([8., 8., 40.], [20., 20., 70.])]);
    let b = with(&wide, &[block([8., 12., 45.], [20., 16., 50.])]);
    moved(&b, 60., -30., 1200. * 30.);
}

/// A void under the floor, whose roof would be left loose, and one beside the hole.
#[test]
fn a_void_on_the_way_goes_with_the_hole() {
    let hole = block([8., 8., 40.], [14., 14., 70.]);
    for void in [
        block([8., 8., 33.], [14., 14., 36.]),
        block([24., 10., 46.], [30., 16., 52.]),
    ] {
        moved(
            &less(&stock(), &[hole.clone(), void]),
            60.,
            -30.,
            1200. * 30.,
        );
    }
}

/// The boss 10 x 10 from 20 to 40: short of its top, on it and past it.
#[test]
fn a_plate_raised_past_a_boss_leaves_no_pit() {
    let b = bossed();
    moved(&b, 20., 10., 1600. * 30. + 100. * 10.);
    moved(&b, 20., 20., 1600. * 40.);
    moved(&b, 20., 25., 1600. * 45.);
}

/// A hole 4 x 4 down the boss, to above the plate, into it and through it, stays a hole.
#[test]
fn a_hole_down_the_boss_stays_open() {
    for (floor, deep) in [(30., 15.), (10., 35.), (-5., 45.)] {
        let b = less(&bossed(), &[block([18., 18., floor], [22., 22., 50.])]);
        moved(&b, 20., 25., 1600. * 45. - 16. * deep);
    }
}

/// Tops at 30 and 40, on two bosses and on one stepped boss, and a head wider than its stem.
#[test]
fn tops_at_several_heights_join_one_by_one() {
    let two = with(&bossed(), &[block([30., 30., 20.], [36., 36., 30.])]);
    moved(&two, 20., 15., 1600. * 35. + 100. * 5.);
    moved(&two, 20., 25., 1600. * 45.);
    let stepped = with(
        &plate(),
        &[
            block([15., 15., 20.], [25., 25., 30.]),
            block([15., 15., 30.], [20., 25., 40.]),
        ],
    );
    moved(&stepped, 20., 15., 1600. * 35. + 50. * 5.);
    moved(&stepped, 20., 25., 1600. * 45.);
    let headed = with(
        &plate(),
        &[
            block([18., 18., 20.], [22., 22., 28.]),
            block([15., 15., 28.], [25., 25., 34.]),
        ],
    );
    moved(&headed, 20., 10., 1600. * 30. + 100. * 4.);
    moved(&headed, 20., 25., 1600. * 45.);
}

/// A slot through the boss is not the plate's to fill, as a bore is not: open to above where the
/// plate stops in it, a void in the block where the plate wholly passes it.
#[test]
fn a_slot_through_the_boss_is_left_as_a_void() {
    let b = less(&bossed(), &[block([10., 18., 25.], [30., 22., 30.])]);
    moved(&b, 20., 7., 1600. * 27. + 100. * 13. - 10. * 4. * 5.);
    moved(&b, 20., 25., 1600. * 45. - 10. * 4. * 5.);
}

/// What is beside the face's own outline does not go along (rulings D108 and D129): a boss
/// sunk into its plate leaves a pocket, a tube a ring, and a step stands the other way about.
#[test]
fn what_is_beside_the_outline_stays() {
    moved(&bossed(), 40., -25., 1600. * 20. - 100. * 5.);
    let tube = less(&bossed(), &[block([18., 18., 20.], [22., 22., 50.])]);
    moved(&tube, 40., -25., 1600. * 20. - (100. - 16.) * 5.);
    let step = with(&plate(), &[block([0., 0., 20.], [20., 40., 40.])]);
    moved(&step, 20., 25., 800. * 45. + 800. * 40.);
}

/// A bridge over the boss with an opening round it: the boss's top is open to above, whether the
/// bridge is one piece with a hole or bars round the opening, at one height or two.
#[test]
fn a_boss_under_an_opening_leaves_no_pit() {
    let leg = block([6., 6., 20.], [10., 10., 42.]);
    let slab = less(
        &block([5., 5., 42.], [35., 35., 48.]),
        &[block([13., 13., 40.], [27., 27., 50.])],
    );
    let bars = |low: f64| {
        [
            block([5., 5., 42.], [35., 13., 48.]),
            block([5., 27., 42.], [35., 35., 48.]),
            block([5., 13., low], [13., 27., 48.]),
            block([27., 13., low], [35., 27., 48.]),
        ]
    };
    let legged = with(&bossed(), &[leg]);
    let volume = 1600. * 45. + (900. - 196.) * 3.;
    moved(&with(&legged, &[slab]), 20., 25., volume);
    for low in [42., 43.] {
        moved(&with(&legged, &bars(low)), 20., 25., volume);
    }
}

/// Stock beside the block up to the hole's floor. Tabs, or a collar with a gap, leave the block's
/// walls running on down: it is no post, and the floor goes along. A whole collar makes it one, and
/// what the hole shows is the stock it stands on (D129).
#[test]
fn a_block_is_a_post_only_on_its_whole_foot() {
    let hole = [block([8., 8., 40.], [14., 14., 70.])];
    let tabs = [
        block([18., -3., 0.], [22., 0., 40.]),
        block([18., 30., 0.], [22., 33., 40.]),
        block([-3., 13., 0.], [0., 17., 40.]),
        block([40., 13., 0.], [43., 17., 40.]),
    ];
    let tabbed = with(&stock(), &tabs);
    moved(&less(&tabbed, &hole), 60., -30., 1200. * 30. + 48. * 40.);
    let collar = with(&stock(), &[block([-3., -3., 0.], [43., 33., 40.])]);
    let whole = 46. * 36. * 40. - 1200. * 10.;
    let post = less(&collar, &hole);
    moved(&post, 60., -30., whole + 36. * 10.);
    // The collar lowered in the same call is no foot at the floor's height, unless the floor goes too.
    let (end, foot) = ((top(&post, 60.), -30.), (top(&post, 40.), -5.));
    let floor = post.faces().map(scx_brep::Face::id).find(|&f| {
        f != foot.0
            && post
                .face(f)
                .is_some_and(|f| f.uses().all(|u| (u.start().point().z - 40.).abs() < 1e-9))
    });
    let low = 1200. * 30. + 456. * 35.;
    builds(&post, &[end, foot], low);
    builds(&post, &[end, foot, (floor.unwrap(), -5.)], low + 36. * 5.);
    let gap = less(&collar, &[block([20., -3., 0.], [21., 0., 40.])]);
    moved(&less(&gap, &hole), 60., -30., whole - 3. * 40.);
    // A round hole beside the tabs is no different.
    let rod = |o: [f64; 3], r: f64, h: f64| {
        let at = Frame::new(Point3::new(o[0], o[1], o[2]), Vec3::Z, Vec3::X).unwrap();
        run(Proofs::Prove, |cx| {
            scx_make::cylinder(&at, mm(r), mm(h), cx)
        })
        .unwrap()
        .body
    };
    moved(
        &less(&tabbed, &[rod([15., 15., 40.], 3., 30.)]),
        60.,
        -30.,
        1200. * 30. + 48. * 40.,
    );
    let tube = less(&bossed(), &[rod([20., 20., 20.], 3., 30.)]);
    moved(&tube, 40., -25., 1600. * 20. - (100. - PI * 9.) * 5.);
}

/// The plate and the boss's top asked together: the boss's top goes on with the plate only
/// where the plate comes past where it was sent.
#[test]
fn a_boss_moved_with_its_plate_is_passed_where_it_ends() {
    let b = bossed();
    let (low, high) = (top(&b, 20.), top(&b, 40.));
    builds(&b, &[(low, 30.), (high, 5.)], 1600. * 50.);
    builds(&b, &[(high, 5.), (low, 30.)], 1600. * 50.);
    builds(&b, &[(low, 25.), (high, 10.)], 1600. * 45. + 100. * 5.);
}

/// A head that reaches out over the plate's side: its top moved whole would add what the plate
/// never sweeps, so the move is refused.
#[test]
fn a_head_past_the_plates_side_is_refused() {
    let b = with(
        &plate(),
        &[
            block([18., 18., 20.], [22., 22., 28.]),
            block([18., 18., 28.], [45., 22., 34.]),
        ],
    );
    refused(&b, 20., 25.);
}

/// The same bodies turned off the axes, so that no normal is exact.
#[test]
fn a_turned_body_is_no_different() {
    let doc = Document::default();
    let turn = Affine::rotation(Point3::new(3., -7., 11.), Vec3::new(1., 2., 3.), 0.7).unwrap();
    let turned = |b: &Brep| {
        let mut draft = b.edit();
        draft.transform(&turn, &doc).unwrap();
        draft.finish(&doc).unwrap().0
    };
    let holed = less(&stock(), &[block([8., 8., 40.], [14., 14., 70.])]);
    for (b, z, by, volume) in [
        (&holed, 60., -20., 1200. * 40.),
        (&holed, 60., -30., 1200. * 30.),
        (&bossed(), 20., 20., 1600. * 40.),
        (&bossed(), 20., 25., 1600. * 45.),
    ] {
        // Turning keeps the faces' ids.
        builds(&turned(b), &[(top(b, z), by)], volume);
    }
}

/// A round hole's floor goes along like a square one's (row PF8500), over a wider chamber too. A drill's tip
/// is no floor, and is refused. A round tube sunk into its plate cuts a ring.
#[test]
fn a_top_moved_past_a_round_holes_floor() {
    let rod = |o: [f64; 3], r: f64, h: f64| {
        let at = Frame::new(Point3::new(o[0], o[1], o[2]), Vec3::Z, Vec3::X).unwrap();
        run(Proofs::Prove, |cx| {
            scx_make::cylinder(&at, mm(r), mm(h), cx)
        })
        .unwrap()
        .body
    };
    let b = less(&stock(), &[rod([15., 15., 40.], 3., 30.)]);
    moved(&b, 60., -15., 1200. * 45. - PI * 9. * 5.);
    moved(&b, 60., -30., 1200. * 30.);
    // Wider below its mouth, round and square; short of the chamber's floor it builds.
    let mouth = rod([15., 15., 45.], 3., 30.);
    let round = less(&stock(), &[mouth.clone(), rod([15., 15., 40.], 6., 10.)]);
    moved(&round, 60., -15., 1200. * 45. - PI * 36. * 5.);
    moved(&round, 60., -30., 1200. * 30.);
    let square = block([9., 9., 40.], [21., 21., 50.]);
    moved(&less(&stock(), &[mouth, square]), 60., -30., 1200. * 30.);
    // A drill's tip has no floor.
    let tip = |z: f64| {
        let at = Frame::new(Point3::new(20., 20., z), Vec3::Z, Vec3::X).unwrap();
        run(Proofs::Prove, |cx| {
            scx_make::cone(&at, [mm(0.), mm(3.)], mm(3.), cx)
        })
        .unwrap()
        .body
    };
    let boss = with(&plate(), &[rod([20., 20., 20.], 6., 20.)]);
    let drilled = less(&boss, &[rod([20., 20., 30.], 3., 20.), tip(27.)]);
    refused(&drilled, 40., -25.);
    let post = with(&plate(), &[rod([20., 20., 20.], 6., 20.)]);
    let tube = less(&post, &[rod([20., 20., 20.], 3., 30.)]);
    moved(&tube, 40., -25., 1600. * 20. - PI * (36. - 9.) * 5.);
}

/// That `said` names the end that the face `f` would pass.
fn names(said: Option<&OffsetError>, f: FaceId) {
    assert!(
        matches!(
            said,
            Some(OffsetError::Local(LocalError::Refused(LocalRefusal::Move(
                MoveRefusal::PassesEnd { faces }
            )))) if faces == &[f]
        ),
        "{said:?}"
    );
}

/// Neither command builds the top face at `z` moved up by `by`, and both say why.
pub(crate) fn refused(b: &Brep, z: f64, by: f64) {
    let (f, by) = (top(b, z), mm(by));
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let offset = run(proofs, |cx| {
            offset_faces_with(
                b,
                &[(f, by)],
                Join::Extend,
                scx_local::PastEnd::AsBefore,
                cx,
            )
            .err()
        });
        names(offset.as_ref(), f);
        let moved = run(proofs, |cx| {
            direct::move_faces_with(
                b,
                &[f],
                Motion::Offset(by),
                scx_local::PastEnd::AsBefore,
                cx,
            )
            .err()
        });
        names(moved.as_ref(), f);
    }
}

fn frame(at: [f64; 3], z: Vec3, x: Vec3) -> Frame {
    Frame::new(Point3::new(at[0], at[1], at[2]), z, x).unwrap()
}

/// An upright rod with its foot's centre at `at`.
fn rod(at: [f64; 3], r: f64, h: f64) -> Brep {
    let at = frame(at, Vec3::Z, Vec3::X);
    run(Proofs::Prove, |cx| {
        scx_make::cylinder(&at, mm(r), mm(h), cx)
    })
    .unwrap()
    .body
}

/// The direct move of the plate's top up by `by`, in both modes: the volume, or refused as passing an end.
fn raised(b: &Brep, by: f64, volume: Option<f64>) {
    let f = top(b, 20.);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        run(proofs, |cx| {
            let made = direct::move_faces_with(
                b,
                &[f],
                Motion::Offset(mm(by)),
                scx_local::PastEnd::AsBefore,
                cx,
            );
            let what = format!("{by} {proofs:?}");
            if let Some(volume) = volume {
                return holds(&made.unwrap().body, volume, &what, cx);
            }
            let made = made.map(|m| m.body.faces().len());
            let Err(OffsetError::Local(LocalError::Refused(LocalRefusal::Move(
                MoveRefusal::PassesEnd { faces },
            )))) = &made
            else {
                panic!("{what}: {made:?}")
            };
            assert_eq!(faces, &[f], "{what}");
        });
    }
}

/// A plate raised past round bosses takes their tops along (row PF8500): no pit is left over one. A bore
/// down a boss stays open, and a slot or a bore across it stays a void.
#[test]
fn a_plate_raised_past_a_round_boss_leaves_no_pit() {
    let col = 25. * PI;
    let boss = rod([20., 20., 20.], 5., 20.);
    let one = with(&plate(), core::slice::from_ref(&boss));
    raised(&one, 15., Some(56000. + 5. * col));
    raised(&one, 20., Some(64000.));
    moved(&one, 20., 25., 72000.);

    // The one boss lower than the other, whole and bored from their tops down to 30.
    let pair = [rod([10., 20., 20.], 4., 20.), rod([30., 20., 20.], 4., 30.)];
    let bores = [rod([10., 20., 30.], 1., 40.), rod([30., 20., 30.], 1., 40.)];
    let two = with(&plate(), &pair);
    raised(&two, 15., Some(56000. + 320. * PI));
    moved(&two, 20., 25., 72000. + 80. * PI);
    moved(&two, 20., 35., 88000.);
    let holed = less(&two, &bores);
    moved(&holed, 20., 25., 72000. + 45. * PI);
    moved(&holed, 20., 35., 88000. - 50. * PI);
    let bored = less(&one, &[rod([20., 20., 30.], 1., 40.)]);
    raised(&bored, 15., Some(56000. + 5. * col - 10. * PI));
    moved(&bored, 20., 25., 72000. - 15. * PI);

    // Bored across at 30.
    let across = frame([20., -5., 30.], Vec3::Y, Vec3::X);
    let bar = run(Proofs::Prove, |cx| {
        scx_make::cylinder(&across, mm(1.5), mm(60.), cx)
    });
    // The bore's volume in the boss: the integral of its strip's chords over the bore's height.
    let across = less(&one, &[bar.unwrap().body]);
    moved(&across, 20., 25., 72000. - 69.881_410_959);

    // A slot through it at 25 to 30: the plate stops in the slot, stops over it, and passes the top.
    let slot = block([10., 18., 25.], [30., 22., 30.]);
    let half = 2. * 21_f64.sqrt() + 25. * scx_num::fmath::asin(0.4);
    let slotted = less(&one, &[slot]);
    raised(&slotted, 7., Some(1600. * 27. + 13. * col - 10. * half));
    raised(&slotted, 15., Some(1600. * 35. + 5. * col - 10. * half));
    moved(&slotted, 20., 25., 72000. - 10. * half);

    // A thin top on a thick foot, past the foot alone and past both.
    let steps = [rod([20., 20., 20.], 5., 10.), rod([20., 20., 30.], 2., 10.)];
    let stepped = with(&plate(), &steps);
    moved(&stepped, 20., 15., 56000. + 20. * PI);
    moved(&stepped, 20., 25., 72000.);
}

/// A boss cut to a slope beside a flat one: the plate passes the flat top alone, then both.
#[test]
fn a_plate_raised_past_a_flat_boss_beside_a_sloping_one_is_refused() {
    let up = Vec3::new(-0.8, 0., 1.) / 1.64_f64.sqrt();
    let on = Frame::new(Point3::new(28., 20., 30.), up, Vec3::Y).unwrap();
    let corner = on.origin() - on.x().as_vec() * 20. - on.y().as_vec() * 20.;
    let at = Frame::new(corner, up, Vec3::Y).unwrap();
    let off = run(Proofs::Prove, |cx| scx_make::block(&at, [mm(40.); 3], cx));
    let slope = less(&rod([28., 20., 20.], 5., 30.), &[off.unwrap().body]);
    let b = with(&plate(), &[slope, rod([10., 20., 20.], 5., 10.)]);
    raised(&b, 3., Some(36800. + 14. * 25. * PI));
    raised(&b, 12., None);
    raised(&b, 25., None);
}

/// A plate that stops below the top of a round boss with a window in its wall passes nothing, whatever
/// the top is: the window stays open, with the plate in it or over it, and past a flat top too. Past the
/// lowest point of a top that leans or has a chamfer it is refused. A plate on past a shelf keeps its own footprint, 40 x 40 less the shelf's 8 x 40.
#[test]
fn a_plate_stops_in_or_over_a_window_in_a_round_boss() {
    let col = 25. * PI;
    // The disc of radius `r` within 2 of its middle line.
    let strip = |r: f64| 4. * (r * r - 4.).sqrt() + 2. * r * r * scx_num::fmath::asin(2. / r);
    let slot = |x: f64, lo: f64, hi: f64| block([x - 10., 18., lo], [x + 10., 22., hi]);
    let cone = |z: f64, r: [f64; 2], h: f64| {
        let at = frame([20., 20., z], Vec3::Z, Vec3::X);
        run(Proofs::Prove, |cx| {
            scx_make::cone(&at, r.map(mm), mm(h), cx)
        })
        .unwrap()
        .body
    };
    let shelf = block([32., 0., 20.], [40., 40., 26.]);
    let on = |z: f64| 1280. * z + 320. * 26.;

    let tip = 98. * PI / 3.;
    let bosses = [rod([20., 20., 20.], 5., 16.), cone(36., [5., 3.], 2.)];
    let chamfered = less(&with(&plate(), &bosses), &[slot(20., 25., 30.)]);
    let open = 5. * strip(5.);
    raised(&chamfered, 7., Some(1600. * 27. + 9. * col + tip - open));
    raised(&chamfered, 15., Some(1600. * 35. + col + tip - open));
    raised(&chamfered, 25., None);

    // The top is 26 at its lowest and 30 in the middle.
    let up = Vec3::new(-0.8, 0., 1.) / 1.64_f64.sqrt();
    let mid = Frame::new(Point3::new(28., 20., 30.), up, Vec3::Y).unwrap();
    let corner = mid.origin() - mid.x().as_vec() * 20. - mid.y().as_vec() * 20.;
    let at = Frame::new(corner, up, Vec3::Y).unwrap();
    let off = run(Proofs::Prove, |cx| scx_make::block(&at, [mm(40.); 3], cx));
    let slope = less(&rod([28., 20., 20.], 5., 30.), &[off.unwrap().body]);
    let sloping = less(&with(&plate(), &[slope]), &[slot(28., 21., 24.)]);
    let open = 3. * strip(5.);
    raised(&sloping, 2., Some(1600. * 22. + 8. * col - open));
    raised(&sloping, 5., Some(1600. * 25. + 5. * col - open));
    raised(&sloping, 8., None);

    // A bore of 1.5 across: the integral of its strip's chords over the bore's height.
    let across = frame([20., -5., 30.], Vec3::Y, Vec3::X);
    let bar = run(Proofs::Prove, |cx| {
        scx_make::cylinder(&across, mm(1.5), mm(60.), cx)
    });
    let bar = bar.unwrap().body;
    let open = 69.881_410_959;
    let bored = less(
        &with(&plate(), &[rod([20., 20., 20.], 5., 20.), shelf.clone()]),
        &[bar],
    );
    raised(&bored, 8., Some(on(28.) + 12. * col - open));
    raised(&bored, 15., Some(on(35.) + 5. * col - open));
    raised(&bored, 25., Some(on(45.) - open));

    let bosses = [
        rod([20., 20., 20.], 4., 10.),
        cone(30., [4., 0.], 4.),
        shelf,
    ];
    let pointed = with(&plate(), &bosses);
    let over = 64. * PI / 3.;
    raised(&pointed, 8., Some(on(28.) + 32. * PI + over));
    let slotted = less(&pointed, &[slot(20., 22., 25.)]);
    let open = 3. * strip(4.);
    // At 24 the shelf still stands 2 over the plate.
    raised(
        &slotted,
        4.,
        Some(1600. * 24. + 320. * 2. + 96. * PI + over - open),
    );
    raised(&slotted, 8., Some(on(28.) + 32. * PI + over - open));

    let steps = [rod([20., 20., 20.], 5., 10.), rod([20., 20., 30.], 2., 10.)];
    let stepped = less(&with(&plate(), &steps), &[slot(20., 23., 26.)]);
    let open = 3. * strip(5.);
    raised(&stepped, 5., Some(1600. * 25. + 5. * col + 40. * PI - open));
    raised(&stepped, 8., Some(1600. * 28. + 2. * col + 40. * PI - open));
    raised(&stepped, 15., Some(1600. * 35. + 20. * PI - open));
}

/// A post with a tab half as high, one foot under both. The post's round wall is wider above the tab than
/// at the foot, so its top rim closes over the disc alone: past the tab it is not the whole boss that is
/// still over the plate. The tab's top goes along, and leaves no pit (row PF8500).
#[test]
fn a_plate_raised_past_a_low_tab_on_a_post_leaves_no_pit() {
    let col = 25. * PI;
    // The tab outside the post.
    let beyond = 36. - 2. * 21_f64.sqrt() - 25. * scx_num::fmath::asin(0.4);
    let tab = |top: f64| block([20., 18., 20.], [29., 22., top]);
    let rod_at = |seam: Vec3| {
        let at = frame([20., 20., 20.], Vec3::Z, seam);
        run(Proofs::Prove, |cx| {
            scx_make::cylinder(&at, mm(5.), mm(20.), cx)
        })
        .unwrap()
        .body
    };
    for seam in [Vec3::X, -Vec3::X] {
        let post = rod_at(seam);
        let low = with(&plate(), &[post.clone(), tab(30.)]);
        raised(&low, 5., Some(1600. * 25. + 15. * col + 5. * beyond));
        moved(&low, 20., 15., 1600. * 35. + 5. * col);
        moved(&low, 20., 25., 72000.);
        // As high as the post, with a window through both.
        let slot = block([10., 19., 25.], [30., 21., 30.]);
        let whole = less(&with(&plate(), &[post, tab(40.)]), &[slot]);
        let open = 5. * (18. + 24_f64.sqrt() + 25. * scx_num::fmath::asin(0.2));
        raised(&whole, 7., Some(1600. * 27. + 13. * (col + beyond) - open));
        raised(&whole, 15., Some(1600. * 35. + 5. * (col + beyond) - open));
        // The window as wide as the tab cuts its walls in two; the post's own round wall ties the pieces.
        let wide = less(
            &with(&plate(), &[rod_at(seam), tab(40.)]),
            &[block([10., 18., 25.], [30., 22., 30.])],
        );
        let open = 5. * (72. - beyond);
        raised(&wide, 7., Some(1600. * 27. + 13. * (col + beyond) - open));
        raised(&wide, 15., Some(1600. * 35. + 5. * (col + beyond) - open));
        raised(&wide, 25., Some(72000. - open));
    }
}

/// Half a post under a lid that rises from 40 at its flat side, with a window: the lid's rim is part of
/// an ellipse that would go lower than the lid does. The plate stops at 38, under all of it.
#[test]
fn a_plate_stops_just_under_a_sloping_lid() {
    let up = Vec3::new(-1., 0., 1.) / 2_f64.sqrt();
    let mid = Frame::new(Point3::new(20., 20., 40.), up, Vec3::Y).unwrap();
    let corner = mid.origin() - mid.x().as_vec() * 20. - mid.y().as_vec() * 20.;
    let at = Frame::new(corner, up, Vec3::Y).unwrap();
    let off = run(Proofs::Prove, |cx| scx_make::block(&at, [mm(40.); 3], cx));
    let side = block([10., 10., 19.], [20., 30., 70.]);
    let post = less(&rod([20., 20., 20.], 5., 40.), &[side, off.unwrap().body]);
    let b = less(
        &with(&plate(), &[post]),
        &[block([10., 18., 25.], [30., 22., 30.])],
    );
    let open = 5. * (2. * 21_f64.sqrt() + 25. * scx_num::fmath::asin(0.4));
    let over = |z: f64| (40. - z) * 12.5 * PI + 250. / 3. - open;
    raised(&b, 7., Some(1600. * 27. + over(27.)));
    raised(&b, 18., Some(1600. * 38. + over(38.)));
}

/// A boss with a domed top, which is not read as whole, and a blind hole with a wall in the plane of one
/// of the boss's: the hole deepens as the plate goes on past a shelf, and the boss is not passed.
#[test]
fn a_hole_in_the_plane_of_a_bosss_wall_deepens() {
    let at = frame([20., 20., 34.], Vec3::Z, Vec3::X);
    let ball = run(Proofs::Prove, |cx| scx_make::sphere(&at, mm(8.), cx))
        .unwrap()
        .body;
    let ball = with(&ball, &[block([10., 10., 10.], [30., 30., 34.])]);
    let post = block([16., 16., 20.], [24., 24., 60.]);
    let dome = run(Proofs::Prove, |cx| {
        boolean(&post, &ball, BooleanOp::Intersect, cx)
    });
    let dome = dome.unwrap().body;
    let part = scx_mass::volume(
        &dome,
        scx_mass::RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    );
    let part = part.unwrap().value;
    let shelf = block([32., 0., 20.], [40., 40., 26.]);
    let hole = block([24., 4., 5.], [28., 10., 70.]);
    let b = less(&with(&plate(), &[dome, shelf]), &[hole]);
    let volume = 1280. * 28. + 320. * 26. + part - 64. * 8. - 24. * 23.;
    raised(&b, 8., Some(volume));
}

/// The refusal is of a boss's pit alone: a round hole in the plate deepens as the plate is raised past
/// a shelf at its side.
#[test]
fn a_round_hole_deepens_as_its_plate_passes_a_shelf() {
    let shelf = block([30., 0., 20.], [40., 40., 30.]);
    let hole = rod([15., 20., 10.], 3., 60.);
    let b = less(&with(&plate(), &[shelf]), &[hole]);
    raised(
        &b,
        5.,
        Some(30. * 40. * 25. + 10. * 40. * 30. - 9. * PI * 15.),
    );
    raised(
        &b,
        15.,
        Some(30. * 40. * 35. + 10. * 40. * 30. - 9. * PI * 25.),
    );
}
