// Written for solidcorex. Apache-2.0.
//! A flat face moved past the whole of the flat wall beside it (row PF11257): a block's underside past
//! the underside of a rib along its side, the rib's past the block's, and one of two front walls out
//! past the other. The space between the face's old and new place is taken or added, and the small wall
//! between turns round. The volumes are by hand, from the sections' areas.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use std::collections::BTreeSet;

use crate::in_plane as direct;
use crate::in_plane::local::move_faces;
use crate::in_plane::offset_faces;
use scx_bodyq::nurbs_twin;
use scx_boolean::{BooleanOp, boolean};
use scx_brep::{Brep, FaceId, FaceSide};
use scx_local::{LocalError, LocalRefusal, Motion, MoveRefusal, move_faces_with};
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, OffsetError, OffsetUnsupported, PastEnd, offset_faces_with};
use scx_planar::{Region, Segment};
use scx_surface::Surface;

use crate::past_an_end::{block, mm, run, with};

/// The volume of `b`, all of it in one piece.
fn volume(b: &Brep) -> f64 {
    assert_eq!(b.lumps().count(), 1);
    pieces(b)
}

/// The volume of all of `b`, its full check clean.
fn pieces(b: &Brep) -> f64 {
    run(Proofs::Prove, |cx| {
        let check = scx_check::check(b, cx, scx_check::Scope::Full).unwrap();
        assert!(check.is_clean(), "{check:?}");
        let to = scx_mass::RelAccuracy::new(1e-10).unwrap();
        let mut budget = scx_num::budget::Budget::unlimited();
        scx_mass::volume(b, to, cx.scratch, &mut budget, cx.stop)
            .unwrap()
            .value
    })
}

/// The flat face of `b` whose outward normal is `out` and that holds the height `at` along it.
fn facing(b: &Brep, out: Vec3, at: f64) -> FaceId {
    let mut found = b.faces().filter(|f| {
        let Surface::Plane(p) = f.surface() else {
            return false;
        };
        let back = f.shell(FaceSide::Back).region().is_solid();
        let n = p.frame().z().as_vec() * if back { 1. } else { -1. };
        let o = p.frame().origin();
        (n - out).length() < 1e-9 && (Vec3::new(o.x, o.y, o.z).dot(out) - at).abs() < 1e-9
    });
    let f = found.next().unwrap().id();
    assert!(found.next().is_none());
    f
}

/// What the three entries make of `f` of `b` moved out by `d`: `scx_local`'s move, the direct move and
/// Offset Face, in both proof modes.
fn each(b: &Brep, f: FaceId, d: f64) -> Vec<(String, Result<Brep, OffsetError>)> {
    each_past(b, f, d, PastEnd::Stop)
}

/// [`each`], with the choice past an end.
fn each_past(
    b: &Brep,
    f: FaceId,
    d: f64,
    past: PastEnd,
) -> Vec<(String, Result<Brep, OffsetError>)> {
    let mut out = vec![];
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let by = Motion::Offset(mm(d));
        out.push((
            format!("plain {proofs:?}"),
            run(proofs, |cx| {
                move_faces_with(b, &[f], by, past, cx).map(|m| m.body)
            })
            .map_err(OffsetError::Local),
        ));
        out.push((
            format!("direct {proofs:?}"),
            run(proofs, |cx| {
                direct::move_faces_with(b, &[f], by, past, cx).map(|m| m.body)
            }),
        ));
        out.push((
            format!("offset {proofs:?}"),
            run(proofs, |cx| {
                offset_faces_with(b, &[(f, mm(d))], Join::Extend, past, cx).map(|m| m.body)
            }),
        ));
    }
    out
}

/// `f` of `b`, and of `b` with every face a net, moved out by `d`: `more` is added.
fn adds(b: &Brep, f: FaceId, d: f64, more: f64) {
    let want = volume(b) + more;
    let twin = nurbs_twin(b, &[]).unwrap().body;
    for (what, b) in [("planes", b), ("nets", &twin)] {
        for (how, made) in each(b, f, d) {
            let got = volume(&made.unwrap_or_else(|e| panic!("{what} {how} {d}: {e:?}")));
            assert!(
                (got - want).abs() < 1e-5,
                "{what} {how} {d}: {got} for {want}"
            );
        }
    }
}

/// A block 36 x 18 x 12 with a rib 6 wide and 4 high along its whole side, its underside at 5.
fn ribbed() -> Brep {
    with(
        &block([0.; 3], [36., 18., 12.]),
        &[block([0., 18., 5.], [36., 24., 9.])],
    )
}

#[test]
fn a_blocks_underside_goes_in_past_the_underside_of_its_rib() {
    let b = ribbed();
    let under = facing(&b, -Vec3::Z, 0.);
    for d in [2., 5., 7.] {
        adds(&b, under, -d, -36. * 18. * d);
    }
}

#[test]
fn a_ribs_underside_goes_out_past_the_underside_of_its_block() {
    let b = ribbed();
    let under = facing(&b, -Vec3::Z, -5.);
    for d in [2., 5., 7.] {
        adds(&b, under, d, 36. * 6. * d);
    }
}

/// Past the rib's top nothing holds the rib, and the wall it hung on is passed whole: no entry gives the two
/// pieces.
#[test]
fn a_move_that_parts_the_body_is_refused_by_name() {
    let b = ribbed();
    let under = facing(&b, -Vec3::Z, 0.);
    for (how, made) in each(&b, under, -10.) {
        assert!(
            matches!(
                &made,
                Err(OffsetError::Local(LocalError::Refused(LocalRefusal::Move(
                    MoveRefusal::Separates { faces }
                )))) if *faces == [under]
            ),
            "{how}: {:?}",
            made.map(|b| b.lumps().count())
        );
    }
}

/// The prism over the corners `at` in the ground plane, from there up to `high`.
fn prism(at: &[[f64; 2]], high: f64) -> Brep {
    let ground = Frame::new(Point3::new(0., 0., 0.), Vec3::Z, Vec3::X).unwrap();
    prism_on(at, &ground, [0., high])
}

/// The prism over the corners `at` in the plane of `on`, between two heights over it.
fn prism_on(at: &[[f64; 2]], on: &Frame, [from, to]: [f64; 2]) -> Brep {
    let corner = |i: usize| Point2::new(at[i % at.len()][0], at[i % at.len()][1]);
    let segments = (0..at.len()).map(|i| Segment::Line {
        start: corner(i),
        end: corner(i + 1),
    });
    run(Proofs::Prove, |cx| {
        let region = Region::new(segments.collect(), vec![], cx.doc.resolution()).unwrap();
        let span = scx_make::Span::new(mm(from), mm(to));
        scx_make::extrude(&region, on, span, cx).unwrap().body
    })
}

/// The same with a bevel of 2 along the block's front, which closes on the way in, so the direct move and the
/// offset are made in steps round that closing (row PF10982). They stop there, at the face that closes, before the
/// rib would be left on nothing; the plain move says that the body parts. No entry gives the pieces.
#[test]
fn a_move_that_parts_the_body_past_a_closing_bevel_is_refused_by_name() {
    let side = Frame::new(Point3::new(0., 0., 0.), Vec3::X, Vec3::Y).unwrap();
    let at = [
        [2., 0.],
        [18., 0.],
        [18., 5.],
        [24., 5.],
        [24., 9.],
        [18., 9.],
        [18., 12.],
        [0., 12.],
        [0., 2.],
    ];
    let b = prism_on(&at, &side, [0., 36.]);
    let under = facing(&b, -Vec3::Z, 0.);
    // Past the bevel and short of the rib's top the body stays whole; the rib keeps its own underside, at 5.
    let kept = 36. * (18. * 6. + 6. * 4.);
    for (how, made) in each(&b, under, -6.) {
        let got = volume(&made.unwrap_or_else(|e| panic!("{how}: {e:?}")));
        assert!((got - kept).abs() < 1e-5, "{how}: {got} for {kept}");
    }
    for (how, made) in each(&b, under, -10.) {
        let named = match &made {
            Err(OffsetError::Local(LocalError::Refused(LocalRefusal::Move(
                MoveRefusal::Separates { faces },
            )))) => *faces == [under],
            Err(OffsetError::Unsupported(OffsetUnsupported::TopologyChanges { faces, .. })) => {
                !how.starts_with("plain") && faces.contains(&under)
            }
            _ => false,
        };
        assert!(
            named,
            "{how}: {:?}",
            made.map(|b| (b.lumps().count(), pieces(&b)))
        );
    }
}

/// The other side of that rule: a rib shorter than the side leaves the wall round it, which is not passed
/// whole. The rib is stock nobody picked and stays, as a post does (ruling D129).
#[test]
fn a_rib_shorter_than_the_side_stays_as_a_piece() {
    let b = with(
        &block([0.; 3], [36., 18., 12.]),
        &[block([6., 18., 5.], [30., 24., 9.])],
    );
    let under = facing(&b, -Vec3::Z, 0.);
    for (how, made) in each(&b, under, -10.) {
        if how.starts_with("plain") {
            continue;
        }
        let made = made.unwrap_or_else(|e| panic!("{how}: {e:?}"));
        assert_eq!(made.lumps().count(), 2, "{how}");
        let got = pieces(&made);
        assert!(
            (got - (36. * 18. * 2. + 24. * 6. * 4.)).abs() < 1e-5,
            "{how}: {got}"
        );
    }
}

/// Every entry refuses `f` of `b` moved out by `d`, on planes and on nets, and names a wall of `walls` that does
/// not close, with `f` and nothing else.
fn refused(b: &Brep, f: FaceId, d: f64, walls: &[FaceId]) {
    let twin = nurbs_twin(b, &[]).unwrap().body;
    for (what, b) in [("planes", b), ("nets", &twin)] {
        for (how, made) in each(b, f, d) {
            let how = how.split(' ').next().unwrap();
            let named = made.as_ref().is_err_and(|e| {
                walls
                    .iter()
                    .any(|&wall| closes_named(e, how, wall, &[wall, f]))
            });
            assert!(named, "{what} {how}: {:?}", made.map(|m| volume(&m)));
        }
    }
}

/// A fold of the top ends inside the wall that is passed whole, after another has closed: the moved face was
/// run on to that wall's plane, a fin past the part's own side, and nothing was said.
#[test]
fn a_wall_passed_whole_that_does_not_close_is_refused_by_name() {
    let plan = prism(
        &[
            [0., 0.],
            [18., 0.],
            [27., -2.],
            [36., -5.],
            [36., 24.],
            [0., 24.],
        ],
        60.,
    );
    let across = Frame::new(Point3::new(0., 0., 0.), -Vec3::Y, Vec3::X).unwrap();
    let valley = prism_on(
        &[[-9., 0.], [45., 0.], [45., 44.], [18., 28.], [-9., 44.]],
        &across,
        [-30., 20.],
    );
    let b = run(Proofs::Prove, |cx| {
        boolean(&plan, &valley, BooleanOp::Intersect, cx)
    })
    .unwrap()
    .body;
    let out = Vec3::new(-1., -3., 0.) * (1. / 10_f64.sqrt());
    let last = facing(&b, out, -21. / 10_f64.sqrt());
    // The slanted wall beside it closes first, and the level one is the next; the direct move names the first.
    let slanted = Vec3::new(-2., -9., 0.) * (1. / 85_f64.sqrt());
    let slanted = facing(&b, slanted, -36. / 85_f64.sqrt());
    refused(&b, last, 9., &[facing(&b, -Vec3::Y, 0.), slanted]);
}

/// The same where the moved wall comes to stand exactly on the far end of a neighbour a fold ends in.
#[test]
fn a_wall_that_lands_on_the_end_of_a_folded_neighbour_is_not_wrong() {
    let plan = prism(
        &[[0., 0.], [18., 0.], [36., -3.], [36., 24.], [0., 24.]],
        60.,
    );
    let across = Frame::new(Point3::new(0., 0., 0.), -Vec3::Y, Vec3::X).unwrap();
    let valley = prism_on(
        &[[-9., 0.], [45., 0.], [45., 45.], [24., 28.], [-9., 45.]],
        &across,
        [-30., 20.],
    );
    let b = run(Proofs::Prove, |cx| {
        boolean(&plan, &valley, BooleanOp::Intersect, cx)
    })
    .unwrap()
    .body;
    let level = facing(&b, -Vec3::Y, 0.);
    let wall = facing(
        &b,
        Vec3::new(-1., -6., 0.) * (1. / 37_f64.sqrt()),
        -18. / 37_f64.sqrt(),
    );
    refused(&b, level, 3., &[wall]);
}

/// A plate 36 x 20 x 10 whose front is level to x = 18 and then comes forward by 3 to x = 36: either
/// wall goes out past the whole of the other, and the front is one face.
#[test]
fn a_wall_goes_out_past_the_whole_of_the_wall_beside_it() {
    let b = prism(
        &[[0., 0.], [18., 0.], [36., -3.], [36., 20.], [0., 20.]],
        10.,
    );
    let level = facing(&b, -Vec3::Y, 0.);
    adds(&b, level, 3., 10. * (36. * 3. - 27.));
    adds(&b, level, 4., 10. * (36. * 4. - 27.));
    // 1 forward at x = 0 and 7 at x = 36
    let out = Vec3::new(-1., -6., 0.) * (1. / 37_f64.sqrt());
    let slanted = facing(&b, out, -18. / 37_f64.sqrt());
    adds(&b, slanted, 24. / 37_f64.sqrt(), 10. * (36. * 4. - 27.));
}

/// Landed level with the underside of a rib that stands out past the block's front, the block's underside
/// joins it on nets too: 24000 and the rib's 10 x 30 x 9 and 20 x 4 x 9 less 1200 x 3, so 23820.
#[test]
fn an_underside_that_lands_level_with_the_ribs_joins_it_on_nets() {
    let rib = block([30., -4., 3.], [50., 30., 12.]);
    let b = with(&block([0.; 3], [40., 30., 20.]), &[rib]);
    let twin = nurbs_twin(&b, &[]).unwrap().body;
    for (how, made) in each(&twin, facing(&b, -Vec3::Z, 0.), -3.) {
        let v = volume(&made.unwrap_or_else(|e| panic!("{how}: {e:?}")));
        assert!((v - 23820.).abs() < 1e-6, "{how}: {v}");
    }
}

/// A block with a rib across its front, and beyond a web a second block whose rib has a front that curls
/// under: a third of a millimetre below the rib's underside the wall ends. With them the two ribs'
/// undersides, both 3 over the undersides of their blocks.
fn two_ribs() -> (Brep, [FaceId; 2]) {
    let first = with(
        &block([0.; 3], [40., 30., 20.]),
        &[block([30., -4., 3.], [50., 30., 12.])],
    );
    let along = Frame::new(Point3::new(80., 0., 0.), Vec3::X, Vec3::Y).unwrap();
    let r = 5_f64.sqrt();
    let round = run(Proofs::Prove, |cx| {
        let axis = Frame::new(Point3::new(80., 32., 5.), Vec3::X, Vec3::Y).unwrap();
        scx_make::cylinder(&axis, mm(r), mm(40.), cx).unwrap().body
    });
    // Of the round, what stands past the rib's front between its two heights over the underside.
    let nose = run(Proofs::Prove, |cx| {
        let slab = block([80., 33., 3.], [120., 40., 7.]);
        boolean(&round, &slab, BooleanOp::Intersect, cx)
    })
    .unwrap()
    .body;
    let rib = prism_on(
        &[[29., 3.], [33., 3.], [33., 7.], [29., 7.]],
        &along,
        [0., 40.],
    );
    let b = with(
        &first,
        &[
            block([80., 0., 0.], [120., 30., 20.]),
            block([39., 5., 14.], [81., 25., 20.]),
            rib,
            nose,
        ],
    );
    let mut under: Vec<FaceId> = b
        .faces()
        .filter(|f| {
            matches!(f.surface(), Surface::Plane(p) if p.frame().z().z.abs() > 0.5
                && (p.frame().origin().z - 3.).abs() < 1e-9)
        })
        .map(scx_brep::Face::id)
        .collect();
    under.sort_by(|a, b_| {
        let x = |f| b.face(f).unwrap().bounding_box().unwrap().min().x;
        x(*a).total_cmp(&x(*b_))
    });
    (b, under.try_into().unwrap())
}

/// The way each entry answers for `picks` of `b` out by `d`, in the order picked, geometry promotion on or off.
fn answers(
    b: &Brep,
    picks: &[FaceId],
    d: f64,
    promote: bool,
) -> Vec<(&'static str, Result<Brep, OffsetError>)> {
    let doc = scx_brep::Document::default();
    let settings = scx_brep::op::Settings::new().with_geometry_promotion_disabled(!promote);
    let run = |f: &dyn Fn(&mut scx_brep::op::Cx<'_>) -> Result<Brep, OffsetError>| {
        let mut scratch = scx_brep::op::Scratch::new();
        let stop = scx_num::budget::Stop::new();
        f(&mut scx_brep::op::Cx::new(
            &doc,
            &settings,
            &mut scratch,
            &stop,
            &scx_brep::op::NoTrace,
        ))
    };
    let asks: Vec<_> = picks.iter().map(|&f| (f, mm(d))).collect();
    let by = Motion::Offset(mm(d));
    vec![
        (
            "move",
            run(&|cx| {
                move_faces(b, picks, by, cx)
                    .map(|m| m.body)
                    .map_err(OffsetError::Local)
            }),
        ),
        (
            "direct",
            run(&|cx| direct::move_faces(b, picks, by, cx).map(|m| m.body)),
        ),
        (
            "offset",
            run(&|cx| offset_faces(b, &asks, Join::Extend, cx).map(|m| m.body)),
        ),
    ]
}

/// The refusal every entry gives for `faces`, where `closes` is the one that does not close: Offset Face says it in
/// its own words, or as the move does on nets it read as planes.
fn closes_named(e: &OffsetError, how: &str, closes: FaceId, faces: &[FaceId]) -> bool {
    use scx_local::{GapCause, ReplaceRefusal};
    match e {
        OffsetError::Local(LocalError::Refused(LocalRefusal::Replace(
            ReplaceRefusal::GapDoesNotClose {
                faces: named,
                cause: GapCause::FaceCloses { face },
            },
        ))) => *face == closes && named == faces,
        OffsetError::Unsupported(OffsetUnsupported::TopologyChanges {
            faces: named,
            cause: Some(scx_offset::TopologyCause::Gap(GapCause::FaceCloses { face })),
        }) => how != "plain" && how != "move" && *face == closes && named == faces,
        _ => false,
    }
}

/// One landing level with the block's underside is made whether or not it is the only edit; a second one that
/// cannot be made is refused by name with it, whichever was picked first, and not excused by the first.
/// With geometry promotion off the nets are not read as planes, and the refusal says so.
#[test]
fn a_landing_that_is_made_does_not_excuse_one_that_is_not() {
    let (b, [good, bad]) = two_ribs();
    let twin = nurbs_twin(&b, &[]).unwrap().body;
    // The wall under the second rib, which closes with the landing.
    let low = |f: &scx_brep::Face<'_>| {
        f.bounding_box()
            .is_some_and(|x| x.min().x > 79. && x.max().z < 3.1)
    };
    let step = |f: &scx_brep::Face<'_>| low(f) && f.bounding_box().unwrap().min().y > 29.9;
    let step = b.faces().find(step).unwrap().id();
    let had = volume(&b);
    for (nets, b) in [(false, &b), (true, &twin)] {
        for promote in [true, false] {
            let what = format!("nets {nets}, promoted {promote}");
            for (how, made) in answers(b, &[good], 3., promote) {
                match made {
                    // 10 x 34 beside the first block and 10 x 4 before it, by 3.
                    Ok(m) => assert!((volume(&m) - had - 1140.).abs() < 1e-6, "{what} {how}"),
                    Err(OffsetError::Local(LocalError::Refused(LocalRefusal::Move(
                        MoveRefusal::PassesAsNet { faces },
                    )))) => assert!(
                        nets && !promote && how != "offset" && faces == [good],
                        "{what} {how}"
                    ),
                    Err(e) => assert!(
                        nets && !promote
                            && how == "offset"
                            && matches!(
                                e,
                                OffsetError::Unsupported(OffsetUnsupported::TopologyChanges { .. })
                            ),
                        "{what} {how}: {e:?}"
                    ),
                }
            }
            for picks in [vec![bad], vec![good, bad], vec![bad, good]] {
                let mut faces = vec![bad, step];
                faces.extend(picks.iter().filter(|&&f| f == good));
                for (how, made) in answers(b, &picks, 3., promote) {
                    let e = made.expect_err(&what);
                    // Offset Face names the round front of planes, and how far the rib could go.
                    let past = matches!(&e, OffsetError::PastSide { face, largest, .. }
                        if *face == bad && (largest.mm() - (5_f64.sqrt() - 2.)).abs() < 1e-9);
                    let named = if how == "offset" && !nets {
                        past
                    } else {
                        closes_named(&e, how, bad, &faces)
                    };
                    assert!(named, "{what} {how} {picks:?}: {e:?}");
                }
            }
        }
    }
}

/// The bar r 10 along `axis` through `at`, 8 either way, with a flat 9.9 from its axis and one 7 from it, a sixth
/// of a turn apart. With it the two flats.
fn bar_with_two_flats(at: Point3, axis: Vec3) -> (Brep, [FaceId; 2]) {
    let x = axis.cross(Vec3::new(0.3, -0.8, 0.5)).normalized().unwrap();
    let y = axis.cross(x.as_vec());
    let foot = Frame::new(at - axis * 8., axis, x.as_vec()).unwrap();
    let way = |deg: f64| {
        let a = deg.to_radians();
        x.as_vec() * scx_num::fmath::cos(a) + y * scx_num::fmath::sin(a)
    };
    run(Proofs::Prove, |cx| {
        let mut b = scx_make::cylinder(&foot, mm(10.), mm(16.), cx)
            .unwrap()
            .body;
        for (deg, far) in [(90., 9.9), (30., 7.)] {
            let n = way(deg);
            let on = Frame::new(at - axis * 10. + n * far + axis.cross(n) * 15., n, axis).unwrap();
            let slab = scx_make::block(&on, [mm(20.), mm(30.), mm(5.)], cx)
                .unwrap()
                .body;
            b = boolean(&b, &slab, BooleanOp::Subtract, cx).unwrap().body;
        }
        let flat = |deg: f64| {
            let of = |f: &scx_brep::Face<'_>| matches!(f.surface(), Surface::Plane(p) if p.frame().z().as_vec().dot(way(deg)).abs() > 0.99999);
            b.faces().find(of).unwrap().id()
        };
        let flats = [flat(90.), flat(30.)];
        (b, flats)
    })
}

/// Whether one moved flat passes another is read over the flat itself, not over its box along the world's axes:
/// the shallow flat ends past the bar, and the answer is one wherever the bar lies. On a turned bar a pad
/// was left standing on it (4604.831805).
#[test]
fn two_flats_of_a_bar_moved_out_give_one_answer_wherever_it_lies() {
    // The shallow flat is gone, the other one 7.2 from the axis.
    let segment = 100. * scx_num::fmath::acos(0.72) - 7.2 * (100_f64 - 7.2 * 7.2).sqrt();
    let want = 16. * (100. * core::f64::consts::PI - segment);
    let far = Point3::new(1234.5, -777.25, 310.);
    let mut plain: Option<BTreeSet<FaceId>> = None;
    for at in [Point3::new(0., 0., 0.), far] {
        for axis in [Vec3::Z, Vec3::new(1., 2., 2.) * (1. / 3.)] {
            let (b, [shallow, deep]) = bar_with_two_flats(at, axis);
            for picks in [[shallow, deep], [deep, shallow]] {
                for (how, made) in answers(&b, &picks, 0.2, true) {
                    match made {
                        Ok(m) => {
                            let got = volume(&m);
                            let right = (got - want).abs() < 1e-5;
                            assert!(how != "offset" && right, "{axis:?} {how}: {got}");
                        }
                        // Offset Face's rule for a flat that ends past the bar, alone too.
                        Err(OffsetError::PastSide { face, largest, .. }) => assert!(
                            how == "offset" && face == shallow && (largest.mm() - 0.1).abs() < 1e-9,
                            "{axis:?} {how}: {largest:?}"
                        ),
                        // The plain move takes no face out that ends off its neighbours: a round has no corner here.
                        Err(OffsetError::Local(LocalError::Refused(LocalRefusal::Replace(
                            scx_local::ReplaceRefusal::GapDoesNotClose {
                                faces,
                                cause: scx_local::GapCause::NoPoint { .. },
                            },
                        )))) => {
                            assert_eq!(how, "move");
                            assert!(faces.contains(&shallow), "{shallow:?} {deep:?}: {faces:?}");
                            let faces: BTreeSet<FaceId> = faces.into_iter().collect();
                            assert_eq!(
                                *plain.get_or_insert_with(|| faces.clone()),
                                faces,
                                "{at:?} {axis:?}"
                            );
                        }
                        Err(e) => panic!("{at:?} {axis:?} {how}: {e:?}"),
                    }
                }
            }
        }
    }
}

/// The small wall leans: run on past the rib's top it cuts the block, or the rib's end. A strip at the height z
/// is 30 + k z wide up to that wall.
#[test]
fn an_underside_goes_in_past_the_top_of_a_rib_over_a_leaning_wall() {
    let across = Frame::new(Point3::new(0., 0., 0.), -Vec3::Y, Vec3::X).unwrap();
    for (k, depths) in [(-1., [10., 11.]), (0.5, [6., 9.])] {
        let section = [
            [0., 0.],
            [30., 0.],
            [30. + 2. * k, 2.],
            [40., 2.],
            [40., 10.],
            [30., 10.],
            [30., 16.],
            [0., 16.],
        ];
        let b = prism_on(&section, &across, [-20., 0.]);
        for t in depths {
            let gone = 20. * (30. * t + k * t * t / 2.);
            adds(&b, facing(&b, -Vec3::Z, 0.), -t, -gone);
        }
    }
}

/// A bevel of 1 along a cap, and beside the cap a notch in the block's side whose roof ends on the bevel, half way
/// in. Past the roof's end and short of the bevel's the tip of the roof would be left in front of the cap's new
/// plane: on nets the moves refuse it by name. On planes the bevel's corner is filled first (PF11454), and every
/// move is the plain cut, past the bevel's end too. Up to the roof's end the cap moves on both.
#[test]
fn a_cap_that_would_leave_the_tip_of_a_notchs_roof_goes_past_it_on_planes_and_is_refused_on_nets() {
    let side = Frame::new(Point3::new(0., 0., 0.), -Vec3::Y, Vec3::X).unwrap();
    let bevelled = [[-10., -10.], [10., -10.], [10., 9.], [9., 10.], [-10., 10.]];
    let whole = prism_on(&bevelled, &side, [-10., 10.]);
    let notch = block([8.5, 5., 7.], [20., 15., 9.5]);
    let b = run(Proofs::Prove, |cx| {
        boolean(&whole, &notch, BooleanOp::Subtract, cx)
    })
    .unwrap()
    .body;
    let cap = facing(&b, Vec3::X, 10.);
    let twin = nurbs_twin(&b, &[]).unwrap().body;
    // The slab less the notch, 5 wide and 2.5 high, and less the bevel, which cuts the notch above 9 - d.
    let short = |d: f64| {
        let (long, roof) = ((1. - d).max(0.), (0.5 - d).max(0.));
        let bevel = 20. * long * long / 2. - 5. * roof * roof / 2.;
        400. * (20. - d) - 12.5 * (1.5 - d) - bevel
    };
    for (what, b) in [("planes", &b), ("nets", &twin)] {
        for (how, made) in each(b, cap, -0.4) {
            let got = volume(&made.unwrap_or_else(|e| panic!("{what} {how}: {e:?}")));
            assert!((got - short(0.4)).abs() < 1e-5, "{what} {how}: {got}");
        }
        for d in [0.6, 0.75, 0.9, 0.999] {
            for (how, made) in each(b, cap, -d) {
                if what == "planes" {
                    let got = volume(&made.unwrap_or_else(|e| panic!("{how} {d}: {e:?}")));
                    assert!((got - short(d)).abs() < 1e-5, "{how} {d}: {got}");
                    continue;
                }
                let named = matches!(
                    &made,
                    Err(OffsetError::Local(LocalError::Refused(LocalRefusal::Move(
                        MoveRefusal::PassesEnd { faces }
                    )))) if *faces == [cap]
                );
                assert!(named, "{what} {how} {d}: {:?}", made.map(|m| volume(&m)));
            }
        }
    }
    for (d, want) in [(1., 7593.75), (1.001, 7593.3625), (1.4, 7438.75)] {
        for (how, made) in each(&b, cap, -d) {
            let got = volume(&made.unwrap_or_else(|e| panic!("{how} {d}: {e:?}")));
            assert!((got - want).abs() < 1e-5, "{how} {d}: {got} for {want}");
        }
    }
}

/// What a roof is called, its height over x, and where it folds.
type Fold<'a> = (&'a str, &'a dyn Fn(f64) -> f64, &'a [f64]);

/// A pocket's side wall moved outwards, where the next wall opens and the roof folds on the way: past the corner,
/// or at the corner and once more. The side of the cut would stand off the fold there. The plain and the
/// direct move refuse it by name, and Offset Face is right or refuses it; short of a fold past the corner every
/// entry moves the wall. So it is for a saved feature.
///
/// A new move stops at the plane of the level roof, which is beside the wall up to the corner: the space it opens is 8 high all
/// along, over the roof that falls and under the one that rises.
#[test]
fn a_wall_out_past_a_fold_of_the_roof_is_refused_by_name() {
    // The pocket is x -10 to 20, y 0 to 6 and to 6 + x / 4 from x = 0 on, z 0 to the roof.
    let plan = [[-10., 0.], [20., 0.], [20., 11.], [0., 6.], [-10., 6.]];
    let plan = prism_on(&plan, &Frame::WORLD, [-5., 25.]);
    let side = Frame::new(Point3::new(0., 0., 0.), -Vec3::Y, Vec3::X).unwrap();
    let stock = block([-20., -10., -10.], [30., 30., 30.]);
    // Right is this much more air: over the roof's height the wall goes out by d less what the next wall opens.
    let more = |roof: &dyn Fn(f64) -> f64, d: f64| {
        let n = 1200;
        let step = 4. * d / f64::from(n);
        let over = (0..n).map(|i| {
            let x = (f64::from(i) + 0.5) * step;
            (d - x / 4.) * roof(x) * step
        });
        10. * d * 8. + over.sum::<f64>()
    };
    let past = |x: f64| 8. - 0.25 * (x - 2.).max(0.);
    let twice = |x: f64| 8. - 0.25 * x + 0.5 * (x - 2.).max(0.);
    let folds: [Fold<'_>; 2] = [
        ("past the corner", &past, &[2.]),
        ("at the corner and past it", &twice, &[0., 2.]),
    ];
    for (what, roof, at) in folds {
        let mut outline = vec![[-15., 0.], [25., 0.], [25., roof(25.)]];
        outline.extend(at.iter().rev().map(|&x| [x, roof(x)]));
        outline.push([-15., 8.]);
        let air = prism_on(&outline, &side, [-30., 10.]);
        let run_on =
            |a: &Brep, b: &Brep, op| run(Proofs::Prove, |cx| boolean(a, b, op, cx)).unwrap().body;
        let air = run_on(&plan, &air, BooleanOp::Intersect);
        let b = run_on(&stock, &air, BooleanOp::Subtract);
        let wall = facing(&b, -Vec3::Y, -6.);
        for d in [0.4, 0.8, 1.7] {
            let want = volume(&b) - more(roof, d);
            // Offset Face has its own way past a fold (row PF11636).
            let stops = volume(&b) - 10. * d * 8. - 8. * 2. * d * d;
            for (how, made) in each(&b, wall, -d) {
                let of = format!("{what} {how} {d}, stopped");
                match made {
                    Ok(made) => {
                        let got = volume(&made);
                        assert!((got - stops).abs() < 1e-6, "{of}: {got} for {stops}");
                    }
                    // Folded at the corner itself, the roof there is read as none that ends beside the wall.
                    Err(e) => assert!(at.len() == 2 && e.to_string().contains("past"), "{of}: {e}"),
                }
            }
            for (how, made) in each_past(&b, wall, -d, PastEnd::AsBefore) {
                if how.starts_with("offset") {
                    continue;
                }
                let of = format!("{what} {how} {d}");
                match made {
                    Ok(made) => {
                        let got = volume(&made);
                        assert!(d < 0.5, "{of}: {got} for {want}");
                        assert!((got - want).abs() < 1e-3, "{of}: {got} for {want}");
                    }
                    Err(e) => {
                        let named = matches!(
                            &e,
                            OffsetError::Local(LocalError::Refused(LocalRefusal::Move(
                                MoveRefusal::PassesEnd { faces }
                            ))) if *faces == [wall]
                        );
                        assert!(named && (d > 0.5 || at.len() == 2), "{of}: {e:?}");
                    }
                }
            }
        }
    }
}
