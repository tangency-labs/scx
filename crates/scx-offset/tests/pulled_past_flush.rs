// Written for solidcorex. Apache-2.0.
//! The end of a post pulled back past the face the post stands on (rows PF7643 and PF7636,
//! Brett's D129): the block is cut only over the end's own footprint. The direct move and the
//! face offset give one body and one history.
//!
//! The block is 20 mm, its middle at the origin. Posts stand 7 out of its bottom, so an end is
//! flush at 7 and through the block at 27.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, Mm, Outcome, PlainCx, WarningKind};
use scx_brep::{Brep, Document, FaceId};
use scx_local::Motion;
use scx_num::fmath::asin;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, direct, offset_faces, offset_faces_with};
use scx_surface::Surface;
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn run<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let d = Document::default();
    let mut p = PlainCx::new();
    f(&mut p.cx(&d))
}

fn block(lo: [f64; 3], hi: [f64; 3]) -> Brep {
    let f = Frame::new(Point3::new(lo[0], lo[1], lo[2]), Vec3::Z, Vec3::X).unwrap();
    let size = [0, 1, 2].map(|i| mm(hi[i] - lo[i]));
    run(|cx| scx_make::block(&f, size, cx)).unwrap().body
}

fn cylinder(at: [f64; 3], r: f64, h: f64) -> Brep {
    let f = Frame::new(Point3::new(at[0], at[1], at[2]), Vec3::Z, Vec3::X).unwrap();
    run(|cx| scx_make::cylinder(&f, mm(r), mm(h), cx))
        .unwrap()
        .body
}

fn both(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    run(|cx| boolean(a, b, op, cx)).unwrap().body
}

/// The block with `posts` on it.
fn with(posts: &[Brep]) -> Brep {
    let start = block([-10.; 3], [10.; 3]);
    posts
        .iter()
        .fold(start, |b, p| both(&b, p, BooleanOp::Union))
}

fn boss() -> Brep {
    block([-3., -3., -17.], [3., 3., -10.])
}

fn side_post() -> Brep {
    block([-18., -6., -17.], [-6., 6., 3.])
}

/// The faces lying at height `z`.
fn at(b: &Brep, z: f64) -> Vec<FaceId> {
    b.faces()
        .filter(|f| {
            f.uses().all(|u| {
                [u.start(), u.end()]
                    .iter()
                    .all(|v| (v.point().z - z).abs() < 1e-9)
            })
        })
        .map(scx_brep::Face::id)
        .collect()
}

/// `b` with the edges on the block's bottom that `foot` takes rounded by 1.
fn footed(b: &Brep, foot: impl Fn(Point3) -> bool) -> Brep {
    let on = |p: Point3| (p.z + 10.).abs() < 1e-9 && foot(p);
    let edges: Vec<_> = b
        .edges()
        .filter(|e| on(e.start().point()) && on(e.end().point()))
        .map(scx_brep::Edge::id)
        .collect();
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(1.)),
        section: Section::Circle,
    };
    let done = run(|cx| blend(b, &[ask], cx)).unwrap().done;
    done.body.compact().0
}

struct Made {
    body: Brep,
    kept: Vec<usize>,
    /// What was used up (row PF7500): after how far, and how many faces. A lump gone whole is
    /// said once, at no distance.
    used: Vec<(Option<f64>, usize)>,
    /// What was passed and left standing (row PF8520): how far over the end.
    left: Vec<f64>,
}

/// The ends `picks` of `b` pulled back by `by` in both operations ([`pulled_to`]), an end
/// flush at the block's bottom.
fn pulled(b: &Brep, picks: &[FaceId], by: f64) -> Made {
    let z = |f: &FaceId| b.face(*f).unwrap().uses().next().unwrap().start().point().z;
    let highest = picks.iter().map(z).fold(f64::NEG_INFINITY, f64::max);
    pulled_to(b, picks, by, -10. - highest)
}

/// The ends `picks` of `b` pulled back by `by` in both operations: one body and history, the
/// full check clean, and the same said of the faces the end passed, each once. The bodies are the same to the bit, ids included, once
/// an end has met a parallel face, `flush` on: both operations then come by one rule. Short of
/// it each has its own route, as before: the ids, surfaces and vertices are the same there too,
/// not the record of every edge beside the end.
fn pulled_to(b: &Brep, picks: &[FaceId], by: f64, flush: f64) -> Made {
    let asks: Vec<_> = picks.iter().map(|&f| (f, mm(-by))).collect();
    let moved = run(|cx| {
        direct::move_faces_with(
            b,
            picks,
            Motion::Offset(mm(-by)),
            scx_local::PastEnd::AsBefore,
            cx,
        )
    })
    .unwrap_or_else(|e| panic!("move by {by}: {e:?}"));
    let offset =
        run(|cx| offset_faces_with(b, &asks, Join::Extend, scx_local::PastEnd::AsBefore, cx))
            .unwrap_or_else(|e| panic!("offset by {by}: {e:?}"));
    near(
        volume(&moved.body),
        volume(&offset.body),
        &format!("move against offset by {by}"),
    );
    if by >= flush {
        assert!(moved.body.same_content(&offset.body), "by {by}");
    }
    assert_eq!(moved.body.faces().len(), offset.body.faces().len());
    let kept = |c: &scx_brep::Changes| -> Vec<usize> {
        picks.iter().map(|&f| c.faces.kept(f).len()).collect()
    };
    assert_eq!(kept(&moved.changes), kept(&offset.changes));
    assert_eq!(moved.warnings(), offset.warnings(), "by {by}");
    let c = run(|cx| scx_check::check(&moved.body, cx, scx_check::Scope::Full)).unwrap();
    assert!(c.list.is_empty(), "by {by}: {:?}", c.list);
    let said = moved.warnings();
    let rounded = b.faces().any(|f| match f.surface() {
        Surface::Torus(_) => true,
        Surface::Cylinder(c) => c.radius() == mm(1.),
        _ => false,
    });
    let mut left = Vec::new();
    let mut used = Vec::new();
    for w in said.iter() {
        match w.kind {
            WarningKind::FaceUsedUp { after, others, .. } => {
                used.push((after.map(Mm::mm), others + 1));
            }
            WarningKind::PieceGone { faces, .. } => used.push((None, faces)),
            WarningKind::LeftStanding { above, .. } => left.push(above.mm()),
            // Past the wall the round at its foot takes over, though the wall run on would leave it standing.
            // That it does is not decided beforehand.
            WarningKind::EndNotDecided if by > 6. && rounded => {}
            _ => panic!("by {by}: {w:?}"),
        }
    }
    used.sort_by(|a, b| a.partial_cmp(b).unwrap());
    Made {
        used,
        left,
        kept: kept(&moved.changes),
        body: moved.body,
    }
}

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        scx_mass::RelAccuracy::new(1e-12).unwrap(),
        &mut scx_brep::op::Scratch::new(),
        &mut scx_num::budget::Budget::unlimited(),
        &scx_num::budget::Stop::new(),
    )
    .unwrap()
    .value
}

fn near(got: f64, want: f64, what: &str) {
    assert!((got - want).abs() < 1e-6, "{what}: {got} for {want}");
}

/// The events of `made` are `want`: each after how far, and how many faces.
fn used(made: &Made, want: &[(f64, usize)], what: &str) {
    assert_eq!(made.used.len(), want.len(), "{what}: {:?}", made.used);
    for (got, want) in made.used.iter().zip(want) {
        assert!(
            got.0.is_some_and(|a| (a - want.0).abs() < 1e-8) && got.1 == want.1,
            "{what}: {got:?} for {want:?}"
        );
    }
}

/// The block's bottom stands over the end, `by - 7` of it, once the end is past it, also where
/// the end came out at the other side.
fn bottom_left(made: &Made, by: f64) {
    let want: Vec<f64> = (by > 7.).then_some(by - 7.).into_iter().collect();
    assert_eq!(made.left.len(), want.len(), "by {by}: {:?}", made.left);
    let near = |(a, b): (&f64, &f64)| (a - b).abs() < 1e-8;
    assert!(made.left.iter().zip(&want).all(near), "by {by}");
}

/// Beside the block: 48 of the end's 144 mm2 is under it. The outer part of the post ends at
/// 20. Exactly flush was refused by the offset (PF7636). The wall under the block is used up at 7,
/// the other three and the far end at 20.
#[test]
fn a_post_beside_the_block_cuts_a_step() {
    let b = with(&[side_post()]);
    let end = at(&b, -17.);
    for (by, v) in [
        (6.99, 9249.44),
        (7., 9248.),
        (7.01, 9246.56),
        (13., 8384.),
        (20., 7376.),
        (21., 7328.),
        (27., 7040.),
        (28., 7040.),
    ] {
        let made = pulled(&b, &end, by);
        near(volume(&made.body), v, &format!("by {by}"));
        assert_eq!(made.kept, [usize::from(by < 27.)], "by {by}");
        let want = [(7., 1), (20., 4)];
        let passed = usize::from(by >= 7.) + usize::from(by >= 20.);
        used(&made, &want[..passed], &format!("by {by}"));
        bottom_left(&made, by);
    }
}

/// Under the middle: a pocket of the end's 36 mm2, and at 27 a hole through the block, the
/// end gone. The boss's four walls are used up at 7, in one event.
#[test]
fn a_boss_under_the_block_cuts_a_pocket() {
    let b = with(&[boss()]);
    let end = at(&b, -17.);
    for (by, v, faces) in [
        (6.99, 8000.36, 11),
        (7., 8000., 6),
        (7.01, 7999.64, 11),
        (13., 7784., 11),
        (26., 7316., 11),
        (27., 7280., 10),
        (28., 7280., 10),
    ] {
        let made = pulled(&b, &end, by);
        near(volume(&made.body), v, &format!("by {by}"));
        assert_eq!(made.body.faces().len(), faces, "by {by}");
        assert_eq!(made.kept, [usize::from(by < 27.)], "by {by}");
        let want = [(7., 4)];
        used(&made, &want[..usize::from(by >= 7.)], &format!("by {by}"));
        bottom_left(&made, by);
    }
}

/// Holes: one in the block above the boss (radius 2, its floor 12 above the end), one through
/// the boss and the block (radius 1), and one through the boss alone, behind which the block
/// is not picked and stays as a pin in the pocket.
#[test]
fn holes_in_the_way_are_respected() {
    let whole = with(&[boss()]);
    let cut =
        |r: f64, z: f64, h: f64| both(&whole, &cylinder([0., 0., z], r, h), BooleanOp::Subtract);
    let above = |by: f64| 8000. - 60. * PI - 36. * (by - 7.) + 4. * PI * (by - 12.).max(0.);
    let through = |by: f64| 8000. - 20. * PI - (36. - PI) * (by - 7.);
    let alone = |by: f64| 8000. - (36. - PI) * (by - 7.);
    for by in [7., 7.01, 13., 20.] {
        for (b, want) in [
            (cut(2., -5., 20.), above(by)),
            (cut(1., -20., 40.), through(by)),
            (cut(1., -20., 10.), alone(by)),
        ] {
            let made = pulled(&b, &at(&b, -17.), by);
            near(volume(&made.body), want, &format!("by {by}"));
        }
    }
}

/// A round post and a round boss, their walls one face each. The segment of the post under
/// the block is 36 acos(1/3) - 2 sqrt 32.
#[test]
fn round_posts_cut_round_pockets() {
    let b = with(&[cylinder([0., 0., -17.], 3., 7.)]);
    for by in [7., 7.01, 13., 27.] {
        let made = pulled(&b, &at(&b, -17.), by);
        near(
            volume(&made.body),
            8000. - 9. * PI * (by - 7.),
            &format!("boss by {by}"),
        );
    }
    let b = with(&[cylinder([-12., 0., -17.], 6., 20.)]);
    let segment = 36. * scx_num::fmath::acos(1. / 3.) - 2. * 32_f64.sqrt();
    for by in [7., 7.01, 13., 20., 21.] {
        let made = pulled(&b, &at(&b, -17.), by);
        let out = (36. * PI - segment) * (20. - by).max(0.);
        near(
            volume(&made.body),
            8000. - segment * (by - 7.) + out,
            &format!("post by {by}"),
        );
    }
}

/// Two ends picked, one 7 and one 5 out: each cuts its own 24 mm2 from its own flush, and in
/// either order. The four walls of each are used up at its own flush, said apart.
#[test]
fn two_ends_each_cut_their_own_area() {
    for far in [-17., -15.] {
        let b = with(&[
            block([-7., -3., -17.], [-3., 3., -10.]),
            block([3., -3., far], [7., 3., -10.]),
        ]);
        let mut picks = at(&b, -17.);
        picks.extend(at(&b, -15.));
        assert_eq!(picks.len(), 2);
        for by in [6., 7., 7.01, 13.] {
            let want = 8000. + 24. * (7. - by) + 24. * (-10. - far - by);
            let made = pulled(&b, &picks, by);
            near(volume(&made.body), want, &format!("{far} by {by}"));
            let mut walls = vec![(-10. - far, 4), (7., 4)];
            walls.retain(|w| by >= w.0);
            used(&made, &walls, &format!("{far} by {by}"));
            picks.reverse();
            let again = pulled(&b, &picks, by);
            assert_eq!(again.used, made.used, "{far} by {by}, reversed");
            near(
                volume(&again.body),
                want,
                &format!("{far} by {by}, reversed"),
            );
        }
    }
}

/// The boss's side x = 3 leans in to x = 2 at its end: 2 + t / 7 at a depth t behind the end's
/// start. The wall runs on into the block, so the pocket is as wide as the end is where it
/// stops: 6 (5 (T - 7) + (T^2 - 49) / 14) is cut.
#[test]
fn a_leaning_side_runs_on_into_the_pocket() {
    let k = 50_f64.sqrt();
    let along = Vec3::new(1. / k, 0., 7. / k);
    let f = Frame::new(
        Point3::new(2., 20., -17.) - along * 5.,
        Vec3::new(7. / k, 0., -1. / k),
        along,
    )
    .unwrap();
    let blade = run(|cx| scx_make::block(&f, [mm(30.), mm(40.), mm(30.)], cx))
        .unwrap()
        .body;
    let b = with(&[both(&boss(), &blade, BooleanOp::Subtract)]);
    let end = at(&b, -17.);
    for by in [7., 7.01, 13., 20.] {
        let made = run(|cx| direct::move_faces(&b, &end, Motion::Offset(mm(-by)), cx)).unwrap();
        let offset = run(|cx| offset_faces(&b, &[(end[0], mm(-by))], Join::Extend, cx)).unwrap();
        assert_eq!(made.body.content_hash(), offset.body.content_hash());
        assert_eq!(made.changes.faces.kept(end[0]).len(), 1);
        let want = 8000. - 6. * (5. * (by - 7.) + (by * by - 49.) / 14.);
        near(volume(&made.body), want, &format!("by {by}"));
        // Flush, the post's four sides are gone, and that is said once (row PF7500). Past it
        // the pocket's walls are the post's, run on: none is used up.
        assert_eq!(made.warnings(), offset.warnings(), "by {by}");
        // The block's bottom stands over the pocket (row PF8520).
        let left = |w: &&scx_brep::op::Warning| {
            matches!(w.kind, WarningKind::LeftStanding { above, .. }
                if (above.mm() - (by - 7.)).abs() < 1e-8)
        };
        let said = made.warnings();
        assert_eq!(said.iter().filter(left).count(), usize::from(by > 7.));
        let sides = said.iter().filter(|w| !left(w)).map(|w| match w.kind {
            WarningKind::FaceUsedUp {
                after: Some(after),
                others,
                ..
            } if (after.mm() - 7.).abs() < 1e-8 => others + 1,
            _ => panic!("by {by}: {w:?}"),
        });
        let want = if by > 7. { vec![] } else { vec![4] };
        assert_eq!(sides.collect::<Vec<_>>(), want, "by {by}");
    }
}

/// The foot rounded 1. From 6 the end widens over the round; from flush on it is the post's own
/// footprint again. By hand, at the height h from the block's bottom: the ball of radius 1 has
/// its centre at the height 1, so its section there has the radius r = sqrt(1 - (1 - h)^2) =
/// sqrt(2 h - h^2). Along a wall the centre is 1 off it, and the round reaches w = 1 - r out.
/// Round a corner of the square the ball stays on the corner's upright edge, its centre 1 off
/// it all through the quarter turn, so the stock there is the quarter disc of radius w about
/// that edge. The section is 36 + 4 (6 w) + 4 (PI w^2 / 4), and what stands below the block is
/// its integral from 0 to h = 7 - by.
#[test]
fn a_round_at_the_foot_goes_with_the_post() {
    // the integrals of the width w and of w^2 from 0 to h
    let widths = |h: f64| {
        let u = 1. - h;
        let s = 0.5 * (PI / 2. - u * (1. - u * u).sqrt() - asin(u));
        (h - s, h - 2. * s + h * h - h * h * h / 3.)
    };
    let square = with(&[boss()]);
    let square = footed(&square, |p| p.x.abs() < 4. && p.y.abs() < 4.);
    let round = with(&[cylinder([0., 0., -17.], 3., 7.)]);
    let round = footed(&round, |p| p.x.abs() < 4. && p.y.abs() < 4.);
    for by in [6.5, 6.99, 7., 7.01, 13.] {
        let h = 7_f64 - by;
        let (w, ww) = widths(h.max(0.));
        let made = pulled(&square, &at(&square, -17.), by);
        near(
            volume(&made.body),
            8000. + 36. * h + 24. * w + PI * ww,
            &format!("square by {by}"),
        );
        let made = pulled(&round, &at(&round, -17.), by);
        near(
            volume(&made.body),
            8000. + PI * (9. * h + 6. * w + ww),
            &format!("round by {by}"),
        );
    }
    // Beside the block the round is on the one edge inside its outline.
    let side = footed(&with(&[side_post()]), |p| (p.x + 6.).abs() < 1e-9);
    for by in [7., 7.01, 13.] {
        let made = pulled(&side, &at(&side, -17.), by);
        near(
            volume(&made.body),
            9248. - 144. * (by - 7.),
            &format!("side by {by}"),
        );
    }
}

/// Every face held as a NURBS net.
#[test]
fn a_post_of_nets_is_read_as_its_planes() {
    for (post, base, area) in [(side_post(), 9248., 144.), (boss(), 8000., 36.)] {
        let b = scx_bodyq::nurbs_twin(&with(&[post]), &[]).unwrap().body;
        for by in [7., 7.01, 13.] {
            let made = pulled(&b, &at(&b, -17.), by);
            near(
                volume(&made.body),
                base - area * (by - 7.),
                &format!("by {by}"),
            );
        }
    }
}

/// A pull that goes on from an earlier one's body gives the body of the whole pull. The boss's
/// end is a pocket's floor by then, whose walls reach no face ahead: taken on through the
/// block's top the offset opens it and the direct move refuses, as for any blind pocket, so the
/// boss stops short of 27 here. At 20 the post's three walls outside the block and its far end are
/// used up, as in one pull: the step's sides, on the same planes, face the other way. The
/// pocket's walls run on (row PF7500).
#[test]
fn a_second_pull_goes_on_from_the_first() {
    for (post, area, outer) in [(boss(), 36., 0.), (side_post(), 48., 96.)] {
        let b = with(&[post]);
        let far = if outer > 0. { 20. } else { f64::INFINITY };
        for first in [7.01, 13.] {
            let half = pulled(&b, &at(&b, -17.), first).body.compact().0;
            for by in [19.5_f64, 20., 21., 27., 28.] {
                if by >= 27. && outer == 0. {
                    continue;
                }
                let made = pulled_to(&half, &at(&half, first - 17.), by - first, far - first);
                let want = 8000. - area * (by.min(27.) - 7.) + outer * (20. - by).max(0.);
                near(volume(&made.body), want, &format!("by {first}, to {by}"));
                let gone = [(20. - first, 4)];
                let gone = &gone[..usize::from(outer > 0. && by >= 20.)];
                used(&made, gone, &format!("by {first}, to {by}"));
                assert_eq!(made.kept, [usize::from(by < 27.)]);
            }
        }
    }
}

/// The foot of an L, 5 thick, its top pushed down to its bottom and past it: the foot goes, the
/// upright 5 x 20 x 20 stays. The foot's end wall is used up at 5 (row PF7500); its sides and its
/// bottom are the upright's too.
#[test]
fn a_foot_pushed_through_leaves_the_upright() {
    let foot = block([0., 0., 0.], [30., 20., 5.]);
    let upright = block([-5., 0., 0.], [0., 20., 20.]);
    let b = both(&foot, &upright, BooleanOp::Union);
    let top: Vec<_> = at(&b, 5.);
    for (by, v, kept) in [(4.99, 2006., 1), (5., 2000., 0), (6., 2000., 0)] {
        let made = pulled_to(&b, &top, by, 5.);
        near(volume(&made.body), v, &format!("by {by}"));
        assert_eq!(made.kept, [kept], "by {by}");
        used(
            &made,
            &[(5., 1)][..usize::from(by >= 5.)],
            &format!("by {by}"),
        );
    }
}

/// The end and the block's bottom each on a plane facing out of the stock and into it (a face
/// cut by a tool keeps the tool's plane), and the end asked for by a plane facing either way.
#[test]
fn the_planes_may_face_either_way() {
    let faces_out = |b: &Brep, z: f64| {
        let [id] = at(b, z)[..] else { panic!() };
        let f = b.face(id).unwrap();
        let Surface::Plane(p) = f.surface() else {
            panic!()
        };
        (id, p.frame().z().as_vec().z < 0.)
    };
    for (x, wide, area, outer) in [(-3., 6., 36., 0.), (-18., 12., 48., 96.)] {
        let post = |lo: f64| {
            let top = if outer > 0. { 3. } else { -10. };
            block([x, -wide / 2., lo], [x + wide, wide / 2., top])
        };
        let mut seen = std::collections::BTreeSet::new();
        for cut_end in [false, true] {
            for cut_bottom in [false, true] {
                let lo = if cut_end { -19. } else { -17. };
                let mut b = if cut_bottom {
                    let thick = both(
                        &block([-10., -10., -14.], [10.; 3]),
                        &post(lo),
                        BooleanOp::Union,
                    );
                    let around = both(
                        &block([-11., -11., -15.], [11., 11., -10.]),
                        &block([x, -wide / 2., -16.], [x + wide, wide / 2., -9.]),
                        BooleanOp::Subtract,
                    );
                    both(&thick, &around, BooleanOp::Subtract)
                } else {
                    with(&[post(lo)])
                };
                if cut_end {
                    let off = block([-30., -30., -25.], [30., 30., -17.]);
                    b = both(&b, &off, BooleanOp::Subtract);
                }
                let (end, end_out) = faces_out(&b, -17.);
                let (_, bottom_out) = faces_out(&b, -10.);
                seen.insert((end_out, bottom_out));
                for by in [6.99_f64, 7., 7.01, 13., 20., 21., 27.] {
                    let want = 8000. - area * (by - 7.) + outer * (20. - by).max(0.);
                    let what = format!("{x} {cut_end} {cut_bottom} by {by}");
                    near(volume(&pulled(&b, &[end], by).body), want, &what);
                    for up in [Vec3::Z, -Vec3::Z] {
                        let f = Frame::new(Point3::new(0., 0., by - 17.), up, Vec3::X).unwrap();
                        let to = Surface::Plane(scx_surface::Plane::new(f));
                        let made = run(|cx| direct::replace_faces(&b, &[(end, to)], cx)).unwrap();
                        near(volume(&made.body), want, &what);
                    }
                }
            }
        }
        assert_eq!(seen.len(), 4, "each plane both ways: {seen:?}");
    }
}

/// `parts` made one body.
fn all(parts: &[Brep]) -> Brep {
    let (first, rest) = parts.split_first().unwrap();
    rest.iter()
        .fold(first.clone(), |b, p| both(&b, p, BooleanOp::Union))
}

/// The one face at height `z` with every corner at `x` or past it.
fn shelf(b: &Brep, z: f64, x: f64) -> FaceId {
    let found: Vec<_> = at(b, z)
        .into_iter()
        .filter(|&f| {
            let face = b.face(f).unwrap();
            face.uses().all(|u| u.start().point().x > x - 1e-9)
        })
        .collect();
    let [one] = found[..] else {
        panic!("{found:?}")
    };
    one
}

/// A shelf nobody picked, off to the side at the very level the pull ends on and facing as the
/// end does. Whether the end is gone, and which face it is now, is read off its own footprint:
/// the shelf a little higher or lower changes nothing.
#[test]
fn a_shelf_off_to_the_side_does_not_decide() {
    for (post, by, v, kept) in [
        (side_post(), 28., 7040., 0),
        (boss(), 28., 7280., 0),
        (side_post(), 13., 8384., 1),
        (boss(), 13., 7784., 1),
    ] {
        for off in [0., 0.01, -0.01, 1e-3] {
            let z = by - 17. + off;
            let b = all(&[
                with(core::slice::from_ref(&post)),
                block([10., -10., -10.], [20., 10., 25.]),
                block([20., -10., z], [30., 10., 25.]),
            ]);
            let ledge = shelf(&b, z, 20.);
            let end = at(&b, -17.);
            let made = pulled(&b, &end, by);
            let what = format!("by {by}, shelf {off} off");
            near(volume(&made.body), v + 7000. + 200. * (25. - z), &what);
            assert_eq!(made.kept, [kept], "{what}");
            let done = run(|cx| direct::move_faces(&b, &end, Motion::Offset(mm(-by)), cx)).unwrap();
            assert_eq!(done.changes.faces.kept(ledge), [ledge], "{what}");
            assert!(!done.changes.faces.kept(end[0]).contains(&ledge), "{what}");
        }
    }
}

/// An arm over the block, joined to it at the side, with a pin of radius 1 hanging from it to 6
/// above the block's top, in line with the boss. A pull to the pin's level stops on the pin,
/// and past it cuts the pin: it is stock of the one lump under the footprint. With a hole of
/// radius 2 down the boss the pin is not under it, and the end is gone.
#[test]
fn a_hole_in_the_end_is_not_its_footprint() {
    let b = all(&[
        with(&[boss()]),
        block([10., -10., -10.], [14., 10., 24.]),
        block([-1.5, -1.5, 20.], [10., 1.5, 24.]),
        cylinder([0., 0., 16.], 1., 4.),
    ]);
    let holed = both(&b, &cylinder([0., 0., -20.], 2., 31.), BooleanOp::Subtract);
    let whole = 7280. + 2720. + 138. + 4. * PI;
    for (by, cut) in [(32.99, 0.), (33., 0.), (33.01, 0.01), (35., 2.)] {
        let made = pulled(&b, &at(&b, -17.), by);
        near(volume(&made.body), whole - PI * cut, &format!("by {by}"));
        assert_eq!(made.kept, [usize::from(by >= 33.)], "by {by}");
        let made = pulled(&holed, &at(&holed, -17.), by);
        near(volume(&made.body), whole, &format!("holed by {by}"));
        assert_eq!(made.kept, [0], "holed by {by}");
    }
}

/// Another lump in line with the column, past its far end or in a gap of its own lump, was not
/// picked: it stays whole, its faces too. An arm of the end's own lump past it is cut.
#[test]
fn another_lump_in_the_way_stays() {
    let other = block([-4., -4., 12.], [4., 4., 18.]);
    let over = [
        block([10., -10., -10.], [14., 10., 24.]),
        block([-10., -10., 20.], [10., 10., 24.]),
    ];
    for (post, area, outer) in [(boss(), 36., 0.), (side_post(), 48., 96.)] {
        for armed in [false, true] {
            let mut parts = vec![with(core::slice::from_ref(&post))];
            if armed {
                parts.extend(over.clone());
            }
            parts.push(other.clone());
            let b = all(&parts);
            assert_eq!(b.lumps().count(), 2);
            let theirs = [at(&b, 12.), at(&b, 18.)].concat();
            assert_eq!(theirs.len(), 2);
            let end = at(&b, -17.);
            for by in [13., 28., 29., 31., 35., 36., 39.] {
                let into: f64 = if armed { f64::max(by - 37., 0.) } else { 0. };
                let more = if armed { 2720. + 1600. } else { 0. };
                let want = 8000. + 384. + more - area * (by.min(27.) - 7. + into)
                    + outer * f64::max(20. - by, 0.);
                let what = format!("by {by}, armed {armed}");
                let made = pulled(&b, &end, by);
                near(volume(&made.body), want, &what);
                assert_eq!(made.body.lumps().count(), 2, "{what}");
                assert_eq!(made.kept, [usize::from(by < 27. || into > 0.)], "{what}");
                let done =
                    run(|cx| direct::move_faces(&b, &end, Motion::Offset(mm(-by)), cx)).unwrap();
                for &f in &theirs {
                    assert_eq!(done.changes.faces.kept(f), [f], "{what}");
                }
            }
        }
    }
}

/// A block pushed through itself leaves nothing of it, which alone is no body. Another lump,
/// beside it or in the way, is what is left, whole: 4 x 4 x 4.
#[test]
fn a_block_pushed_through_itself_leaves_another_lump_whole() {
    let alone = block([-10.; 3], [10.; 3]);
    for lo in [[20., 0., 0.], [-2., -2., 12.]] {
        let far = block(lo, [lo[0] + 4., lo[1] + 4., lo[2] + 4.]);
        let b = both(&alone, &far, BooleanOp::Union);
        assert_eq!(b.lumps().count(), 2);
        for by in [20., 21., 24., 30.] {
            let end = at(&alone, -10.);
            let moved = run(|cx| direct::move_faces(&alone, &end, Motion::Offset(mm(-by)), cx));
            assert!(
                moved.is_err(),
                "move by {by}: {:?}",
                moved.map(|d| volume(&d.body))
            );
            let asks = [(end[0], mm(-by))];
            let offset = run(|cx| offset_faces(&alone, &asks, Join::Extend, cx));
            assert!(
                offset.is_err(),
                "offset by {by}: {:?}",
                offset.map(|d| volume(&d.body))
            );
            let made = pulled_to(&b, &at(&b, -10.), by, 20.);
            near(volume(&made.body), 64., &format!("{lo:?} by {by}"));
            assert_eq!(made.body.faces().len(), 6, "{lo:?} by {by}");
            assert_eq!(made.kept, [0], "{lo:?} by {by}");
            assert_eq!(made.used, [(None, 6)], "{lo:?} by {by}");
        }
        let made = pulled_to(&b, &at(&b, -10.), 19., 20.);
        near(volume(&made.body), 464., &format!("{lo:?} by 19"));
        used(&made, &[], &format!("{lo:?} by 19"));
    }
}

/// The boss with its foot rounded and another lump over the block. The pull past the foot cuts
/// twice, and the second cut keeps to the end's lump too, the end gone by then or not.
#[test]
fn a_rounded_foot_keeps_to_its_lump() {
    let other = block([-4., -4., 12.], [4., 4., 18.]);
    let b = footed(&all(&[with(&[boss()]), other]), |p| {
        p.x.abs() < 4. && p.y.abs() < 4.
    });
    assert_eq!(b.lumps().count(), 2);
    for by in [7.01, 13., 28., 35.] {
        let made = pulled(&b, &at(&b, -17.), by);
        let want = 8384. - 36. * (f64::min(by, 27.) - 7.);
        near(volume(&made.body), want, &format!("by {by}"));
        assert_eq!(made.kept, [usize::from(by < 27.)], "by {by}");
    }
}

/// The profile `(radius, height)` turned about the z axis.
fn turned(profile: &[[f64; 2]]) -> Brep {
    let f = Frame::new(Point3::ORIGIN, -Vec3::Y, Vec3::X).unwrap();
    let points = profile.iter().map(|&[r, z]| Point2::new(r, z));
    let sides = points
        .clone()
        .zip(points.cycle().skip(1))
        .map(|(p, q)| scx_planar::Segment::line(p, q))
        .collect();
    run(|cx| {
        let region = scx_planar::Region::new(sides, Vec::new(), cx.doc.resolution()).unwrap();
        scx_make::revolve(&region, &f, scx_make::Turn::Full, cx)
    })
    .unwrap()
    .body
}

/// A stud of radius 5 stands 10 out of a plate of radius 20, 5 thick. Its end has a chamfer of
/// a half (row PF7789). Once the end is past the chamfer the stud is the sharp one: the plate
/// keeps its `2000 PI` and loses `25 PI` for each mm the end is past flush, 5 at the most.
/// The chamfer is used up after its own half, the stud's wall at flush (row PF7500).
#[test]
fn a_chamfered_studs_end_pulls_back_as_the_sharp_one_does() {
    let plate = [[0., 0.], [20., 0.], [20., 5.], [5., 5.]];
    let stud = turned(&[&plate[..], &[[5., 15.], [0., 15.]]].concat());
    let blunt = turned(&[&plate[..], &[[5., 14.5], [4.5, 15.], [0., 15.]]].concat());
    for (by, v) in [
        (6., 2100. * PI),
        (10., 2000. * PI),
        (10.01, 1999.75 * PI),
        (11., 1975. * PI),
        (15., 1875. * PI),
        (16., 1875. * PI),
    ] {
        for b in [&stud, &blunt] {
            let made = pulled_to(b, &at(b, 15.), by, 10.);
            near(volume(&made.body), v, &format!("the stud's end by {by}"));
            assert_eq!(made.kept[0], usize::from(by < 15.), "{by}");
            let mut want = vec![(0.5, 1), (10., 1)];
            want.truncate(1 + usize::from(by >= 10.));
            let sharp = b.faces().len() == stud.faces().len();
            used(&made, &want[usize::from(sharp)..], &format!("by {by}"));
        }
    }
}
