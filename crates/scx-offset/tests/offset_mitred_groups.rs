// Written for solidcorex. Apache-2.0.
//! `offset_faces` with mitred rounds (row `PF1381`, the pin's `offset_faces.rs` mitred groups):
//! rounds that meet each other at their ends come off together and are made again on the moved
//! body, even those that do not lie on a moved face.
//!
//! Ported from the pin's `issue_1060_offset_mitred_rounded_box_top`,
//! `issue_1060_offset_mitred_moved_down` and `issue_2020_offset_mitred_below_depth` (a 40 x 30
//! x 10 box, its four top edges rounded r 3, the top moved), each held to the closed form; plus
//! an open mitred pair on a 10 cube (two top edges rounded r 2 meeting at a sharp vertical
//! edge), the pin probed at 303f928276: it builds every move, at the closed form
//! `W D H - (1 - pi/4) r^2 (L1 + L2) + (5/3 - pi/2) r^3`. Three rounds at a corner (a
//! ball) follow the moved top too (row `PF7800`), where the pin refuses.
//!
//! Rounds that meet asked together (row `PF9762`): each goes back at its own new radius, mitred
//! or in a ball again. The pin (0b976da3bc) builds the pairs and the chain at these volumes and
//! refuses the ball corner.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;
use std::collections::BTreeSet;

use scx_blend::{BlendAsk, Size as AskSize, blend};
use scx_brep::op::{Cx, Done, NoTrace, NotHonoured, PlainCx, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::fmath::{asin, cos, sin};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_offset::{BlendWhy, Join, OffsetError, OffsetUnsupported, offset_faces};
use scx_surface::Surface;
use scx_surface::blend::Section;

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The edge whose middle is `q`.
fn edge(b: &Brep, q: Point3) -> EdgeId {
    b.edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                (curve.point(interval.mid()) - q).length() < 1e-9
            }
            EdgeShape::Collapsed => false,
        })
        .unwrap()
        .id()
}

/// The plane face square to axis `axis` (0, 1, 2) at `at`.
fn plane(b: &Brep, axis: usize, at: f64) -> FaceId {
    b.faces()
        .find(|f| match f.surface() {
            Surface::Plane(s) => {
                let (n, o) = (s.frame().z().as_vec(), s.frame().origin());
                [n.x, n.y, n.z][axis].abs() > 1.0 - 1e-12
                    && ([o.x, o.y, o.z][axis] - at).abs() < 1e-9
            }
            _ => false,
        })
        .unwrap()
        .id()
}

/// A block of `size` at the origin with the edges through `mids` rounded at `r` (one ask).
fn rounded(size: [f64; 3], mids: &[Point3], r: f64) -> Brep {
    let body = scx_make::block(
        &Frame::WORLD,
        size.map(Length::from_mm),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    let ask = BlendAsk {
        edges: mids.iter().map(|&q| edge(&body, q)).collect(),
        size: AskSize::Radius(Length::from_mm(r)),
        section: Section::Circle,
    };
    with_cx(|cx| blend(&body, &[ask], cx)).unwrap().done.body
}

/// `face` moved by `d`: checked as a solid, its volume and face count.
fn moved(b: &Brep, face: FaceId, d: f64) -> (f64, usize) {
    let done = with_cx(|cx| offset_faces(b, &[(face, Length::from_mm(d))], Join::Extend, cx))
        .unwrap_or_else(|e| panic!("d {d}: {e:?}"));
    let class = with_cx(|cx| {
        scx_check::check(&done.body, cx, Scope::Import)
            .unwrap()
            .class
    });
    assert_eq!(class, Class::Solid, "d {d}");
    (vol(&done.body), done.body.faces().count())
}

fn close(v: f64, want: f64, what: &str) {
    assert!((v - want).abs() <= 1e-9 * want, "{what}: {v} != {want}");
}

/// The pin's rig 4492 box: 40 x 30 x 10, its four top edges rounded r 3.
fn rounded_top() -> Brep {
    let p = Point3::new;
    rounded(
        [40.0, 30.0, 10.0],
        &[
            p(20.0, 0.0, 10.0),
            p(20.0, 30.0, 10.0),
            p(0.0, 15.0, 10.0),
            p(40.0, 15.0, 10.0),
        ],
        3.0,
    )
}

/// The rounded top box with its top moved by `d` (the pin's #2020 closed form): each section
/// at height `z` is the 34 x 24 top moved out by `w(z) = sqrt(9 - (z - axis)^2)`, 3 below the
/// rounds' axis, its corners mitred.
fn rounded_top_moved(d: f64) -> f64 {
    let top = 10.0 + d;
    let axis = top - 3.0;
    let below = axis.max(0.0);
    let (u0, u1) = (below - axis, top - axis);
    let w = |u: f64| 0.5 * (u * (9.0 - u * u).max(0.0).sqrt() + 9.0 * asin(u / 3.0));
    let w2 = |u: f64| 9.0 * u - u * u * u / 3.0;
    40.0 * 30.0 * below + 816.0 * (u1 - u0) + 116.0 * (w(u1) - w(u0)) + 4.0 * (w2(u1) - w2(u0))
}

/// #1060: the top raised 19 and lowered 6, the four rounds following it (10 faces), at the box
/// less each top edge's spandrel plus what two spandrels share at each corner.
#[test]
fn mitred_rounds_follow_the_moved_top() {
    let b = rounded_top();
    let top = plane(&b, 2, 10.0);
    let r = 3.0_f64;
    for d in [19.0, -6.0] {
        let want = 40.0 * 30.0 * (10.0 + d) - (1.0 - PI / 4.0) * r * r * 140.0
            + 4.0 * (5.0 / 3.0 - PI / 2.0) * r * r * r;
        let (v, faces) = moved(&b, top, d);
        assert_eq!(faces, 10, "d {d}");
        close(v, want, &format!("d {d}"));
        close(v, rounded_top_moved(d), &format!("d {d} (#2020 form)"));
    }
}

/// #2020: the top moved below the rounds' depth, the rounds meeting the floor (6 faces).
#[test]
fn mitred_rounds_follow_the_top_below_their_depth() {
    let b = rounded_top();
    let top = plane(&b, 2, 10.0);
    for d in [-7.5, -8.0, -9.0, -9.5] {
        let (v, faces) = moved(&b, top, d);
        assert_eq!(faces, 6, "d {d}");
        close(v, rounded_top_moved(d), &format!("d {d}"));
    }
}

/// Two top rounds of a 10 cube meeting in a mitre over a sharp vertical edge: the pair comes
/// off whole and is made again on the moved body, whether the moved face carries both rounds
/// (the top) or one (the right side), as the pin's mitred group does.
#[test]
fn an_open_mitred_pair_is_made_again_on_the_moved_body() {
    let p = Point3::new;
    let b = rounded([10.0; 3], &[p(5.0, 0.0, 10.0), p(10.0, 5.0, 10.0)], 2.0);
    let r = 2.0_f64;
    let form = |w: f64, h: f64, l: f64| {
        w * 10.0 * h - (1.0 - PI / 4.0) * r * r * l + (5.0 / 3.0 - PI / 2.0) * r * r * r
    };
    let (top, right) = (plane(&b, 2, 10.0), plane(&b, 0, 10.0));
    for d in [2.0, -2.0] {
        let (v, faces) = moved(&b, top, d);
        assert_eq!(faces, 8, "top d {d}");
        close(v, form(10.0, 10.0 + d, 20.0), &format!("top d {d}"));
        let (v, faces) = moved(&b, right, d);
        assert_eq!(faces, 8, "right d {d}");
        close(v, form(10.0 + d, 10.0, 20.0 + d), &format!("right d {d}"));
    }
}

/// Three rounds at a corner meet in a ball. The moved top takes its two rounds and the ball with it
/// (row PF7800): the body grows by its section below the ball, the square less the upright round's
/// corner, times the move. The pin refuses both moves (c72e97cac7: the blend "could not be taken off").
#[test]
fn three_rounds_at_a_corner_follow_the_moved_top() {
    let p = Point3::new;
    let b = rounded(
        [10.0; 3],
        &[p(5.0, 0.0, 10.0), p(10.0, 5.0, 10.0), p(10.0, 0.0, 5.0)],
        2.0,
    );
    let (top, n) = (plane(&b, 2, 10.0), b.faces().count());
    // each round cuts (1 - pi/4) r^2 off its edge, the ball (1 - pi/6) r^3 off its corner
    let r = 2.0_f64;
    let form = |h: f64| {
        100.0 * h
            - (1.0 - PI / 4.0) * r * r * (2.0 * (10.0 - r) + (h - r))
            - (1.0 - PI / 6.0) * r * r * r
    };
    for d in [2.0, -2.0] {
        let (v, faces) = moved(&b, top, d);
        assert_eq!(faces, n, "d {d}");
        close(v, form(10.0 + d), &format!("d {d}"));
    }
}

/// The 40 x 30 x 20 block with the edges `asks` (by middle and radius) rounded in one blend.
fn sized(asks: &[([f64; 3], f64)]) -> Brep {
    let size = [40.0, 30.0, 20.0].map(Length::from_mm);
    let doc = Document::default();
    let body = scx_make::block(&Frame::WORLD, size, &mut PlainCx::new().cx(&doc));
    let body = body.unwrap().body;
    let asks: Vec<BlendAsk> = asks
        .iter()
        .map(|&([x, y, z], r)| BlendAsk {
            edges: vec![edge(&body, Point3::new(x, y, z))],
            size: AskSize::Radius(Length::from_mm(r)),
            section: Section::Circle,
        })
        .collect();
    with_cx(|cx| blend(&body, &asks, cx)).unwrap().done.body
}

/// The cylinder rounds of `b`, those along the y axis last.
fn cylinders(b: &Brep) -> Vec<FaceId> {
    let mut found: Vec<(bool, FaceId)> = b
        .faces()
        .filter_map(|f| match f.surface() {
            Surface::Cylinder(c) => Some((c.frame().z().as_vec().y.abs() > 0.5, f.id())),
            _ => None,
        })
        .collect();
    found.sort_unstable();
    found.into_iter().map(|(_, f)| f).collect()
}

/// `faces` moved by `d`: clean under the full check, its volume and face count.
fn all_moved(b: &Brep, faces: &[FaceId], d: f64) -> (f64, usize) {
    let asks: Vec<(FaceId, Length)> = faces.iter().map(|&f| (f, Length::from_mm(d))).collect();
    let done = with_cx(|cx| offset_faces(b, &asks, Join::Extend, cx))
        .unwrap_or_else(|e| panic!("{faces:?} by {d}: {e:?}"));
    let report = with_cx(|cx| scx_check::check(&done.body, cx, Scope::Full).unwrap());
    assert!(report.is_clean(), "{faces:?} by {d}: {report:?}");
    (vol(&done.body), done.body.faces().count())
}

/// What a round of radius `r` takes off a square edge's section.
fn spandrel(r: f64) -> f64 {
    (1.0 - PI / 4.0) * r * r
}

/// What rounds of radii `r <= s` on two top edges both take off at their corner: the product of
/// their depths `r (1 - sin u)` into each wall, over the height `r (1 - cos u)` below the top.
fn shared(r: f64, s: f64) -> f64 {
    let (r, s) = (r.min(s), r.max(s));
    let at = |u: f64| {
        let t = r * (1.0 - cos(u));
        r * (1.0 - sin(u)) * (s - (t * (2.0 * s - t)).sqrt()) * r * sin(u)
    };
    let n = 4000_u32;
    let h = PI / 2.0 / f64::from(n);
    (0..n)
        .map(|i| {
            let u = f64::from(i) * h;
            h / 6.0 * (at(u) + 4.0 * at(u + 0.5 * h) + at(u + h))
        })
        .sum()
}

/// The two rounds of a mitred pair offset together, alone, with the top or with the front, up to
/// where they vanish: `r - d` each, mitred again.
#[test]
fn both_rounds_of_a_mitred_pair_move_together() {
    for [r, s] in [[3.0, 3.0], [3.0, 2.0], [2.0, 5.0]] {
        let b = sized(&[([20.0, 0.0, 20.0], r), ([40.0, 15.0, 20.0], s)]);
        let pair = cylinders(&b);
        let (top, front) = (plane(&b, 2, 20.0), plane(&b, 1, 0.0));
        for d in [3.0, 2.0, 1.0, 0.5, -1.0, -2.0] {
            let (r, s) = (f64::max(r - d, 0.0), f64::max(s - d, 0.0));
            let gone = usize::from(r == 0.0) + usize::from(s == 0.0);
            for (with, w, h) in [
                (None, 30.0, 20.0),
                (Some(top), 30.0, 20.0 + d),
                (Some(front), 30.0 + d, 20.0),
            ] {
                let faces: Vec<FaceId> = pair.iter().copied().chain(with).collect();
                let want = 40.0 * w * h - spandrel(r) * 40.0 - spandrel(s) * w + shared(r, s);
                let (v, n) = all_moved(&b, &faces, d);
                close(v, want, &format!("{r}/{s} with {with:?} d {d}"));
                assert_eq!(n, 8 - gone, "{r}/{s} with {with:?} d {d}");
            }
        }
    }
}

/// A round asked with both its faces keeps its axis (`r + d`), the round mitred to it goes back at
/// `r - d`: the pin's 27939.319087 at 2.
#[test]
fn a_round_of_a_pair_moved_with_both_its_faces_keeps_its_axis() {
    let b = sized(&[([20.0, 0.0, 20.0], 3.0), ([40.0, 15.0, 20.0], 3.0)]);
    let mut faces = cylinders(&b);
    faces.extend([plane(&b, 2, 20.0), plane(&b, 1, 0.0)]);
    for d in [2.0, -2.0, -5.0] {
        let (r, s) = (f64::max(3.0 + d, 0.0), 3.0 - d);
        let (w, h) = (30.0 + d, 20.0 + d);
        let want = 40.0 * w * h - spandrel(r) * 40.0 - spandrel(s) * w + shared(r, s);
        close(all_moved(&b, &faces, d).0, want, &format!("d {d}"));
    }
}

/// Of a chain of three mitred rounds, the two outer ones offset: the middle one keeps its size.
#[test]
fn the_outer_two_of_three_mitred_rounds_move_together() {
    let b = sized(&[
        ([20.0, 0.0, 20.0], 3.0),
        ([40.0, 15.0, 20.0], 3.0),
        ([20.0, 30.0, 20.0], 3.0),
    ]);
    let rounds = cylinders(&b);
    for d in [2.0, -2.0] {
        let r = 3.0 - d;
        let want = 24000.0 - 80.0 * spandrel(r) - 30.0 * spandrel(3.0) + 2.0 * shared(r, 3.0);
        close(all_moved(&b, &rounds[..2], d).0, want, &format!("d {d}"));
    }
}

/// The three rounds of a ball corner offset together: a ball of the new radius joins them,
/// whether the old one was asked with them or not.
#[test]
fn three_rounds_of_a_ball_corner_move_together() {
    let b = sized(&[
        ([20.0, 0.0, 20.0], 3.0),
        ([40.0, 15.0, 20.0], 3.0),
        ([40.0, 0.0, 10.0], 3.0),
    ]);
    let rounds = cylinders(&b);
    assert_eq!(rounds.len(), 3);
    let ball = b
        .faces()
        .find(|f| matches!(f.surface(), Surface::Sphere(_)))
        .unwrap()
        .id();
    let with_ball: Vec<FaceId> = rounds.iter().copied().chain([ball]).collect();
    for d in [2.0, 1.0, -1.0, -2.0] {
        let r = 3.0 - d;
        let want = 24000.0 - spandrel(r) * (90.0 - 3.0 * r) - (1.0 - PI / 6.0) * r * r * r;
        for picks in [&rounds, &with_ball] {
            let (v, faces) = all_moved(&b, picks, d);
            close(v, want, &format!("{picks:?} d {d}"));
            assert_eq!(faces, 10, "{picks:?} d {d}");
        }
    }
}

/// The balls of `b`, by the x of their centres.
fn balls(b: &Brep) -> Vec<(f64, FaceId)> {
    let mut found: Vec<(f64, FaceId)> = b
        .faces()
        .filter_map(|f| match f.surface() {
            Surface::Sphere(s) => Some((s.frame().origin().x, f.id())),
            _ => None,
        })
        .collect();
    found.sort_by(|a, b| a.0.total_cmp(&b.0));
    found
}

/// The edges round the face `f` of `b`.
fn round_about(b: &Brep, f: FaceId) -> BTreeSet<EdgeId> {
    let uses = b.face(f).unwrap().uses();
    uses.map(|u| u.edge().id()).collect()
}

/// A pick of the ball of a corner's rounds finds the ball made again, and each edge round the old
/// one an edge round the new one on the same round; also with two corners, each ball its own.
/// Where the rounds vanish there is no ball to find.
#[test]
fn the_balls_made_again_are_found_from_the_old_ones() {
    let one = [
        ([20.0, 0.0, 20.0], 3.0),
        ([40.0, 15.0, 20.0], 3.0),
        ([40.0, 0.0, 10.0], 3.0),
    ];
    let two = [
        one[0],
        one[1],
        one[2],
        ([20.0, 30.0, 0.0], 3.0),
        ([0.0, 15.0, 0.0], 3.0),
        ([0.0, 30.0, 10.0], 3.0),
    ];
    for corners in [&one[..], &two[..]] {
        let b = sized(corners);
        let was = balls(&b);
        assert_eq!(was.len(), corners.len() / 3);
        let rounds = cylinders(&b);
        let top = plane(&b, 2, 20.0);
        for (with_balls, with_top) in [(false, false), (true, false), (false, true), (true, true)] {
            let mut faces = rounds.clone();
            faces.extend(was.iter().filter(|_| with_balls).map(|x| x.1));
            faces.extend(with_top.then_some(top));
            for d in [1.0, -1.0] {
                let what = format!("{} rounds, {with_balls} {with_top} d {d}", rounds.len());
                let asks: Vec<_> = faces.iter().map(|&f| (f, Length::from_mm(d))).collect();
                let done = with_cx(|cx| offset_faces(&b, &asks, Join::Extend, cx)).unwrap();
                let now = balls(&done.body);
                assert_eq!(now.len(), was.len(), "{what}");
                for (&(_, old), &(_, new)) in was.iter().zip(&now) {
                    assert_eq!(done.changes.faces.kept(old), [new], "{what}");
                    let mut left = round_about(&done.body, new);
                    for e in round_about(&b, old) {
                        let kept = done.changes.edges.kept(e);
                        assert_eq!(kept.len(), 1, "{what} {e:?}");
                        assert!(left.remove(&kept[0]), "{what} {e:?}: {kept:?}");
                        // on the same round as before
                        let across = |b: &Brep, e: EdgeId, f: FaceId| {
                            let fins = b.edge(e).unwrap().fins();
                            fins.map(|n| n.face).find(|&g| g != f).unwrap()
                        };
                        let mate = done.changes.faces.kept(across(&b, e, old));
                        assert_eq!(mate, [across(&done.body, kept[0], new)], "{what} {e:?}");
                    }
                    assert!(left.is_empty(), "{what}: {left:?}");
                }
            }
        }
        let asks: Vec<_> = rounds.iter().map(|&f| (f, Length::from_mm(3.0))).collect();
        let done = with_cx(|cx| offset_faces(&b, &asks, Join::Extend, cx)).unwrap();
        for (_, old) in was {
            assert!(done.changes.faces.kept(old).is_empty());
        }
        close(vol(&done.body), 24000.0, "every round gone");
    }
}

/// A ball picked with its rounds is refused by name where it can't go along: one round, moved with
/// both its faces, grows while the others shrink (radii 4, 2, 2 or 2, 4, 4), or the rounds vanish.
/// Not picked, the same moves build.
#[test]
fn a_picked_ball_that_cannot_go_along_is_refused() {
    let b = sized(&[
        ([20.0, 0.0, 20.0], 3.0),
        ([40.0, 15.0, 20.0], 3.0),
        ([40.0, 0.0, 10.0], 3.0),
    ]);
    let ball = balls(&b)[0].1;
    let rounds = cylinders(&b);
    let flats = [plane(&b, 2, 20.0), plane(&b, 1, 0.0)];
    for (with, d) in [
        (&flats[..], 1.0),
        (&flats[..], -1.0),
        (&[], 3.0),
        (&[], 4.0),
    ] {
        let faces: Vec<FaceId> = rounds.iter().chain(with).copied().collect();
        all_moved(&b, &faces, d);
        let picks = faces.into_iter().chain([ball]);
        let asks: Vec<_> = picks.map(|f| (f, Length::from_mm(d))).collect();
        let got = with_cx(|cx| offset_faces(&b, &asks, Join::Extend, cx));
        assert!(
            matches!(
                got,
                Err(OffsetError::Unsupported(OffsetUnsupported::Blend {
                    face,
                    why: BlendWhy::Ball,
                })) if face == ball
            ),
            "{with:?} d {d}: {:?}",
            got.map(|m| m.report.warnings)
        );
    }
}

/// The block with the three rounds of a ball corner at 3, its rounds and its ball.
fn ball_corner() -> (Brep, Vec<FaceId>, FaceId) {
    let b = sized(&[
        ([20.0, 0.0, 20.0], 3.0),
        ([40.0, 15.0, 20.0], 3.0),
        ([40.0, 0.0, 10.0], 3.0),
    ]);
    let (rounds, ball) = (cylinders(&b), balls(&b)[0].1);
    (b, rounds, ball)
}

/// The volume of [`ball_corner`] at the radius `r`.
fn ball_corner_form(r: f64) -> f64 {
    24000.0 - spandrel(r) * (90.0 - 3.0 * r) - (1.0 - PI / 6.0) * r * r * r
}

fn refused_ball(got: &Result<Done<scx_offset::Offset>, OffsetError>, ball: FaceId) -> bool {
    matches!(
        got,
        Err(OffsetError::Unsupported(OffsetUnsupported::Blend { face, why: BlendWhy::Ball }))
            if *face == ball
    )
}

/// A picked ball needs its rounds at one size, its own. A hair of difference, far under the
/// resolution, makes no ball, so it is refused, by the rounds or by the ball itself; without the
/// ball the same asks build, as they stand. Sizes meant alike that differ by the rounding of their
/// sums are one: 3.3 - 2.2 beside 1.1, or a radius read back from its face less the one wanted.
#[test]
fn a_picked_ball_needs_its_rounds_at_one_size() {
    let (b, rounds, ball) = ball_corner();
    let by = |b: &Brep, faces: &[FaceId], ds: &[f64]| {
        let by = ds.iter().map(|&d| Length::from_mm(d));
        let asks: Vec<(FaceId, Length)> = faces.iter().copied().zip(by).collect();
        with_cx(|cx| offset_faces(b, &asks, Join::Extend, cx))
    };
    let with_ball: Vec<FaceId> = rounds.iter().copied().chain([ball]).collect();
    for e in [1e-3, 1e-6, 1e-7, 1e-9, 1e-12] {
        for ds in [
            [1.0 - e, 1.0 + e, 1.0, 1.0],
            [1.0, 1.0, 1.0 + e, 1.0],
            [1.0, 1.0, 1.0, 1.0 - e],
        ] {
            let got = by(&b, &with_ball, &ds);
            assert!(
                refused_ball(&got, ball),
                "{ds:?}: {:?}",
                got.map(|m| m.report.warnings)
            );
        }
        by(&b, &rounds, &[1.0 - e, 1.0 + e, 1.0]).unwrap();
    }
    // the ball made again on `m`, every round there at its very size
    let one_size = |m: &Done<scx_offset::Offset>, old: FaceId, r: f64| {
        let report = with_cx(|cx| scx_check::check(&m.body, cx, Scope::Full).unwrap());
        assert!(report.is_clean(), "{report:?}");
        let now = balls(&m.body);
        assert_eq!(now.len(), 1);
        assert_eq!(m.changes.faces.kept(old), [now[0].1]);
        let size = |f: FaceId| match m.body.face(f).unwrap().surface() {
            Surface::Sphere(s) => s.radius().mm(),
            Surface::Cylinder(c) => c.radius().mm(),
            _ => f64::NAN,
        };
        let s = size(now[0].1);
        assert!((s - r).abs() < 1e-14);
        assert!(cylinders(&m.body).into_iter().all(|f| size(f) == s));
        close(vol(&m.body), ball_corner_form(r), "one size");
        assert_eq!(m.body.faces().count(), 10);
    };
    let (sum, up) = (3.3 - 2.2, f64::from_bits(1.1_f64.to_bits() + 1));
    assert!(sum != 1.1 && 3.0 - sum != 3.0 - 1.1);
    for ds in [
        [1.1, sum, 1.1, 1.1],
        [sum, 1.1, up, 1.1],
        [1.1, 1.1, 1.1, sum],
    ] {
        one_size(&by(&b, &with_ball, &ds).unwrap(), ball, 1.9);
    }
    // the body of radius 1.9 taken on to 0.7, each face by its own radius less 0.7
    let first = by(&b, &with_ball, &[1.1, sum, 1.1, 1.1]).unwrap();
    let (rounds, ball) = (cylinders(&first.body), balls(&first.body)[0].1);
    let ds: [f64; 4] = [1.9 - 0.7, 1.2, 1.1 + 0.1, 1.9 - 0.7];
    assert_ne!(ds[0].to_bits(), ds[2].to_bits());
    let faces: Vec<FaceId> = rounds.into_iter().chain([ball]).collect();
    one_size(&by(&first.body, &faces, &ds).unwrap(), ball, 0.7);
}

/// Where the rounds leave too little: at 2.99994 the ball of 6e-5 is made and found again; at
/// 2.999944 the rounds are over the resolution but too narrow to build, so the picked ball is
/// refused, and without it each round is said to have gone.
#[test]
fn a_picked_ball_at_the_least_round() {
    let (b, rounds, ball) = ball_corner();
    let by = |with: &[FaceId], d: f64| {
        let faces = rounds.iter().chain(with);
        let asks: Vec<_> = faces.map(|&f| (f, Length::from_mm(d))).collect();
        with_cx(|cx| offset_faces(&b, &asks, Join::Extend, cx))
    };
    let made = by(&[ball], 2.99994).unwrap();
    let now = balls(&made.body);
    assert_eq!(now.len(), 1);
    assert_eq!(made.changes.faces.kept(ball), [now[0].1]);
    assert!(made.report.warnings.is_empty());

    assert!(refused_ball(&by(&[ball], 2.999944), ball));
    let sharp = by(&[], 2.999944).unwrap();
    let gone = |w: &&scx_brep::op::Warning| {
        matches!(
            w.kind,
            WarningKind::PickNotHonoured {
                why: NotHonoured::RoundCollapses,
                ..
            }
        )
    };
    assert_eq!(sharp.report.warnings.iter().filter(gone).count(), 3);
    assert_eq!(sharp.body.faces().count(), 6);
}

/// A budget that runs out while the rounds of a corner are gathered is said so, at any step of it:
/// the rounds are not then moved as faces, which would refuse with a cause of its own.
#[test]
fn a_spent_walk_is_passed_up() {
    let (b, rounds, ball) = ball_corner();
    let asks: Vec<_> = rounds.iter().map(|&f| (f, Length::from_mm(1.0))).collect();
    let picks: Vec<_> = asks
        .iter()
        .copied()
        .chain([(ball, Length::from_mm(1.0))])
        .collect();
    for asks in [&asks, &picks] {
        let mut over = Vec::new();
        for budget in 0..=80 {
            let doc = Document::default();
            let settings = Settings::new().with_budget(budget);
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            // (chamfers stay in their planes, or the look for them would take these grants before the walk)
            let got = crate::in_plane::offset_faces(&b, asks, Join::Extend, cx);
            assert!(
                got.as_ref()
                    .is_err_and(|e| e.kind() == ErrorKind::Exhausted),
                "{budget}: {:?}",
                got.as_ref().map(|m| &m.report.warnings)
            );
            // the walks of the reading are on one balance: all of them together do the work it
            // grants and at most the one charge that was refused, 2 units where the chain is read
            if got.err() == Some(OffsetError::Exhausted) {
                assert!(scratch.overruns() > 0, "{budget}");
                over.push(scratch.charged().saturating_sub(budget));
            }
        }
        assert!(over.iter().all(|&o| o <= 2), "{over:?}");
        // (the walk over one round's chain alone takes 18, after 4 along its sides)
        assert!(over.len() > 22, "{over:?}");
    }
}

/// Two corners with nothing in common, picked with their balls, one moved by 1 and the other by a
/// hair less, the last of its rounds half way between: both balls are made, whichever corner has
/// which.
#[test]
fn two_picked_corners_do_not_change_each_other() {
    let b = sized(&[
        ([20.0, 0.0, 20.0], 3.0),
        ([40.0, 15.0, 20.0], 3.0),
        ([40.0, 0.0, 10.0], 3.0),
        ([20.0, 30.0, 0.0], 3.0),
        ([0.0, 15.0, 0.0], 3.0),
        ([0.0, 30.0, 10.0], 3.0),
    ]);
    let was = balls(&b);
    let at = |ball: FaceId| -> Vec<FaceId> {
        let beside = |&f: &FaceId| {
            let uses = b.face(f).unwrap().uses();
            uses.flat_map(|u| u.edge().fins()).any(|n| n.face == ball)
        };
        cylinders(&b).into_iter().filter(beside).collect()
    };
    for (one, other) in [(0, 1), (1, 0)] {
        let (one, other) = (was[one].1, was[other].1);
        let mut asks = vec![(one, 1.0), (other, 1.0 - 6e-14)];
        asks.extend(at(one).into_iter().map(|f| (f, 1.0)));
        let by = [1.0 - 6e-14, 1.0 - 6e-14, 1.0 - 3e-14];
        asks.extend(at(other).into_iter().zip(by));
        assert_eq!(asks.len(), 8);
        let asks: Vec<_> = asks.iter().map(|&(f, d)| (f, Length::from_mm(d))).collect();
        let done = with_cx(|cx| offset_faces(&b, &asks, Join::Extend, cx)).unwrap();
        let report = with_cx(|cx| scx_check::check(&done.body, cx, Scope::Full).unwrap());
        assert!(report.is_clean(), "{report:?}");
        let now = balls(&done.body);
        assert_eq!(now.len(), 2);
        for (old, new) in was.iter().zip(&now) {
            assert_eq!(done.changes.faces.kept(old.1), [new.1]);
        }
        let want = 2.0 * ball_corner_form(2.0) - 24000.0;
        close(vol(&done.body), want, "two corners");
    }
}

/// An upright round under a smaller rim round, which rolls on it, is refused by name where it is
/// picked with the rim or the top (row `PF10504`): moved as a face it came out at `r + d`, 31 to
/// 45 mm3 over (the upright and the top by 0.5 gave 24412.695787 for 24381.477628).
#[test]
fn an_upright_under_a_smaller_rim_is_refused_by_name() {
    let b = sized(&[
        ([20.0, 0.0, 20.0], 3.0),
        ([40.0, 15.0, 20.0], 3.0),
        ([40.0, 0.0, 10.0], 5.0),
    ]);
    let is = |f: &FaceId, r: f64| {
        matches!(b.face(*f).unwrap().surface(), Surface::Cylinder(c)
            if (c.radius().mm() - r).abs() < 1e-9)
    };
    let all = cylinders(&b);
    let rims: Vec<FaceId> = all.iter().copied().filter(|f| is(f, 3.0)).collect();
    let up = all.iter().copied().find(|f| is(f, 5.0)).unwrap();
    let (front, right, top) = (rims[0], rims[1], plane(&b, 2, 20.0));
    for (picks, ds) in [
        (vec![up, top], &[0.5][..]),
        (vec![front, up], &[1.0, 2.0]),
        (vec![front, up, top], &[1.0, 2.0]),
        (vec![front, right, up], &[1.0, 2.0]),
        (vec![front, right, up, top], &[1.0, 2.0]),
    ] {
        for &d in ds {
            let asks: Vec<_> = picks.iter().map(|&f| (f, Length::from_mm(d))).collect();
            let got = with_cx(|cx| offset_faces(&b, &asks, Join::Extend, cx));
            assert!(
                matches!(
                    got,
                    Err(OffsetError::Unsupported(OffsetUnsupported::Blend {
                        face,
                        why: BlendWhy::Chain,
                    })) if face == up
                ),
                "{picks:?} by {d}: {:?}",
                got.map(|m| vol(&m.body))
            );
        }
    }
}

/// A corner's ball picked with its rounds, one of them in two pieces with a slot between: the rounds
/// at the ball go back at its radius, though the ball's distance and theirs differ by a rounding.
/// The piece beyond the slot meets none of them and goes back at the radius of its own ask.
#[test]
fn a_picked_ball_moves_with_a_round_a_slot_cuts() {
    let (b, ..) = ball_corner();
    let at = Frame::new(
        Point3::new(10.0, -1.0, 12.0),
        scx_num::vector3d::Vec3::Z,
        scx_num::vector3d::Vec3::X,
    )
    .unwrap();
    let size = [4.0, 9.0, 10.0].map(Length::from_mm);
    let slot = with_cx(|cx| scx_make::block(&at, size, cx)).unwrap().body;
    let subtract = scx_boolean::BooleanOp::Subtract;
    let b = with_cx(|cx| scx_boolean::boolean(&b, &slot, subtract, cx))
        .unwrap()
        .body;
    let (rounds, ball) = (cylinders(&b), balls(&b)[0].1);
    assert_eq!(rounds.len(), 4);
    let form = |r: f64| ball_corner_form(r) - 4.0 * (64.0 - spandrel(r));
    close(vol(&b), form(3.0), "the slot");
    for (own, by) in [(1.0, 1.0), (3.3 - 2.2, 1.1), (-1.0, -1.0)] {
        let asks: Vec<(FaceId, Length)> = rounds
            .iter()
            .map(|&f| (f, Length::from_mm(by)))
            .chain([(ball, Length::from_mm(own))])
            .collect();
        let done = with_cx(|cx| offset_faces(&b, &asks, Join::Extend, cx))
            .unwrap_or_else(|e| panic!("{own}: {e:?}"));
        let report = with_cx(|cx| scx_check::check(&done.body, cx, Scope::Full).unwrap());
        assert!(report.is_clean(), "{own}: {report:?}");
        close(vol(&done.body), form(3.0 - own), "moved");
        let radius = |f: FaceId| match done.body.face(f).unwrap().surface() {
            Surface::Cylinder(c) => c.radius().mm(),
            s => panic!("{s:?}"),
        };
        let made = cylinders(&done.body);
        assert_eq!((made.len(), balls(&done.body).len()), (4, 1));
        let beyond = |f: FaceId| {
            let b = done.body.face(f).unwrap().bounding_box().unwrap();
            b.max().x < 11.0
        };
        assert_eq!(made.iter().filter(|&&f| beyond(f)).count(), 1);
        for f in made {
            let want = if beyond(f) { by } else { own };
            assert_eq!(radius(f), 3.0 - want, "{own}");
        }
    }
}

/// Rounds of 3 of which the front one stops square, in a flat of its own (row `PF9234`), where the front
/// of the part turns out or in by one in ten, within the tangency that stops a blend square. A mitred pair
/// moved, with the top or without, and the ball corner of three rounds under a moved top: the flat, each
/// round and each edge round them are found from the old ones, none by another's name. Not told here:
/// the ball under a moved top and its edges, which are not found again on a plain block either. The
/// corner's own rounds don't come off beside the flat: refused by the delete, as a limit.
#[test]
fn rounds_beside_a_square_end_keep_their_names_and_its() {
    use scx_num::vector3d::Vec3;
    let p = Point3::new;
    let prism = |at: Point3, along: Vec3, size: [f64; 3]| {
        let at = Frame::new(at, Vec3::Z, along).unwrap();
        with_cx(|cx| scx_make::block(&at, size.map(Length::from_mm), cx))
            .unwrap()
            .body
    };
    let whole = prism(p(-20.0, -5.0, 0.0), Vec3::X, [60.0, 35.0, 20.0]);
    let front = prism(p(0.0, -6.0, -1.0), Vec3::X, [41.0, 6.0, 22.0]);
    let (s, c) = (1.0 / 101_f64.sqrt(), 10.0 / 101_f64.sqrt());
    let out = prism(
        p(0.0, 0.0, -1.0),
        Vec3::new(-c, -s, 0.0),
        [30.0, 20.0, 22.0],
    );
    // its upper side is the line y = -x / 10, from x = -30 to beyond the front's cutter
    let at = p(-30.0 - 20.0 * s, 3.0 - 20.0 * c, -1.0);
    let back = prism(at, Vec3::new(c, -s, 0.0), [45.0, 20.0, 22.0]);
    for (side, area) in [(out, 1820.0), (back, 1780.0)] {
        let sharp = [&front, &side].into_iter().fold(whole.clone(), |b, off| {
            let subtract = scx_boolean::BooleanOp::Subtract;
            with_cx(|cx| scx_boolean::boolean(&b, off, subtract, cx))
                .unwrap()
                .body
        });
        let square = scx_blend::BlendOptions {
            ends: scx_blend::EndStyle::Square,
            ..scx_blend::BlendOptions::default()
        };
        let rounded = |at: &[Point3]| {
            let ask = BlendAsk {
                edges: at.iter().map(|&q| edge(&sharp, q)).collect(),
                size: AskSize::Radius(Length::from_mm(3.0)),
                section: Section::Circle,
            };
            with_cx(|cx| scx_blend::blend_with(&sharp, &[ask], &square, cx))
                .unwrap()
                .done
                .body
        };
        let radius = |b: &Brep, f: FaceId| match b.face(f).unwrap().surface() {
            Surface::Cylinder(c) => c.radius().mm(),
            s => panic!("{s:?}"),
        };
        // `asks` moved: clean, of the volume `want`, and every name kept, the rounds at the radius `r`
        let held = |b: &Brep, asks: &[(FaceId, Length)], want: f64, r: f64, what: &str| {
            let done = with_cx(|cx| offset_faces(b, asks, Join::Extend, cx))
                .unwrap_or_else(|e| panic!("{what}: {e:?}"));
            let report = with_cx(|cx| scx_check::check(&done.body, cx, Scope::Full).unwrap());
            assert!(report.is_clean(), "{what}: {report:?}");
            close(vol(&done.body), want, what);
            let named = |b: &Brep| {
                let mut all = cylinders(b);
                all.push(plane(b, 0, 0.0));
                all
            };
            let mut left = named(&done.body);
            for old in named(b) {
                let kept = done.changes.faces.kept(old);
                assert_eq!(kept.len(), 1, "{what} {old:?}: {kept:?}");
                let at = left.iter().position(|f| *f == kept[0]);
                left.remove(at.unwrap_or_else(|| panic!("{what} {old:?}: {kept:?}")));
                if cylinders(b).contains(&old) {
                    let now = radius(&done.body, kept[0]);
                    assert!((now - r).abs() < 1e-9, "{what} {old:?}: {now}");
                }
                let mut about = round_about(&done.body, kept[0]);
                for e in &balls(&done.body) {
                    about = &about - &round_about(&done.body, e.1);
                }
                let ball: BTreeSet<EdgeId> =
                    balls(b).iter().flat_map(|x| round_about(b, x.1)).collect();
                for e in &round_about(b, old) - &ball {
                    let kept = done.changes.edges.kept(e);
                    assert_eq!(kept.len(), 1, "{what} {old:?} {e:?}");
                    assert!(about.remove(&kept[0]), "{what} {old:?} {e:?}: {kept:?}");
                }
                assert!(about.is_empty(), "{what} {old:?}: {about:?}");
            }
            assert!(left.is_empty(), "{what}: {left:?}");
        };
        let mm = Length::from_mm;
        let rims = [p(20.0, 0.0, 20.0), p(40.0, 15.0, 20.0)];

        // two rounds share r^3 (5/3 - PI/2) in their mitre, the integral of (1 - sqrt(1 - t^2))^2
        let pair = rounded(&rims);
        let form =
            |r: f64, h: f64| area * h - spandrel(r) * 70.0 + (5.0 / 3.0 - PI / 2.0) * r * r * r;
        close(vol(&pair), form(3.0, 20.0), "the pair");
        let rounds = cylinders(&pair);
        assert_eq!(rounds.len(), 2);
        for with_top in [false, true] {
            for d in [1.0, -1.0] {
                let top = with_top.then(|| plane(&pair, 2, 20.0));
                let asks: Vec<_> = rounds
                    .iter()
                    .copied()
                    .chain(top)
                    .map(|f| (f, mm(d)))
                    .collect();
                let h = if with_top { 20.0 + d } else { 20.0 };
                let what = format!("pair, top {with_top}, {d}");
                held(&pair, &asks, form(3.0 - d, h), 3.0 - d, &what);
            }
        }

        let corner = rounded(&[rims[0], rims[1], p(40.0, 0.0, 10.0)]);
        let form = |h: f64| area * h - spandrel(3.0) * (61.0 + h) - (1.0 - PI / 6.0) * 27.0;
        close(vol(&corner), form(20.0), "the corner");
        assert_eq!((cylinders(&corner).len(), balls(&corner).len()), (3, 1));
        for d in [1.0, -1.0] {
            let asks = [(plane(&corner, 2, 20.0), mm(d))];
            let what = format!("corner under the top by {d}");
            held(&corner, &asks, form(20.0 + d), 3.0, &what);
        }
        let asks: Vec<_> = cylinders(&corner)
            .into_iter()
            .map(|f| (f, mm(1.0)))
            .collect();
        let said = with_cx(|cx| offset_faces(&corner, &asks, Join::Extend, cx)).map(|_| ());
        let said = format!("{:?}", said.unwrap_err());
        assert!(said.contains("GapDoesNotClose"), "{said}");
    }
}
