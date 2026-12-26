// Written for solidcorex. Apache-2.0.
//! Posts that stand on the edge of a face, or hang over it, deleted (PF9090, PR #535): the
//! stock comes back as it was, by the volume worked out by hand, wherever it stands and in
//! both proof modes. A post that hangs over has an underside, in the plane of the face it
//! stands on: where that was not picked, the deletion is refused and names it.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use crate::common;

use core::f64::consts::PI;

use common::{doc, mm};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, FaceId, Origin};
use scx_check::{Class, Scope};
use scx_local::{DeleteRefusal, LocalError, LocalRefusal, delete_faces};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};

fn upright(at: [f64; 3]) -> Frame {
    let [x, y, z] = at;
    Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap()
}

/// The block between two corners.
fn block(lo: [f64; 3], hi: [f64; 3]) -> Brep {
    let mut p = PlainCx::new();
    let size = [0, 1, 2].map(|i| mm(hi[i] - lo[i]));
    let d = doc();
    scx_make::block(&upright(lo), size, &mut p.cx(&d))
        .unwrap()
        .body
}

fn cylinder(at: [f64; 3], r: f64, h: f64) -> Brep {
    let mut p = PlainCx::new();
    let d = doc();
    scx_make::cylinder(&upright(at), mm(r), mm(h), &mut p.cx(&d))
        .unwrap()
        .body
}

fn cut(a: &Brep, b: &Brep) -> Brep {
    let mut p = PlainCx::new();
    let d = doc();
    boolean(a, b, BooleanOp::Subtract, &mut p.cx(&d))
        .unwrap()
        .body
}

/// `stock` with `posts` on it, the faces that are the posts' alone, and those of them that lie
/// at `z = 10` and look down.
fn with_posts(stock: &Brep, posts: &[Brep]) -> (Brep, Vec<FaceId>, Vec<FaceId>) {
    let mut p = PlainCx::new();
    let d = doc();
    let (mut b, mut own) = (stock.clone(), Vec::new());
    for post in posts {
        let made = boolean(&b, post, BooleanOp::Union, &mut p.cx(&d)).unwrap();
        own = own
            .iter()
            .flat_map(|&f| made.changes.faces.kept(f))
            .collect();
        own.extend(
            made.changes
                .faces
                .created
                .iter()
                .filter(|(_, from)| from.iter().all(|o| matches!(o, Origin::Operand(..))))
                .map(|(f, _)| *f),
        );
        b = made.body;
    }
    let under = own
        .iter()
        .copied()
        .filter(|&f| {
            let at = |z: f64| (z - 10.0).abs() < 1e-9;
            b.face(f).unwrap().uses().all(|u| at(u.start().point().z))
        })
        .collect();
    (b, own, under)
}

/// A post's cap, walls and underside, without the faces of `less`.
fn less(own: &[FaceId], less: &[FaceId]) -> Vec<FaceId> {
    own.iter().copied().filter(|f| !less.contains(f)).collect()
}

fn turned(b: &Brep) -> Brep {
    let turn = Affine::rotation(Point3::ORIGIN, Vec3::new(1.0, 2.0, 3.0), 0.51).unwrap();
    let mut draft = b.edit();
    draft.transform(&turn, &doc()).unwrap();
    draft.finish(&doc()).unwrap().0
}

fn counts(b: &Brep) -> [usize; 3] {
    [b.faces().len(), b.edges().len(), b.vertices().len()]
}

/// Runs `f` upright and turned, under both proof modes.
fn everywhere(b: &Brep, mut f: impl FnMut(&Brep, &mut Cx<'_>)) {
    for b in [b.clone(), turned(b)] {
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let (d, settings) = (doc(), Settings::new().with_proofs(proofs));
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            f(
                &b,
                &mut Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace),
            );
        }
    }
}

/// Deletes `picks` and expects `stock` back: `want` in volume, its counts, its faces' ids.
fn heals(name: &str, b: &Brep, picks: &[FaceId], stock: &Brep, want: f64) {
    leaves(name, b, picks, counts(stock), want);
}

/// [`heals`] with the faces, edges and vertices left told.
fn leaves(name: &str, b: &Brep, picks: &[FaceId], left: [usize; 3], want: f64) {
    everywhere(b, |b, cx| {
        let done = delete_faces(b, picks, cx).unwrap_or_else(|e| panic!("{name}: {e:?}"));
        let c = scx_check::check(&done.body, cx, Scope::Full).unwrap();
        assert!(c.is_clean() && c.class == Class::Solid, "{name}: {c:?}");
        let v = volume(
            &done.body,
            RelAccuracy::new(1e-12).unwrap(),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .value;
        assert!((v - want).abs() < 1e-8, "{name}: {v} for {want}");
        assert_eq!(counts(&done.body), left, "{name}");
        for f in b.faces().map(scx_brep::Face::id) {
            let kept = done.changes.faces.kept(f);
            assert_eq!(kept.is_empty(), picks.contains(&f), "{name}: {f:?}");
        }
    });
}

/// Expects the deletion of `picks`, in either order, refused for the undersides `under`.
fn names(name: &str, b: &Brep, picks: &[FaceId], under: &[FaceId]) {
    let mut want = under.to_vec();
    want.sort_unstable();
    everywhere(b, |b, cx| {
        for picks in [picks.to_vec(), picks.iter().rev().copied().collect()] {
            let Err(LocalError::Refused(LocalRefusal::Delete(DeleteRefusal::LeavesUnderside {
                faces,
            }))) = delete_faces(b, &picks, cx)
            else {
                panic!("{name}: not refused for its underside");
            };
            assert_eq!(faces, want, "{name}");
        }
    });
}

fn cube() -> Brep {
    block([-10.0; 3], [10.0; 3])
}

/// The pin's Delete Face gives the same bodies, and refuses the posts over the rim without
/// their underside.
#[test]
fn a_post_at_the_rim_of_a_block_goes_and_its_underside_only_when_picked() {
    // The post's corners, and whether it has an underside.
    for (name, lo, hi, hangs) in [
        ("inside", [0.0, 0.0, 10.0], [4.0, 4.0, 13.0], false),
        ("flush", [6.0, 0.0, 10.0], [10.0, 4.0, 13.0], false),
        ("over the side", [8.0, 0.0, 10.0], [12.0, 4.0, 13.0], true),
        ("just over", [8.0, 0.0, 10.0], [10.01, 4.0, 13.0], true),
        ("tall", [8.0, 0.0, 10.0], [12.0, 4.0, 40.0], true),
        ("over a corner", [8.0, 8.0, 10.0], [12.0, 12.0, 13.0], true),
        (
            "flush at a corner",
            [6.0, 6.0, 10.0],
            [10.0, 10.0, 13.0],
            false,
        ),
        ("flush and over", [8.0, 6.0, 10.0], [12.0, 10.0, 13.0], true),
        (
            "along the side",
            [8.0, -10.0, 10.0],
            [12.0, 10.0, 13.0],
            true,
        ),
        (
            "past three sides",
            [8.0, -12.0, 10.0],
            [12.0, 12.0, 13.0],
            true,
        ),
        ("across", [-2.0, -12.0, 10.0], [2.0, 12.0, 13.0], true),
        // Round the edge, its lower part on the wall.
        ("round the edge", [8.0, 0.0, 5.0], [12.0, 4.0, 13.0], false),
        ("on the wall", [10.0, 0.0, 5.0], [12.0, 4.0, 13.0], false),
    ] {
        let (b, own, under) = with_posts(&cube(), &[block(lo, hi)]);
        assert_eq!(under.is_empty(), !hangs, "{name}");
        heals(name, &b, &own, &cube(), 8000.0);
        if hangs {
            names(name, &b, &less(&own, &under), &under);
        }
    }
    for (name, x, y) in [
        ("round, over the side", 9.0, 0.0),
        ("round, half over", 10.0, 0.0),
        ("round, mostly over", 11.0, 0.0),
        ("round, over a corner", 9.0, 9.0),
    ] {
        let (b, own, under) = with_posts(&cube(), &[cylinder([x, y, 10.0], 2.0, 3.0)]);
        heals(name, &b, &own, &cube(), 8000.0);
        names(name, &b, &less(&own, &under), &under);
    }
}

#[test]
fn a_post_over_the_rim_goes_from_other_stock() {
    let post = || block([8.0, 0.0, 10.0], [12.0, 4.0, 13.0]);
    let join = |a: &Brep, b: Brep| with_posts(a, &[b]).0;
    let disc = cylinder([0.0; 3], 10.0, 10.0);
    let step = join(&cube(), block([10.0, -10.0, -10.0], [14.0, 10.0, 6.0]));
    let two = join(&cube(), block([30.0, 0.0, 0.0], [35.0, 5.0, 5.0]));
    let bore = |x: f64| cut(&cube(), &cylinder([x, 2.0, -20.0], 1.5, 40.0));
    let bored = 8000.0 - 45.0 * PI;
    for (name, stock, post, want) in [
        (
            "a disc, over its seam",
            &disc,
            block([8.0, -2.0, 10.0], [12.0, 2.0, 13.0]),
            1000.0 * PI,
        ),
        (
            "a disc, off its seam",
            &disc,
            block([-2.0, 8.0, 10.0], [2.0, 12.0, 13.0]),
            1000.0 * PI,
        ),
        ("over a lower step", &step, post(), 9280.0),
        ("one of two solids", &two, post(), 8125.0),
        ("beside a hole", &bore(4.0), post(), bored),
    ] {
        let (b, own, under) = with_posts(stock, &[post]);
        assert!(!under.is_empty(), "{name}");
        heals(name, &b, &own, stock, want);
        names(name, &b, &less(&own, &under), &under);
    }
    // Down to the step as well: no underside.
    let (b, own, _) = with_posts(&step, &[block([8.0, 0.0, 6.0], [12.0, 4.0, 13.0])]);
    heals("on both steps", &b, &own, &step, 9280.0);
}

/// Two posts picked together go together, and one leaves the other as it is.
#[test]
fn two_posts_over_the_rim() {
    let posts = [
        block([8.0, 0.0, 10.0], [12.0, 4.0, 13.0]),
        block([8.0, 6.0, 10.0], [12.0, 9.0, 12.0]),
    ];
    let (one, first, _) = with_posts(&cube(), &posts[..1]);
    let (b, own, under) = with_posts(&cube(), &posts);
    assert_eq!((own.len(), under.len()), (12, 2));
    heals("both", &b, &own, &cube(), 8000.0);
    // The gap that failed is the lower post's, the first by its faces.
    let low = less(&under, &less(&own, &first));
    assert_eq!(low.len(), 1);
    names("both", &b, &less(&own, &under), &low);
    let second = less(&own, &first);
    assert_eq!(second.len(), 6);
    heals("the second", &b, &second, &one, 8048.0);
}

/// A post that stands half over a hole and hangs over the rim: the face it stood on closes round
/// the hole, with no cut left in it where the post's foot ran. The pin refuses it, for the
/// hole's round wall.
#[test]
fn a_post_over_a_hole_and_the_rim_leaves_no_cut() {
    let stock = cut(&cube(), &cylinder([5.0, 2.0, -20.0], 1.5, 40.0));
    let (b, own, under) = with_posts(&stock, &[block([5.0, 0.0, 10.0], [12.0, 4.0, 13.0])]);
    assert_eq!(under.len(), 2);
    // The hole's rim keeps the vertex its two arcs meet in, beside the one on the wall's seam.
    assert_eq!(counts(&stock), [7, 15, 10]);
    leaves("over a hole", &b, &own, [7, 16, 11], 8000.0 - 45.0 * PI);
    names("over a hole", &b, &less(&own, &under), &under);
}

/// A wall picked on a block of its own beside the post's picks: that block's bottom lies in the
/// plane of the top the post stands on, and is no underside of the post.
#[test]
fn a_wall_picked_on_another_block_names_nothing_there() {
    for (x, hangs) in [(9.0, false), (12.0, true)] {
        let posts = [
            block([8.0, 0.0, 10.0], [x, 4.0, 13.0]),
            block([30.0, 0.0, 10.0], [33.0, 4.0, 13.0]),
        ];
        let (b, own, _) = with_posts(&cube(), &posts);
        let ends = |f: FaceId| b.face(f).unwrap().uses().map(|u| u.start().point());
        let far = |f: FaceId| ends(f).all(|p| p.x > 29.0);
        let (block, post): (Vec<_>, Vec<_>) = own.iter().copied().partition(|&f| far(f));
        let wall = block
            .into_iter()
            .find(|&f| ends(f).all(|p| p.x < 30.1))
            .unwrap();
        let (under, mut picks): (Vec<_>, Vec<_>) = post
            .into_iter()
            .partition(|&f| hangs && ends(f).all(|p| p.z < 10.1));
        picks.push(wall);
        if hangs {
            assert_eq!(under.len(), 1);
            names("over the rim", &b, &picks, &under);
        } else {
            everywhere(&b, |b, cx| {
                for picks in [picks.clone(), picks.iter().rev().copied().collect()] {
                    let e = delete_faces(b, &picks, cx).unwrap_err();
                    let LocalError::Refused(LocalRefusal::Delete(DeleteRefusal::GapDoesNotClose {
                        faces,
                        ..
                    })) = e
                    else {
                        panic!("{e:?}");
                    };
                    assert_eq!(faces, [wall]);
                }
            });
        }
    }
}
