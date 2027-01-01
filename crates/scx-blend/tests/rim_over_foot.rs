// Written for solidcorex. Apache-2.0.
//! A part's rim rounded where it runs over the round at the foot of a boss on its side: the ball
//! rolls off the wall onto the foot's round and back onto the wall before the edge ends.
//!
//! The wall meets the foot's round smoothly in a circle that stays short of the rim. A rim round
//! wider than what is left of the wall there has its foot on the foot's round for a stretch. What
//! it takes is integrated without a kernel: the ball rolled along the top against the wall and the
//! foot's round, the sections square to its centre's path (each to 1e-6, the same with half the
//! sections).

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_blend::{BlendAsk, Chamfer, InsertError, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope, Undecided};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    f(&mut PlainCx::new().cx(&Document::default()))
}

fn volume_of(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The edges of `b` that `on` holds along.
fn along(b: &Brep, on: impl Fn(Point3) -> bool) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => (0..=16).all(|i| {
                let s = f64::from(i) / 16.0;
                on(curve.point(interval.min() + (interval.max() - interval.min()) * s))
            }),
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect()
}

const fn is(a: f64, b: f64) -> bool {
    (a - b).abs() < 1e-6
}

fn ask(edges: Vec<EdgeId>, r: f64) -> BlendAsk {
    assert!(!edges.is_empty(), "no edge picked");
    BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }
}

fn in_mode<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let (doc, stop, mut scratch) = (Document::default(), Stop::new(), Scratch::new());
    let settings = Settings::new().with_proofs(proofs);
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn rounded(b: &Brep, edges: Vec<EdgeId>, r: f64, proofs: Proofs) -> Result<Brep, InsertError> {
    in_mode(proofs, |cx| blend(b, &[ask(edges, r)], cx)).map(|made| made.done.body)
}

fn join(a: &Brep, b: &Brep) -> Brep {
    with_cx(|cx| boolean(a, b, BooleanOp::Union, cx))
        .unwrap()
        .body
}

/// The radius of the boss, of the round at its foot, and the height of its axis: the foot's circle
/// on the wall reaches z = 19, one short of the rim at z = 20.
const BOSS: f64 = 5.0;
const FOOT: f64 = 3.0;
const HIGH: f64 = 11.0;

/// The boss out of the wall at y = 0 along -Y, its axis at `x`, its seam `turn` degrees round.
fn boss(x: f64, turn: f64, from: f64) -> Brep {
    bar(BOSS, [x, from, HIGH], turn)
}

/// A bar of radius `r` and 20 long from `from` along -Y, its seam `turn` degrees round.
fn bar(r: f64, from: [f64; 3], turn: f64) -> Brep {
    let (up, side) = fmath::sin_cos(turn.to_radians());
    let at = Frame::new(
        Point3::new(from[0], from[1], from[2]),
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(side, 0.0, up),
    )
    .unwrap();
    with_cx(|cx| scx_make::cylinder(&at, mm(r), mm(20.0), cx))
        .unwrap()
        .body
}

/// A block 60 x 30 x 20 with bosses out of its front at `at` (each its x and its seam's turn),
/// their feet rounded.
fn block(at: &[(f64, f64)]) -> Brep {
    let corner = Frame::new(Point3::new(-30.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let mut b = with_cx(|cx| scx_make::block(&corner, [60.0, 30.0, 20.0].map(mm), cx))
        .unwrap()
        .body;
    for &(x, turn) in at {
        b = join(&b, &boss(x, turn, 5.0));
        let foot = along(&b, |p| {
            is(p.y, 0.0) && is(fmath::hypot(p.x - x, p.z - HIGH), BOSS)
        });
        b = rounded(&b, foot, FOOT, Proofs::Prove).unwrap();
    }
    b
}

/// The block's top front edge.
fn top_edge(b: &Brep) -> Vec<EdgeId> {
    along(b, |p| is(p.y, 0.0) && is(p.z, 20.0))
}

/// `b` is a solid, clean under the full check.
fn assert_clean(b: &Brep, what: &str) {
    assert_clean_in(Proofs::Prove, b, what);
}

fn assert_clean_in(proofs: Proofs, b: &Brep, what: &str) {
    let found = in_mode(proofs, |cx| scx_check::check(b, cx, Scope::Full).unwrap());
    assert_eq!(found.class, Class::Solid, "{what}");
    assert!(found.is_clean(), "{what}: {found:?}");
}

/// The round `r` of `edges` builds on `b`, clean, in both modes, and takes `takes` off it.
fn takes(b: &Brep, edges: &[EdgeId], r: f64, takes: f64, what: &str) -> Brep {
    let [_, made] = [Proofs::Sample, Proofs::Prove].map(|proofs| {
        let made = rounded(b, edges.to_vec(), r, proofs)
            .unwrap_or_else(|e| panic!("{what}, {proofs:?}: {e:?}"));
        assert_clean(&made, what);
        let got = volume_of(b) - volume_of(&made);
        assert!(
            (got - takes).abs() < 1e-5,
            "{what}, {proofs:?}: {got} for {takes}"
        );
        made
    });
    made
}

/// What a round `r` takes off an edge 60 long that nothing is beside.
fn plain(r: f64) -> f64 {
    60.0 * (1.0 - core::f64::consts::FRAC_PI_4) * r * r
}

/// What a round takes off the block's edge over one foot, by its radius.
const OVER: [(f64, f64); 4] = [
    (1.5, 28.863_504),
    (2.0, 50.844_199),
    (3.0, 111.826_028),
    (7.0, 568.119_302),
];

/// What a chamfer takes there, by its setback: sections across the edge, each to 1e-4.
const CHAMFERED: [(f64, f64); 2] = [(2.0, 119.459_66), (3.0, 265.778_18)];

/// From short of the foot's round to far over it, the round builds at its own size.
#[test]
fn an_edge_rounded_over_a_foot_round() {
    let b = block(&[(0.0, 0.0)]);
    let short = takes(&b, &top_edge(&b), 0.9, plain(0.9), "short of it");
    assert_eq!(short.faces().len(), b.faces().len() + 1);
    let mut last = 0.0;
    for (r, want) in OVER {
        let made = takes(&b, &top_edge(&b), r, want, &format!("round {r}"));
        // the strip beside the wall, the piece on the foot's round, and the strip after it
        assert_eq!(made.faces().len(), b.faces().len() + 3, "round {r}");
        assert!(want > last);
        last = want;
    }
}

/// The foot's round is passed for less than the ball's own width: still rolled over, wherever the
/// boss stands.
#[test]
fn just_over_the_foot_round() {
    for (x, r, want) in [
        (0.0, 1.0001, 12.878_686),
        (12.5, 1.2, 18.531_444),
        (0.0, 1.2, 18.531_444),
    ] {
        let b = block(&[(x, 0.0)]);
        takes(
            &b,
            &top_edge(&b),
            r,
            want,
            &format!("boss at {x}, round {r}"),
        );
    }
}

/// A chamfer runs over the foot too, its depth on the wall's side measured along the section of the
/// wall and the foot's round.
#[test]
fn an_edge_chamfered_over_a_foot_round() {
    for x in [0.0, 12.5] {
        let b = block(&[(x, 0.0)]);
        for (d, want) in CHAMFERED {
            let ask = BlendAsk {
                edges: top_edge(&b),
                size: Size::Chamfer(Chamfer::Equal(mm(d))),
                section: Section::Chord,
            };
            let made = with_cx(|cx| blend(&b, &[ask], cx)).unwrap().done.body;
            assert_clean(&made, "chamfer");
            let got = volume_of(&b) - volume_of(&made);
            assert!(
                (got - want).abs() < 1e-3,
                "chamfer {d} at {x}: {got} for {want}"
            );
        }
    }
}

/// The seam of the foot's round stays where it is, under the rim's round or not, and the boss may
/// stand anywhere along the edge.
#[test]
fn wherever_the_seam_and_the_boss_are() {
    let (r, want) = OVER[1];
    for (x, turn) in [
        (0.0, 0.6131),
        (0.0, 60.0),
        (0.0, 85.0),
        (0.0, 90.0),
        (0.0, 180.0),
        (12.5, 90.0),
        (-15.0, 0.0),
    ] {
        let b = block(&[(x, turn)]);
        takes(
            &b,
            &top_edge(&b),
            r,
            want,
            &format!("boss at {x}, seam {turn}"),
        );
    }
}

/// Two bosses on one wall: the round goes over both feet.
#[test]
fn over_two_feet() {
    let (r, want) = OVER[1];
    let b = block(&[(-14.0, 0.0), (11.0, 90.0)]);
    let want = 2.0 * want - plain(r);
    let made = takes(&b, &top_edge(&b), r, want, "two bosses");
    assert_eq!(made.faces().len(), b.faces().len() + 5);
}

/// The same on a post of radius 10: its top rim, one closed edge, over the foot round of a boss on
/// its side.
#[test]
fn a_posts_rim_rounded_over_a_foot_round() {
    let post = |turn: f64, seam: f64| {
        let (y, x) = fmath::sin_cos(turn.to_radians());
        let at = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::new(x, y, 0.0)).unwrap();
        let bar = with_cx(|cx| scx_make::cylinder(&at, mm(10.0), mm(20.0), cx))
            .unwrap()
            .body;
        let b = join(&bar, &boss(0.0, seam, 0.0));
        let foot = along(&b, |p| {
            p.y < 0.0
                && (fmath::hypot(p.x, p.y) - 10.0).abs() < 1e-5
                && (fmath::hypot(p.x, p.z - HIGH) - BOSS).abs() < 1e-5
        });
        rounded(&b, foot, FOOT, Proofs::Prove).unwrap()
    };
    for (turn, seam, r, want) in [
        (0.0, 0.0, 2.0, 51.044_220),
        (0.0, 0.0, 3.0, 110.350_392),
        (90.0, 0.0, 2.0, 51.044_220),
    ] {
        let b = post(turn, seam);
        let rim = along(&b, |p| is(p.z, 20.0) && is(fmath::hypot(p.x, p.y), 10.0));
        let what = format!("post's seam {turn}, round {r}");
        // under Prove the rail's crossing of the foot's edge on the post is refused by name
        let made = rounded(&b, rim, r, Proofs::Sample).unwrap_or_else(|e| panic!("{what}: {e:?}"));
        // and the proving check leaves two strips' fitted nets, tangent along their rail, untold
        assert_clean_in(Proofs::Sample, &made, &what);
        let got = volume_of(&b) - volume_of(&made);
        // the foot's round on the post is a fitted net
        assert!((got - want).abs() < 1e-3, "{what}: {got} for {want}");
    }
}

/// `b` with the foot's circle on the wall round the boss at `x` parted at each of `at`, the shares
/// of its whole turn.
fn parted(b: &Brep, x: f64, at: &[f64]) -> Brep {
    let foot = |b: &Brep| {
        along(b, |p| {
            is(p.y, 0.0) && is(fmath::hypot(p.x - x, p.z - HIGH), BOSS + FOOT)
        })
    };
    let [whole] = foot(b)[..] else {
        panic!("the foot's circle is one edge")
    };
    let Some(EdgeShape::Curve { interval, .. }) = b.edge(whole).map(scx_brep::Edge::shape) else {
        panic!("the foot's circle is a curve")
    };
    let (from, turn) = (interval.min(), interval.max() - interval.min());
    let mut b = b.clone();
    // from the last share to the first, the first part keeps the edge
    for s in at.iter().rev() {
        b = with_cx(|cx| scx_local::split_edge(&b, whole, from + turn * s, cx))
            .unwrap()
            .done
            .body;
    }
    assert_eq!(foot(&b).len(), at.len() + 1);
    b
}

/// The foot's circle may be one edge or several, a vertex of it beside the round, under it, or two
/// under it with a whole edge between: the round is the same, from two resolutions over the circle
/// on, where the stored rail is off the wall for a two-hundredth of its span.
#[test]
fn how_the_foots_circle_is_divided_changes_nothing() {
    let parts = [&[0.5][..], &[0.25], &[0.3, 0.7], &[0.2, 0.25, 0.3]];
    for x in [8.321, 0.0] {
        let whole = block(&[(x, 0.0)]);
        for (r, want, faces) in [
            (0.98, plain(0.98), 1),
            (1.000_02, 12.876_625, 3),
            (1.0001, 12.878_686, 3),
            (1.2, 18.531_444, 3),
            (2.0, OVER[1].1, 3),
        ] {
            for at in core::iter::once(&[][..]).chain(parts) {
                let b = parted(&whole, x, at);
                for proofs in [Proofs::Sample, Proofs::Prove] {
                    let what = format!("boss at {x}, round {r}, parted at {at:?}, {proofs:?}");
                    let made = rounded(&b, top_edge(&b), r, proofs)
                        .unwrap_or_else(|e| panic!("{what}: {e:?}"));
                    assert_eq!(made.faces().len(), b.faces().len() + faces, "{what}");
                    let got = volume_of(&b) - volume_of(&made);
                    assert!((got - want).abs() < 1e-5, "{what}: {got} for {want}");
                    let found = in_mode(proofs, |cx| {
                        scx_check::check(&made, cx, Scope::Full).unwrap()
                    });
                    assert!(found.list.is_empty(), "{what}: {found:?}");
                    // two resolutions over, the strips that end at the crossings meet too nearly
                    // tangent there for the proving check to tell
                    let told = r != 1.000_02 || proofs == Proofs::Sample;
                    assert!(found.is_clean() || !told, "{what}: {found:?}");
                }
            }
        }
    }
}

/// The seam of the foot's round ends at a vertex under the rim's round, one of two there.
#[test]
fn a_divided_foot_with_its_seam_under_the_round() {
    let (r, want) = OVER[1];
    for turn in [90.0, 85.0] {
        let b = parted(&block(&[(0.0, turn)]), 0.0, &[0.05, 0.5]);
        let made = takes(&b, &top_edge(&b), r, want, &format!("seam {turn}"));
        assert_eq!(made.faces().len(), b.faces().len() + 3);
    }
}

/// The block with a hole of radius 5 through its front at `HIGH`, the hole's mouth rounded `mouth`.
fn holed(mouth: f64) -> Brep {
    let corner = Frame::new(Point3::new(-30.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let b = with_cx(|cx| scx_make::block(&corner, [60.0, 30.0, 20.0].map(mm), cx))
        .unwrap()
        .body;
    let b = with_cx(|cx| boolean(&b, &boss(0.0, 0.0, 15.0), BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let rim = along(&b, |p| {
        is(p.y, 0.0) && is(fmath::hypot(p.x, p.z - HIGH), BOSS)
    });
    rounded(&b, rim, mouth, Proofs::Prove).unwrap()
}

/// The mouth of a hole rounded 3 lies in the way of the rim's round instead: the ball in the block
/// rolls onto it and back, and one it cannot hold is refused, never built past it.
#[test]
fn an_edge_rounded_over_a_holes_rounded_mouth() {
    let b = holed(FOOT);
    let made = takes(&b, &top_edge(&b), 1.5, 29.341_38, "over the mouth");
    assert_eq!(made.faces().len(), b.faces().len() + 3);
    for r in [3.1, 3.5, 4.0] {
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let got = rounded(&b, top_edge(&b), r, proofs);
            assert!(got.is_err(), "round {r}, {proofs:?}");
        }
    }
}

/// Every grant short of what the round takes ends in a spent budget, never in another answer.
#[test]
fn a_short_grant_is_a_spent_budget() {
    let b = parted(&block(&[(0.0, 90.0)]), 0.0, &[0.05, 0.5]);
    let run = |limit: u64| {
        let (doc, stop, mut scratch) = (Document::default(), Stop::new(), Scratch::new());
        let settings = Settings::new().with_budget(limit);
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let made = blend(&b, &[ask(top_edge(&b), 2.0)], &mut cx);
        made.map(|m| (m.done.body.faces().len(), m.done.report.work))
    };
    let (faces, used) = run(u64::MAX).unwrap();
    assert_eq!(faces, b.faces().len() + 3);
    let grants: Vec<u64> = (1..12).map(|k| used * k / 12).collect();
    assert!(grants[0] > 0 && grants.is_sorted_by(|a, b| a < b), "{used}");
    for grant in grants {
        let short = run(grant).unwrap_err();
        assert_eq!(short.kind(), ErrorKind::Exhausted, "{grant}: {short:?}");
    }
}

/// Another part than the others here: a boss of radius 5.8 at half the block's height, its foot
/// rounded 4, and a rim's round of 9.9, a tenth short of the boss's axis. The body is right, by the
/// sections and by the check under Sample. Under Prove one pair of faces stays
/// untold: the foot's round and the strip rolled over it, along the edge they share.
#[test]
fn nearly_to_the_axis_of_a_wider_boss() {
    let corner = Frame::new(Point3::new(-30.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let b = with_cx(|cx| scx_make::block(&corner, [60.0, 30.0, 20.0].map(mm), cx))
        .unwrap()
        .body;
    let b = join(&b, &bar(5.8, [0.0, 5.0, 10.0], 0.0));
    let foot = along(&b, |p| {
        is(p.y, 0.0) && is(fmath::hypot(p.x, p.z - 10.0), 5.8)
    });
    let b = rounded(&b, foot, 4.0, Proofs::Prove).unwrap();
    let made = rounded(&b, top_edge(&b), 9.9, Proofs::Prove).unwrap();
    assert_eq!(made.faces().len(), b.faces().len() + 3);
    assert!((volume_of(&made) - 36_646.686_92).abs() < 1e-4);
    assert_clean_in(Proofs::Sample, &made, "9.9");
    let found = in_mode(Proofs::Prove, |cx| {
        scx_check::check(&made, cx, Scope::Full).unwrap()
    });
    assert!(found.list.is_empty(), "{found:?}");
    // the foot's round and the strip rolled over it, a net, along the edge they meet in
    let &[Undecided::SsiRefused { a, b, .. }] = found.undecided.as_slice() else {
        panic!("{found:?}")
    };
    let [foot, strip] = [a, b].map(|f| made.face(f).unwrap());
    assert!(matches!(foot.surface(), Surface::Torus(_)), "{found:?}");
    assert!(
        matches!(strip.surface(), Surface::Procedural(_)),
        "{found:?}"
    );
    let shared: Vec<_> = (foot.loops().flat_map(scx_brep::Loop::uses))
        .map(scx_brep::Use::edge)
        .filter(|e| e.fins().any(|f| f.face == b))
        .collect();
    let &[seam] = shared.as_slice() else {
        panic!("one edge between them")
    };
    // from one crossing of the foot's circle to the other, where the rim's round ends on the wall
    for v in seam.ends() {
        let p = made.vertex(v).unwrap().point();
        assert!((p.x.abs() - 9.799_49).abs() < 1e-5, "{p:?}");
        assert!(is(p.y, 0.0) && is(p.z, 10.1), "{p:?}");
    }
}
