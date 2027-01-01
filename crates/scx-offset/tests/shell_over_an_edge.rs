// Written for solidcorex. Apache-2.0.
//! A pin or a block that stands over the edge of a pocket, or over the body's own edge, shelled inward
//! (issues 2651 and 2765, rows `PF12020` and `PF10439`, `crate::straddle`).
//!
//! The block is 60 x 40 x 20 with a corner at the origin, the pocket 20 x 10 from (20, 15), 12 deep.
//! What stands over the pocket's edge at y = 25 reaches `over` past it, from z = 19 to 23. By hand, with
//! the front open and a wall `w`: the block's hollow is a box less the pocket grown by `w`; a pin of
//! radius `r` has a hollow of its own, `r - w` round and `2 w` lower than the pin, and one more piece where
//! it reaches more than `2 w` past the edge: over the block's hollow the pin's runs down into it.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use std::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document, Face, FaceId};
use scx_check::{Class, Scope, check};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, OffsetError, shell};

const MODES: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];

fn with<R>(settings: Settings, stop: &Stop, f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let (d, mut scratch) = (Document::default(), Scratch::new());
    f(&mut Cx::new(&d, &settings, &mut scratch, stop, &NoTrace))
}

fn with_cx<R>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    with(Settings::new().with_proofs(proofs), &Stop::new(), f)
}

fn boxed(low: [f64; 3], high: [f64; 3]) -> Brep {
    let at = Frame::new(Point3::new(low[0], low[1], low[2]), Vec3::Z, Vec3::X).unwrap();
    let size = [0, 1, 2].map(|i| Length::from_mm(high[i] - low[i]));
    with_cx(Proofs::Sample, |cx| {
        scx_make::block(&at, size, cx).unwrap().body
    })
}

/// A pin of radius 2.5 and height 4 up from (30, y, 19), its seam `turn` radians round from x.
fn pin(y: f64, turn: f64) -> Brep {
    round([30.0, y, 19.0], 2.5, 4.0, turn)
}

fn round([x, y, z]: [f64; 3], r: f64, h: f64, turn: f64) -> Brep {
    let seam = Vec3::new(fmath::cos(turn), fmath::sin(turn), 0.0);
    let at = Frame::new(Point3::new(x, y, z), Vec3::Z, seam).unwrap();
    let (r, h) = (Length::from_mm(r), Length::from_mm(h));
    with_cx(Proofs::Sample, |cx| {
        scx_make::cylinder(&at, r, h, cx).unwrap().body
    })
}

fn op(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    with_cx(Proofs::Sample, |cx| boolean(a, b, op, cx).unwrap().body)
}

fn pocketed() -> Brep {
    let block = boxed([0.0; 3], [60.0, 40.0, 20.0]);
    let pocket = boxed([20.0, 15.0, 8.0], [40.0, 25.0, 30.0]);
    op(&block, &pocket, BooleanOp::Subtract)
}

fn vol(b: &Brep) -> f64 {
    let (acc, stop) = (RelAccuracy::new(1e-12).unwrap(), Stop::new());
    let mut budget = Budget::unlimited();
    volume(b, acc, &mut Scratch::new(), &mut budget, &stop)
        .unwrap()
        .value
}

/// The faces of `b` that lie whole in the plane where coordinate `k` is `at`.
fn on(b: &Brep, k: usize, at: f64) -> Vec<FaceId> {
    let there = |p: Point3| ([p.x, p.y, p.z][k] - at).abs() < 1e-9;
    b.faces()
        .filter(|f| f.uses().all(|u| there(u.start().point())))
        .map(Face::id)
        .collect()
}

fn shelled(b: &Brep, wall: f64, proofs: Proofs) -> Result<Brep, OffsetError> {
    let front = on(b, 1, 0.0);
    assert_eq!(front.len(), 1);
    let t = Length::from_mm(-wall);
    with_cx(proofs, |cx| {
        shell(b, &front, t, Join::Extend, cx).map(|d| d.body)
    })
}

fn sound(b: &Brep, proofs: Proofs, what: &str) {
    let r = with_cx(proofs, |cx| check(b, cx, Scope::Full)).unwrap();
    assert!(r.is_clean() && r.class == Class::Solid, "{what}: {r:?}");
}

/// A circle's segment of height `h`.
fn segment(r: f64, h: f64) -> f64 {
    let d = r - h;
    r * r * fmath::acos(d / r) - d * (r * r - d * d).sqrt()
}

/// The volume of the shell with a pin over the edge by `over` (module docs), for a wall above 0.5.
fn by_hand(over: f64, w: f64) -> f64 {
    let (r, h) = (2.5, 4.0);
    // the pin is in the block from z = 19 to 20 past the edge
    let body = 48_000.0 - 2_400.0 + PI * r * r * h - segment(r, over);
    let hollow = (60.0 - 2.0 * w) * (40.0 - w) * (20.0 - 2.0 * w);
    let hollow = hollow - (20.0 + 2.0 * w) * (10.0 + 2.0 * w) * 12.0;
    let own = PI * (r - w).max(0.0) * (r - w).max(0.0) * (h - 2.0 * w).max(0.0);
    // from the block's hollow at 20 - w up to the pin's at 19 + w, or to the pin's top
    let down = if over > 2.0 * w {
        segment(r - w, over - 2.0 * w) * ((19.0 + w).min(23.0 - w) - (20.0 - w))
    } else {
        0.0
    };
    body - hollow - own - down
}

#[test]
fn the_shell_of_the_issue_builds_wherever_the_pins_seam_is() {
    let block = pocketed();
    assert!((by_hand(0.5, 1.5) - 11_955.876_342).abs() < 1e-6);
    // the foot's corners are 36.87 degrees either side of y, and 0.6131, 0.613 and a quarter turn are
    // where seams are put
    let turns = [0.0, 0.6131, 0.613, PI / 2.0, 0.9, 2.0, 4.0];
    for (i, turn) in turns.into_iter().enumerate() {
        let pin = pin(23.0, turn);
        let b = if i % 2 == 0 {
            op(&block, &pin, BooleanOp::Union)
        } else {
            op(&pin, &block, BooleanOp::Union)
        };
        for proofs in MODES {
            let made = shelled(&b, 1.5, proofs).unwrap();
            let what = format!("seam at {turn}, {proofs:?}");
            sound(&made, proofs, &what);
            let (got, want) = (vol(&made), by_hand(0.5, 1.5));
            assert!((got - want).abs() < 1e-7 * want, "{what}: {got}, {want}");
            // three more than the block's 21 for the pin, and three for its own hollow
            assert_eq!(made.faces().count(), 27, "{what}");
        }
    }
}

#[test]
fn a_pin_far_or_a_little_over_the_edge_has_the_volume_worked_out_by_hand() {
    let block = pocketed();
    for over in [0.1, 0.5, 1.0, 1.5, 2.0, 2.4] {
        let b = op(&block, &pin(22.5 + over, 0.3), BooleanOp::Union);
        // at 2 the pin's hollow has no height, at 2.5 no width either
        for w in [0.75, 1.0, 1.5, 2.0, 2.5, 3.0] {
            let what = format!("{over} over the edge, wall {w}");
            let made = shelled(&b, w, Proofs::Sample).unwrap_or_else(|e| panic!("{what}: {e:?}"));
            sound(&made, Proofs::Sample, &what);
            let (got, want) = (vol(&made), by_hand(over, w));
            assert!((got - want).abs() < 1e-7 * want, "{what}: {got}, {want}");
        }
    }
}

/// The area, seen along the axis, of the way from a pin of radius `r` into a body whose wall is `c` from the
/// axis, the axis on the open side: the strip and the triangle less what lies within `w` of the two
/// corner lines, and less the pin's own hollow.
fn way(r: f64, c: f64, w: f64) -> f64 {
    let half = (r * r - c * c).sqrt();
    let turn = fmath::acos(c / r);
    half * c + 2.0 * half * w - w * w * (PI - turn) - (r - w) * (r - w) * turn
}

/// The pin goes 10 deep down the pocket's wall and 3 wide into it: a hollow goes through there from the pin into
/// the block, rounded about the two lines where the pin's side leaves the wall (issue 2651).
#[test]
fn a_way_into_the_block_wider_than_the_walls_is_rounded_beside_the_pin() {
    for (over, turn) in [(0.5, 0.0), (0.5, 0.6131), (0.7, 2.0), (0.3, 4.0)] {
        for z in [10.0, 15.0] {
            let pin = round([30.0, 22.5 + over, z], 2.5, 23.0 - z, turn);
            let b = op(&pocketed(), &pin, BooleanOp::Union);
            for (w, proofs) in [(0.4, MODES[0]), (0.4, MODES[1]), (0.9, MODES[1])] {
                let c = 2.5 - over;
                let what = format!("{over} over, from {z}, wall {w}, seam {turn}, {proofs:?}");
                let wide = 2.0 * (6.25 - c * c).sqrt();
                let through = wide > 2.0 * w && over <= 2.0 * w;
                let made = shelled(&b, w, proofs).unwrap_or_else(|e| panic!("{what}: {e:?}"));
                sound(&made, proofs, &what);
                let body = 45_600.0 + PI * 6.25 * (23.0 - z) - segment(2.5, over) * (20.0 - z);
                let block = (60.0 - 2.0 * w) * (40.0 - w) * (20.0 - 2.0 * w)
                    - (20.0 + 2.0 * w) * (10.0 + 2.0 * w) * 12.0;
                let own = PI * (2.5 - w) * (2.5 - w) * (23.0 - z - 2.0 * w);
                let deep = 20.0 - z - 2.0 * w;
                let between = if through { way(2.5, c, w) * deep } else { 0.0 };
                let (got, want) = (vol(&made), body - block - own - between);
                assert!((got - want).abs() < 1e-7 * want, "{what}: {got}, {want}");
            }
        }
    }
}

/// A post over the corner of a block and one over the corner of a pocket: the way runs round the corner.
/// What is between the post's hollow and the block's is a polygon less three sectors.
#[test]
fn a_way_over_a_corner_goes_round_it() {
    type P = [f64; 2];
    let sector = |at: P, a: P, b: P| {
        let (u, v) = ([a[0] - at[0], a[1] - at[1]], [b[0] - at[0], b[1] - at[1]]);
        let turn = fmath::atan2(u[0] * v[1] - u[1] * v[0], u[0] * v[0] + u[1] * v[1]);
        0.5 * turn.abs() * (u[0] * u[0] + u[1] * u[1])
    };
    let (r, w) = (4.0, 1.5);
    // the axis, as far outside both walls of the block's corner, and outside both of the pocket's
    for (outer, off) in [(true, 1.2), (false, 1.5)] {
        let (body, at, h) = if outer {
            (
                boxed([0.0; 3], [50.0, 36.0, 18.0]),
                [50.0 + off, 36.0 + off],
                14.0,
            )
        } else {
            let block = boxed([0.0; 3], [50.0, 36.0, 18.0]);
            let pocket = boxed([14.0, 12.0, 4.0], [34.0, 25.0, 30.0]);
            let b = op(&block, &pocket, BooleanOp::Subtract);
            (b, [34.0 - off, 25.0 - off], 14.0)
        };
        let b = op(
            &body,
            &round([at[0], at[1], 8.0], r, h, 0.3),
            BooleanOp::Union,
        );
        // about the axis, the block where x or y is `off` and more (pocket), or both are (outer)
        let far = (r * r - off * off).sqrt();
        let (l, k) = if outer {
            ([off, far], off + w)
        } else {
            ([off, -far], off + w)
        };
        let (a, t) = ([l[0] * 0.625, l[1] * 0.625], [l[0] + w, l[1]]);
        // half of it, by the diagonal
        let shoelace: f64 = [[0.0, 0.0], a, l, t, [k, k]]
            .windows(2)
            .map(|p| 0.5 * (p[0][0] * p[1][1] - p[0][1] * p[1][0]))
            .sum();
        let half = shoelace.abs()
            - sector(l, a, t)
            - sector(
                [0.0; 2],
                a,
                [1.0, 1.0].map(|d| d * (r - w) / 2.0_f64.sqrt()),
            );
        let between = 2.0 * half * (18.0 - 8.0 - 2.0 * w);
        // what the post covers of the block's section
        let corner = [off, off];
        let covered = 2.0
            * (sector([0.0; 2], l, [1.0, 1.0].map(|d| d * r / 2.0_f64.sqrt()))
                - 0.5 * (l[0] * corner[1] - l[1] * corner[0]).abs());
        let solid = vol(&body) + PI * r * r * h - covered * 10.0;
        let own = PI * (r - w) * (r - w) * (h - 2.0 * w);
        let block = 47.0 * 34.5 * 15.0 - if outer { 0.0 } else { 23.0 * 16.0 * 14.0 };
        for proofs in MODES {
            let what = format!("outer {outer}, {proofs:?}");
            let made = shelled(&b, w, proofs).unwrap_or_else(|e| panic!("{what}: {e:?}"));
            sound(&made, proofs, &what);
            let (got, want) = (vol(&made), solid - own - block - between);
            assert!(
                (got - want).abs() < 1e-7 * want,
                "{what}: {got}, {want}, {between}"
            );
        }
    }
}

/// A pin over the opposite edge has a hollow of its own as the first has, and a pin of radius 1 beside them,
/// on the top alone, holds none: the wall is wider than it.
#[test]
fn what_stands_beside_the_pin_is_shelled_with_it() {
    let one = op(&pocketed(), &pin(23.0, 0.3), BooleanOp::Union);
    let both = op(
        &one,
        &round([24.0, 17.0, 19.0], 2.5, 4.0, 0.0),
        BooleanOp::Union,
    );
    let all = op(
        &both,
        &round([10.0, 30.0, 19.0], 1.0, 5.0, 0.0),
        BooleanOp::Union,
    );
    let made = shelled(&all, 1.5, Proofs::Sample).unwrap();
    sound(&made, Proofs::Sample, "two pins and a thin one");
    let second = PI * 2.5 * 2.5 * 4.0 - segment(2.5, 0.5) - PI;
    let want = by_hand(0.5, 1.5) + second + 4.0 * PI;
    let got = vol(&made);
    assert!((got - want).abs() < 1e-7 * want, "{got}, {want}");
}

/// Over the pocket's corner at (20, 25) the pin meets two walls, and the block goes on past either. The
/// volume is from areas of level sections, summed without a kernel (`2.4` past y = 25, wall 1).
#[test]
fn a_pin_over_a_corner_of_the_pocket_opens_into_the_block() {
    let b = op(
        &pocketed(),
        &round([22.0, 24.9, 19.0], 2.5, 4.0, 0.3),
        BooleanOp::Union,
    );
    let made = shelled(&b, 1.0, Proofs::Sample).unwrap();
    sound(&made, Proofs::Sample, "over the corner");
    let (got, want) = (vol(&made), 8_105.963_884);
    assert!((got - want).abs() < 2e-6, "{got}, {want}");
}

/// A square block over the edge, thicker than the wall leaves room in, and over the body's own edge.
#[test]
fn a_block_over_an_edge_shells() {
    // 5 x 5 x 4 over the pocket's edge by 0.5, 1 deep in the block there: no hollow at a wall of 2.6
    let b = op(
        &pocketed(),
        &boxed([27.5, 20.5, 19.0], [32.5, 25.5, 23.0]),
        BooleanOp::Union,
    );
    let made = shelled(&b, 2.6, Proofs::Sample).unwrap();
    sound(&made, Proofs::Sample, "a square block");
    let body = 48_000.0 - 2_400.0 + 100.0 - 2.5;
    let hollow = 54.8 * 37.4 * 14.8 - 25.2 * 15.2 * 12.0;
    let got = vol(&made);
    assert!(
        (got - (body - hollow)).abs() < 1e-7 * got,
        "{got}, {}",
        body - hollow
    );

    // a pin over the block's back edge, 0.5 into it, whose hollow stands apart
    let block = boxed([0.0; 3], [60.0, 40.0, 20.0]);
    let b = op(
        &block,
        &round([30.0, 42.0, 19.0], 2.5, 4.0, 0.3),
        BooleanOp::Union,
    );
    let made = shelled(&b, 1.5, Proofs::Sample).unwrap();
    sound(&made, Proofs::Sample, "over the back edge");
    let body = 48_000.0 + PI * 25.0 - segment(2.5, 0.5);
    let want = body - 57.0 * 38.5 * 17.0 - PI;
    let got = vol(&made);
    assert!((got - want).abs() < 1e-7 * want, "{got}, {want}");
}

/// The pocket's block with a pin of radius 2.5 that stands on (30, 23) at the height `z`, `h` long, its
/// axis tipped by `tip` towards y.
fn tipped(z: f64, h: f64, tip: f64) -> Brep {
    let axis = Vec3::new(0.0, fmath::sin(tip), fmath::cos(tip));
    let at = Frame::new(Point3::new(30.0, 23.0, z), axis, Vec3::X).unwrap();
    let (r, h) = (Length::from_mm(2.5), Length::from_mm(h));
    let pin = with_cx(Proofs::Sample, |cx| {
        scx_make::cylinder(&at, r, h, cx).unwrap().body
    });
    op(&pocketed(), &pin, BooleanOp::Union)
}

/// The pin goes 5 deep down the pocket's wall and 3 wide into it, so a hollow of a wall of 1 would go through,
/// and its moved side stays 1.5 short of the moved wall. Leaning by a hair it would come to it 100 000
/// further along: that is not a meeting. With the pin only 1 deep there is no way through, and it shells
/// as the upright one does.
#[test]
fn a_pin_that_leans_by_a_hair_is_read_as_the_upright_one() {
    let hair = scx_num::math::EFF_ZERO_RAD;
    for tip in [0.0, hair * 0.9, hair * 1.1, 1e-5, 1e-3, 0.02] {
        for tip in [tip, -tip] {
            let (deep, shallow) = (tipped(15.0, 8.0, tip), tipped(19.0, 4.0, tip));
            for proofs in MODES {
                let made = shelled(&deep, 1.0, proofs);
                if tip == 0.0 {
                    sound(&made.unwrap(), proofs, "upright");
                    continue;
                }
                assert!(
                    matches!(made, Err(OffsetError::Unsupported(_))),
                    "{tip}, {proofs:?}: {made:?}"
                );
            }
            let what = format!("1 deep, tipped by {tip}");
            let made =
                shelled(&shallow, 1.0, Proofs::Sample).unwrap_or_else(|e| panic!("{what}: {e:?}"));
            sound(&made, Proofs::Sample, &what);
            // what the lean moves is under the pin's side times how far its ends go
            let (got, want) = (vol(&made), by_hand(0.5, 1.0));
            assert!(
                (got - want).abs() < 1e-7 * want + 60.0 * tip.abs(),
                "{what}: {got}, {want}"
            );
        }
    }
}

/// Issue 2765: a bar of radius 5 and length 24 lies across the edge y = 0, z = 20 of a 40 x 40 x 20 block, its
/// middle 2 above the edge, `tilt` down and `lean` to the side.
fn barred(tilt: f64, lean: f64) -> Brep {
    let d = Vec3::new(
        fmath::sin(lean),
        -fmath::cos(lean) * fmath::cos(tilt),
        -fmath::cos(lean) * fmath::sin(tilt),
    );
    let from = Point3::new(20.0, 0.0, 22.0) - d * 12.0;
    let x = Vec3::new(d.y, -d.x, 0.0);
    let at = Frame::new(from, d, x).unwrap();
    let (r, h) = (Length::from_mm(5.0), Length::from_mm(24.0));
    let bar = with_cx(Proofs::Sample, |cx| {
        scx_make::cylinder(&at, r, h, cx).unwrap().body
    });
    op(&boxed([0.0; 3], [40.0, 40.0, 20.0]), &bar, BooleanOp::Union)
}

/// Wall 2. With the top open the bar's hollow runs into the block's, and the volume is an integral over the
/// bar's chords, summed without a kernel. With another face open, or none, the bar's moved side stays short of
/// the moved top inside the block, over a piece of the top more than two walls wide both ways: a
/// hollow would run through there, and two hollows with a film between them are not the shell.
#[test]
fn a_bar_across_an_edge_is_shelled_where_its_hollow_meets_the_blocks() {
    let b = barred(PI / 9.0, PI / 12.0);
    for proofs in MODES {
        let made = with_cx(proofs, |cx| {
            let t = Length::from_mm(-2.0);
            shell(&b, &on(&b, 2, 20.0), t, Join::Extend, cx)
                .unwrap()
                .body
        });
        sound(&made, proofs, "a bar");
        let (got, want) = (vol(&made), 9_905.083_9);
        assert!((got - want).abs() < 2e-4, "{proofs:?}: {got}, {want}");
    }
    for (tilt, lean) in [(PI / 9.0, PI / 12.0), (PI / 4.0, 0.0)] {
        let b = barred(tilt, lean);
        for open in [on(&b, 1, 0.0), on(&b, 2, 0.0), Vec::new()] {
            // at 45 degrees the two do meet where the front is open, just
            if tilt > 0.7 && open == on(&b, 1, 0.0) {
                continue;
            }
            let made = with_cx(Proofs::Sample, |cx| {
                shell(&b, &open, Length::from_mm(-2.0), Join::Extend, cx).map(|d| d.body)
            });
            assert!(
                matches!(made, Err(OffsetError::Unsupported(_))),
                "{tilt}, {lean}, {open:?}: {made:?}"
            );
        }
    }
}

/// The level bar's hollow goes into the block under it, rounded about the two lines where its side leaves the top.
#[test]
fn a_level_bar_across_an_edge_opens_into_the_block() {
    let b = barred(0.0, 0.0);
    let body = 32_000.0 + PI * 25.0 * 24.0 - segment(5.0, 3.0) * 12.0;
    let (front, bottom) = (on(&b, 1, 0.0), on(&b, 2, 0.0));
    for (open, block, deep) in [
        (front, 36.0 * 38.0 * 16.0, 10.0),
        (bottom, 36.0 * 36.0 * 18.0, 8.0),
        (Vec::new(), 36.0 * 36.0 * 16.0, 8.0),
    ] {
        for proofs in MODES {
            let what = format!("{open:?}, {proofs:?}");
            let made = with_cx(proofs, |cx| {
                shell(&b, &open, Length::from_mm(-2.0), Join::Extend, cx).map(|d| d.body)
            })
            .unwrap_or_else(|e| panic!("{what}: {e:?}"));
            sound(&made, proofs, &what);
            let want = body - block - PI * 9.0 * 20.0 - way(5.0, 2.0, 2.0) * deep;
            let got = vol(&made);
            assert!((got - want).abs() < 1e-7 * want, "{what}: {got}, {want}");
        }
    }
}

/// The pin is 4 high, so a wall a little under 2 leaves it a hollow of `left`: under the resolution there is
/// none, and the shell says so; over it there is one.
#[test]
fn a_hollow_thinner_than_the_resolution_is_left_out_and_said() {
    let b = op(&pocketed(), &pin(23.0, 0.3), BooleanOp::Union);
    for (left, shells) in [(0.0, 2), (5e-6, 2), (1e-3, 4)] {
        let wall = 2.0 - left / 2.0;
        with_cx(Proofs::Sample, |cx| {
            let t = Length::from_mm(-wall);
            let front = on(&b, 1, 0.0);
            let made = shell(&b, &front, t, Join::Extend, cx).unwrap();
            // the block's hollow opens to the front, and the pin's, a void, has a shell on either side
            assert_eq!(made.body.shells().count(), shells, "{left}");
            let said = (made.report.warnings.iter())
                .filter(|w| matches!(w.kind, WarningKind::FeatureRemoved { .. }))
                .count();
            assert_eq!(said, usize::from(left > 0.0 && shells == 2), "{left}");
            assert_eq!(made.body.removed().len(), said, "{left}");
            let (got, want) = (vol(&made.body), by_hand(0.5, wall));
            assert!((got - want).abs() < 1e-7 * want, "{left}: {got}, {want}");
        });
    }
}

/// `n` pins in a row over the edge of one long pocket are taken off one by one and put back: the volume is
/// by hand, and four times as many cost no more than sixteen times the work.
#[test]
fn many_pins_over_one_edge_are_shelled_together() {
    let row = |n: u32| {
        let long = 30.0 + 10.0 * f64::from(n);
        let block = boxed([0.0; 3], [long, 40.0, 20.0]);
        let pocket = boxed([20.0, 15.0, 8.0], [long - 10.0, 25.0, 30.0]);
        let mut b = op(&block, &pocket, BooleanOp::Subtract);
        for i in 0..n {
            let x = 25.0 + 10.0 * f64::from(i);
            b = op(&b, &round([x, 23.0, 19.0], 2.5, 4.0, 0.3), BooleanOp::Union);
        }
        let made = with_cx(Proofs::Sample, |cx| {
            let t = Length::from_mm(-1.5);
            shell(&b, &on(&b, 1, 0.0), t, Join::Extend, cx).unwrap()
        });
        sound(&made.body, Proofs::Sample, &format!("{n} pins"));
        let wide = long - 30.0;
        let own = PI * 2.5 * 2.5 * 4.0 - segment(2.5, 0.5) - PI;
        let hollow = (long - 3.0) * 38.5 * 17.0 - (wide + 3.0) * 13.0 * 12.0;
        let want = long * 800.0 - wide * 120.0 + f64::from(n) * own - hollow;
        let got = vol(&made.body);
        assert!((got - want).abs() < 1e-7 * want, "{n}: {got}, {want}");
        made.report.work
    };
    let (few, many) = (row(3), row(12));
    assert!(many <= 16 * few, "{few}, {many}");
}

/// Twice the wall is what the pin reaches past the edge: its hollow and the block's touch at the one point
/// (30, 25.5, 19.5). The body is built as it is, and says so.
#[test]
fn hollows_that_touch_at_a_point_are_said() {
    let b = op(&pocketed(), &pin(23.5, 0.3), BooleanOp::Union);
    with_cx(Proofs::Sample, |cx| {
        let wall = Length::from_mm(-0.5);
        let made = shell(&b, &on(&b, 1, 0.0), wall, Join::Extend, cx).unwrap();
        let (got, want) = (vol(&made.body), by_hand(1.0, 0.5));
        assert!((got - want).abs() < 1e-7 * want, "{got}, {want}");
        let said: Vec<_> = (made.report.warnings.iter())
            .filter_map(|w| match w.kind {
                WarningKind::Pinched { at } => Some(at.map(scx_brep::op::Mm::mm)),
                _ => None,
            })
            .collect();
        assert_eq!(said.len(), 1, "{said:?}");
        for (x, y) in said[0].into_iter().zip([30.0, 25.5, 19.5]) {
            assert!((x - y).abs() < 1e-5, "{said:?}");
        }
    });
}

/// What the shell says it did is enough to make it, one unit less is not, and a stop is a stop.
#[test]
fn the_work_is_counted_and_a_stop_is_heard() {
    let b = op(&pocketed(), &pin(23.0, 0.0), BooleanOp::Union);
    let front = on(&b, 1, 0.0);
    let run = |limit: Option<u64>, stop: &Stop| {
        let settings = Settings::new().with_proofs(Proofs::Sample);
        let settings = limit.map_or(settings, |n| settings.with_budget(n));
        with(settings, stop, |cx| {
            shell(&b, &front, Length::from_mm(-1.5), Join::Extend, cx).map(|d| d.report.work)
        })
    };
    let all = run(None, &Stop::new()).unwrap();
    assert_eq!(run(Some(all), &Stop::new()).unwrap(), all);
    for part in [all / 4, all / 2, all * 3 / 4, all - 1] {
        let short = run(Some(part), &Stop::new());
        assert!(
            matches!(&short, Err(e) if e.kind() == scx_num::error::ErrorKind::Exhausted),
            "{part} of {all}: {short:?}"
        );
    }
    let stop = Stop::new();
    stop.set();
    assert!(matches!(run(None, &stop), Err(OffsetError::Stopped)));
}

#[test]
fn zz_sweep() {
    let block = boxed([0.0; 3], [50.0, 36.0, 18.0]);
    let pocket = boxed([14.0, 12.0, 4.0], [34.0, 24.0, 30.0]);
    let base = op(&block, &pocket, BooleanOp::Subtract);
    let (mut n, mut good) = (0, 0);
    for r in [1.5_f64, 2.2, 3.0, 4.5] {
        for over in [0.05_f64, 0.3, 0.8, 1.0, 1.7, 2.6, 4.0] {
            for z in [4.5, 8.0, 12.0, 15.0, 17.0] {
                for w in [0.3, 0.5, 0.8, 1.2, 1.5] {
                    if over >= 2.0 * r || 24.0 + over - 2.0 * r < 12.0 + 2.0 * w {
                        continue;
                    }
                    let c = r - over;
                    let half = (r * r - c * c).max(0.0).sqrt();
                    if r <= w || half <= w || over > 2.0 * w || 18.0 - z <= 2.0 * w {
                        continue;
                    }
                    n += 1;
                    let seam = [0.0, 0.6131, PI / 2.0, 3.0, fmath::acos(half / r)][n % 5];
                    let (x, h) = ([24.0, 20.0, 28.7][n % 3], 23.0 - z);
                    let pin = round([x, 24.0 - c, z], r, h, seam);
                    let b = op(&base, &pin, BooleanOp::Union);
                    let proofs = MODES[n % 2];
                    let body = 50.0 * 36.0 * 18.0 - 20.0 * 12.0 * 14.0 + PI * r * r * h
                        - segment(r, over) * (18.0 - z);
                    let hollow = (50.0 - 2.0 * w) * (36.0 - w) * (18.0 - 2.0 * w)
                        - (20.0 + 2.0 * w) * (12.0 + 2.0 * w) * 14.0;
                    let want = body
                        - hollow
                        - PI * (r - w) * (r - w) * (h - 2.0 * w)
                        - way(r, c, w) * (18.0 - z - 2.0 * w);
                    let what =
                        format!("SWEEP r {r} over {over} z {z} w {w} seam {seam:.3} {proofs:?}");
                    match shelled(&b, w, proofs) {
                        Ok(made) => {
                            let clean = with_cx(proofs, |cx| check(&made, cx, Scope::Full))
                                .unwrap()
                                .is_clean();
                            let d = vol(&made) - want;
                            if clean && d.abs() < 1e-7 * want {
                                good += 1;
                            } else {
                                println!("{what}: BAD clean {clean} by {d:.6}");
                            }
                        }
                        Err(e) => println!(
                            "{what}: {}",
                            format!("{e:?}").chars().take(160).collect::<String>()
                        ),
                    }
                }
            }
        }
    }
    println!("SWEEP {good} of {n} right");
}

#[test]
fn zz_how() {
    let deep = op(
        &pocketed(),
        &round([30.0, 23.0, 15.0], 2.5, 8.0, 0.0),
        BooleanOp::Union,
    );
    let flat = op(&pocketed(), &pin(23.0, 0.0), BooleanOp::Union);
    for (name, b) in [("deep", &deep), ("flat", &flat)] {
        let front = on(b, 1, 0.0);
        let all: Vec<FaceId> = b.faces().map(Face::id).collect();
        let twin = scx_bodyq::nurbs_twin_of(b, &all).unwrap().body;
        let doc = Document::default();
        let mut draft = b.clone().edit();
        let turn = scx_num::math::Affine::rotation(
            Point3::new(3.0, 1.0, 2.0),
            Vec3::new(1.0, 2.0, -0.7),
            0.83,
        )
        .unwrap();
        draft.transform(&turn, &doc).unwrap();
        let turned = draft.finish(&doc).unwrap().0;
        for (how, b) in [("splines", &twin), ("turned", &turned)] {
            for proofs in MODES {
                for promote in [false, true] {
                    let settings = Settings::new()
                        .with_proofs(proofs)
                        .with_geometry_promotion_disabled(promote);
                    let made = with(settings, &Stop::new(), |cx| {
                        shell(b, &front, Length::from_mm(-1.0), Join::Extend, cx).map(|d| d.body)
                    });
                    match made {
                        Ok(m) => println!(
                            "HOW {name} {how} {proofs:?} {promote} {} clean {}",
                            vol(&m),
                            with_cx(proofs, |cx| check(&m, cx, Scope::Full))
                                .unwrap()
                                .is_clean()
                        ),
                        Err(e) => println!(
                            "HOW {name} {how} {proofs:?} {promote} {}",
                            format!("{e:?}").chars().take(200).collect::<String>()
                        ),
                    }
                }
            }
        }
    }
    // a hole in the block near the pin, 0.5 to 3 behind the way
    for gap in [0.5, 0.99, 1.0, 1.5, 3.0] {
        let b = op(
            &deep,
            &round([30.0, 26.0 + gap + 2.0, -1.0], 2.0, 30.0, 0.0),
            BooleanOp::Subtract,
        );
        let made = shelled(&b, 1.0, MODES[1]);
        println!(
            "HOLE {gap} {:?}",
            made.map(|m| (
                vol(&m),
                vol(&b),
                with_cx(MODES[1], |cx| check(&m, cx, Scope::Full))
                    .unwrap()
                    .is_clean()
            ))
            .map_err(|e| format!("{e:?}").chars().take(160).collect::<String>())
        );
    }
}

#[test]
fn zz_seam() {
    use scx_local::delete_faces;
    let corner = fmath::acos(1.5 / 2.5);
    for z in [15.0, 19.0] {
        for (k, turn) in [
            corner,
            corner + 1e-9,
            corner + 1e-7,
            corner + 2e-6,
            corner + 1e-5,
            corner + 1e-4,
            PI - corner,
        ]
        .into_iter()
        .enumerate()
        {
            let pin = round([30.0, 23.0, z], 2.5, 23.0 - z, turn);
            let b = op(&pocketed(), &pin, BooleanOp::Union);
            let own: Vec<FaceId> = b
                .faces()
                .filter(|f| {
                    f.uses().all(|u| {
                        let p = u.start().point();
                        (p.x - 30.0).hypot(p.y - 23.0) < 2.6
                    })
                })
                .map(Face::id)
                .collect();
            let short = |e: String| e.chars().take(200).collect::<String>();
            let rest = with_cx(MODES[1], |cx| delete_faces(&b, &own, cx).map(|d| d.body));
            println!(
                "SEAM {z} {k} own {} faces {} rest {:?}",
                own.len(),
                b.faces().count(),
                rest.as_ref().map(vol).map_err(|e| short(format!("{e:?}")))
            );
            let Ok(rest) = rest else { continue };
            let took = op(&b, &rest, BooleanOp::Subtract);
            let caps: Vec<FaceId> = took
                .faces()
                .filter(|f| {
                    let flat = |k: usize, at: f64| {
                        f.uses().all(|u| {
                            let p = u.start().point();
                            ([p.x, p.y, p.z][k] - at).abs() < 1e-6
                        })
                    };
                    flat(1, 25.0) || flat(2, 20.0)
                })
                .map(Face::id)
                .collect();
            let alone = with_cx(MODES[1], |cx| {
                delete_faces(&took, &caps, cx).map(|d| d.body)
            });
            println!(
                "SEAM {z} {k} took {} faces {} caps {} alone {:?}",
                vol(&took),
                took.faces().count(),
                caps.len(),
                alone.as_ref().map(vol).map_err(|e| short(format!("{e:?}")))
            );
        }
    }
}
