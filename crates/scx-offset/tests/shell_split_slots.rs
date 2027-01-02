// Written for solidcorex. Apache-2.0.
//! The shell of a block with slots that cross near its side, where a slot is split off and grown alone (#2899). What
//! was taken for it could leave a stub of wall in the hollow. Such a shell is refused by name. The wanted volumes are
//! worked out from the sizes alone, each layer's outline moved in from one change to the next.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::fmath::sin_cos;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, OffsetError, OffsetUnsupported, shell};

use crate::shell_covered_pick::told_whole;

const WIDE: [f64; 3] = [60.0, 50.0, 20.0];

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    f(&mut Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace))
}

fn vol(b: &Brep) -> f64 {
    let rel = RelAccuracy::new(1e-12).unwrap();
    volume(
        b,
        rel,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// A slot with a roof: where its middle is in plan, length and width, turn, floor and roof.
type Roofed = ([f64; 2], [f64; 2], f64, [f64; 2]);

/// The block with `slots` cut into it, and its top.
fn block_less(slots: &[Roofed], cx: &mut Cx<'_>) -> (Brep, Vec<FaceId>) {
    let block = scx_make::block(&Frame::WORLD, WIDE.map(Length::from_mm), cx).unwrap();
    let body = slots
        .iter()
        .fold(block.body, |b, &([x, y], [l, w], turned, [low, high])| {
            let (s, c) = sin_cos(f64::to_radians(turned));
            let (u, v) = (Vec3::new(c, s, 0.0), Vec3::new(-s, c, 0.0));
            let at = Point3::new(x, y, low) - u * (0.5 * l) - v * (0.5 * w);
            let size = [l, w, high - low].map(Length::from_mm);
            let tool = scx_make::block(&Frame::new(at, Vec3::Z, u).unwrap(), size, cx).unwrap();
            boolean(&b, &tool.body, BooleanOp::Subtract, cx)
                .unwrap()
                .body
        });
    let top = |f: &scx_brep::Face<'_>| {
        scx_local::flat_face(*f, 1e-6)
            .is_some_and(|(o, n)| n.dot(Vec3::Z) > 1.0 - 1e-9 && (o.z - 20.0).abs() < 1e-6)
    };
    let open = body.faces().filter(top).map(scx_brep::Face::id).collect();
    (body, open)
}

/// The block with `slots` cut into it, open at its top, has a shell of the volume `want`, clean by the full check, or is
/// refused by name where it need not be built.
fn roofed_holds(slots: &[Roofed], wall: f64, want: f64, builds: bool) {
    let made = with_cx(|cx| {
        let (body, open) = block_less(slots, cx);
        shell(&body, &open, Length::from_mm(-wall), Join::Extend, cx).map(|d| {
            let checked = scx_check::check(&d.body, cx, Scope::Full).unwrap();
            assert!(checked.is_clean() && checked.class == Class::Solid);
            vol(&d.body)
        })
    });
    match made {
        Ok(v) => assert!((v - want).abs() < 1e-5, "{v}, wanted {want}"),
        Err(e) => assert!(
            !builds
                && matches!(
                    e,
                    OffsetError::Unsupported(OffsetUnsupported::TopologyChanges { .. })
                ),
            "{e:?}"
        ),
    }
}

/// Such a corner where a slot is split off and grown alone: its cap stood, and a stub of wall as high as the wall is
/// thick was left on it in the hollow, 0.26 mm^3 of it. That may be refused. Beside it the same slots half a unit
/// away, where no corner comes out and the shell is made.
#[test]
fn no_stub_of_wall_stands_on_a_cap_that_did_not_move() {
    let blocks: [([Roofed; 2], f64, bool); 2] = [
        (
            [
                ([4.0, 22.0], [11.0, 8.5], 68.0, [12.0, 21.0]),
                ([4.0, 27.5], [16.0, 7.0], 89.0, [9.5, 15.0]),
            ],
            12_510.694_986,
            false,
        ),
        (
            [
                ([4.0, 21.5], [11.5, 8.5], 67.0, [12.0, 21.0]),
                ([4.0, 27.5], [16.0, 6.5], 89.0, [10.0, 15.0]),
            ],
            12_518.279_283,
            true,
        ),
    ];
    for ([a, b], want, builds) in blocks {
        for slots in [[a, b], [b, a]] {
            roofed_holds(&slots, 1.7, want, builds);
        }
    }
}

/// Three slots, the last with a roof: a stub of 0.21 mm^3 was left. That may be refused.
#[test]
fn no_stub_is_left_beside_a_slot_with_a_roof() {
    let slots: [Roofed; 3] = [
        ([7.4, 15.0], [21.4, 7.9], 62.5, [7.1, 21.0]),
        ([2.7, 11.7], [14.8, 4.3], 112.5, [4.8, 21.0]),
        ([9.1, 14.4], [18.6, 4.2], 58.0, [4.4, 7.0]),
    ];
    roofed_holds(&slots, 1.7, 13_332.753_558, false);
}

/// Two that must go on being made. A corner passes a wall that stands between its own two and closes, and the two meet
/// beyond it.
#[test]
fn walls_that_meet_past_one_that_closed_are_no_stub() {
    let three: [Roofed; 3] = [
        ([0.4, 23.2], [8.0, 6.0], 9.5, [3.6, 21.0]),
        ([1.6, 20.1], [10.2, 5.2], 136.5, [10.1, 12.1]),
        ([1.2, 21.8], [17.9, 4.4], 107.0, [10.9, 21.0]),
    ];
    let [c, d]: [Roofed; 2] = [
        ([1.7, 22.8], [24.0, 1.9], 35.0, [5.0, 8.0]),
        ([5.7, 21.7], [14.5, 6.5], 16.0, [6.7, 21.0]),
    ];
    roofed_holds(&three, 0.6, 4_515.524_910, true);
    for two in [[c, d], [d, c]] {
        roofed_holds(&two, 1.7, 12_735.430_215, true);
    }
}

/// The looks for such stubs are paid for: on the least grant that makes a shell with a slot split off it is the whole one,
/// on one unit less and on any part of it the work ends, and stopped it ends stopped, never as a refusal.
#[test]
fn the_look_for_a_stub_is_paid_for() {
    let slots: [Roofed; 2] = [
        ([4.0, 20.5], [12.5, 8.5], 67.0, [12.0, 21.0]),
        ([4.0, 28.5], [16.0, 6.5], 89.0, [9.0, 15.0]),
    ];
    let (b, open) = with_cx(|cx| block_less(&slots, cx));
    let told = told_whole(&b, &open);
    let d = Document::default();
    let made = |limit: u64| {
        let mut p = PlainCx::with_budget(limit);
        let made = shell(
            &b,
            &open,
            Length::from_mm(-2.0),
            Join::Extend,
            &mut p.cx(&d),
        );
        made.map(|d| vol(&d.body))
    };
    let short = |limit: u64| match made(limit) {
        Ok(v) => {
            assert!((v - 14_661.393_354).abs() < 1e-5, "{limit}: {v}");
            false
        }
        Err(e) => {
            assert_eq!(e.kind(), ErrorKind::Exhausted, "{limit}: {e:?}");
            true
        }
    };
    let (mut less, mut least) = (0, 4 * told);
    assert!(short(less) && !short(least));
    while least - less > 1 {
        let mid = less + (least - less) / 2;
        if short(mid) {
            less = mid;
        } else {
            least = mid;
        }
    }
    assert!(least >= told, "{least} of {told}");
    for k in 1..64 {
        assert!(short(less * k / 64), "{k}");
    }
    let (settings, stop) = (Settings::new(), Stop::new());
    stop.set();
    let mut scratch = Scratch::new();
    let cx = &mut Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let e = shell(&b, &open, Length::from_mm(-2.0), Join::Extend, cx).unwrap_err();
    assert_eq!(e.kind(), ErrorKind::Cancelled, "{e:?}");
}

/// A boss under the block, away from the slots, changes nothing beside them, wherever the planes of its sides run: a
/// corner that comes out is stopped by a wall it goes by, not by one far off on the same face.
#[test]
fn a_boss_away_from_the_slots_changes_no_answer() {
    let pair = [
        ([4.0, 21.5], [11.5, 8.5], 67.0, [12.0, 21.0]),
        ([4.0, 27.5], [16.0, 6.5], 89.0, [10.0, 15.0]),
    ];
    // 4 high, 10 x 8 outside and 6.6 x 4.6 inside
    let want = 12_518.279_283 + 4.0 * (10.0 * 8.0 - 6.6 * 4.6);
    for y in [4.0, 11.0, 15.0, 19.0, 23.0, 30.0] {
        let v = with_cx(|cx| {
            let (body, _) = block_less(&pair, cx);
            let on = Frame::new(Point3::new(30.0, y, -4.0), Vec3::Z, Vec3::X).unwrap();
            let boss = scx_make::block(&on, [10.0, 8.0, 6.0].map(Length::from_mm), cx).unwrap();
            let body = boolean(&body, &boss.body, BooleanOp::Union, cx)
                .unwrap()
                .body;
            let top = |f: &scx_brep::Face<'_>| {
                scx_local::flat_face(*f, 1e-6)
                    .is_some_and(|(o, n)| n.dot(Vec3::Z) > 1.0 - 1e-9 && (o.z - 20.0).abs() < 1e-6)
            };
            let open: Vec<FaceId> = body.faces().filter(top).map(scx_brep::Face::id).collect();
            let made = shell(&body, &open, Length::from_mm(-1.7), Join::Extend, cx).unwrap();
            let checked = scx_check::check(&made.body, cx, Scope::Full).unwrap();
            assert!(checked.is_clean() && checked.class == Class::Solid);
            vol(&made.body)
        });
        assert!((v - want).abs() < 1e-5, "{y}: {v}, wanted {want}");
    }
}
