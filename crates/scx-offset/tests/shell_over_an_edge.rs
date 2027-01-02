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
use std::sync::Mutex;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, Event, NoTrace, Proofs, Scratch, Settings, Trace, WarningKind};
use scx_brep::{Brep, Document, Face, FaceId, Vertex};
use scx_check::{Class, Scope, check};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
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

/// A pin of radius 2.5 on (30, 23) from `z` to 23.
fn deep(z: f64) -> Brep {
    round([30.0, 23.0, z], 2.5, 23.0 - z, 0.0)
}

/// A pin twice the wall over the edge: its moved side touches the moved wall along a line, inside the way.
#[test]
fn a_moved_side_that_touches_the_moved_wall_lies_in_the_way() {
    let (r, over, w) = (2.25, 1.0, 0.5);
    for (z, turn) in [(12.0, 0.0), (15.0, PI / 2.0), (9.5, 3.0), (11.0, 0.577)] {
        let pin = round([30.0, 25.0 - r + over, z], r, 23.0 - z, turn);
        let b = op(&pocketed(), &pin, BooleanOp::Union);
        let body = 45_600.0 + PI * r * r * (23.0 - z) - segment(r, over) * (20.0 - z);
        let hollow = 59.0 * 39.5 * 19.0 - 21.0 * 11.0 * 12.0;
        let own = PI * (r - w) * (r - w) * (22.0 - z);
        let want = body - hollow - own - way(r, r - over, w) * (19.0 - z);
        for proofs in MODES {
            let what = format!("from {z}, seam {turn}, {proofs:?}");
            let made = shelled(&b, w, proofs).unwrap_or_else(|e| panic!("{what}: {e:?}"));
            sound(&made, proofs, &what);
            let got = vol(&made);
            assert!((got - want).abs() < 1e-7 * want, "{what}: {got}, {want}");
        }
    }
}

/// The same part turned in space, and as a spline copy of itself.
#[test]
fn a_way_is_the_same_turned_and_as_splines() {
    let b = op(&pocketed(), &deep(15.0), BooleanOp::Union);
    let front = on(&b, 1, 0.0);
    let all: Vec<FaceId> = b.faces().map(Face::id).collect();
    let twin = scx_bodyq::nurbs_twin_of(&b, &all).unwrap().body;
    let doc = Document::default();
    let mut draft = b.clone().edit();
    let (about, axis) = (Point3::new(3.0, 1.0, 2.0), Vec3::new(1.0, 2.0, -0.7));
    let turn = scx_num::math::Affine::rotation(about, axis, 0.83).unwrap();
    draft.transform(&turn, &doc).unwrap();
    let turned = draft.finish(&doc).unwrap().0;
    let body = 45_600.0 + PI * 6.25 * 8.0 - segment(2.5, 0.5) * 5.0;
    let hollow = 58.0 * 39.0 * 18.0 - 22.0 * 12.0 * 12.0 + PI * 2.25 * 6.0;
    let want = body - hollow - way(2.5, 2.0, 1.0) * 3.0;
    for (how, b) in [("splines", &twin), ("turned", &turned)] {
        for proofs in MODES {
            let what = format!("{how}, {proofs:?}");
            let made = with_cx(proofs, |cx| {
                shell(b, &front, Length::from_mm(-1.0), Join::Extend, cx).map(|d| d.body)
            })
            .unwrap_or_else(|e| panic!("{what}: {e:?}"));
            sound(&made, proofs, &what);
            let got = vol(&made);
            assert!((got - want).abs() < 1e-7 * want, "{what}: {got}, {want}");
        }
    }
}

/// The pin's seam on a line where its side leaves the wall, in both orders of the union: the way is not made with
/// the seam there, and the shell's own seam step then gives the same body. Beside the line by less than a few resolutions the seam may
/// stay, and the shell is then refused by name.
#[test]
fn a_seam_on_a_corner_of_the_foot_changes_nothing() {
    for (r, over, w, z) in [
        (2.2_f64, 1.0_f64, 0.5, 9.0),
        (3.0, 0.8, 0.5, 12.0),
        (2.5, 0.5, 1.0, 15.0),
    ] {
        let c = r - over;
        let corner = fmath::acos((r * r - c * c).sqrt() / r);
        let body = 45_600.0 + PI * r * r * (23.0 - z) - segment(r, over) * (20.0 - z);
        let block = (60.0 - 2.0 * w) * (40.0 - w) * (20.0 - 2.0 * w)
            - (20.0 + 2.0 * w) * (10.0 + 2.0 * w) * 12.0;
        let own = PI * (r - w) * (r - w) * (23.0 - z - 2.0 * w);
        let want = body - block - own - way(r, c, w) * (20.0 - z - 2.0 * w);
        for off in [0.0, 1e-9, 1e-6, 1e-4, -1e-4] {
            for (i, turn) in [corner + off, PI - corner + off].into_iter().enumerate() {
                let pin = round([30.0, 25.0 - c, z], r, 23.0 - z, turn);
                let b = if i == 0 {
                    op(&pocketed(), &pin, BooleanOp::Union)
                } else {
                    op(&pin, &pocketed(), BooleanOp::Union)
                };
                for proofs in MODES {
                    let what = format!("radius {r}, seam {off} off, {proofs:?}");
                    let made = match shelled(&b, w, proofs) {
                        Err(OffsetError::Unsupported(_)) if off == 1e-6 => continue,
                        made => made.unwrap_or_else(|e| panic!("{what}: {e:?}")),
                    };
                    sound(&made, proofs, &what);
                    let got = vol(&made);
                    assert!((got - want).abs() < 1e-7 * want, "{what}: {got}, {want}");
                }
            }
        }
    }
}

/// A post of twice the wall in radius on the corner itself: its moved side touches both moved walls, and its
/// seam may lie anywhere but on a corner line (at a half and three quarters of a turn), where the shell is
/// refused by name.
#[test]
fn a_post_of_twice_the_wall_on_a_corner_shells_but_for_a_seam_on_its_lines() {
    let block = boxed([0.0; 3], [50.0, 36.0, 18.0]);
    let quarter = PI / 4.0;
    // the strips one wall deep less three quarter circles of 1.5
    let between = (3.0 * 1.5 + 1.5 * 1.5 - 3.0 * quarter * 2.25) * 4.0;
    let body = 32_400.0 + PI * 9.0 * 12.0 - quarter * 9.0 * 7.0;
    let want = body - 47.0 * 34.5 * 15.0 - PI * 2.25 * 9.0 - between;
    for (turn, builds) in [
        (0.0, true),
        (0.6131, true),
        (PI / 2.0, true),
        (PI, false),
        (1.5 * PI, false),
    ] {
        for swap in [false, true] {
            let post = round([50.0, 36.0, 11.0], 3.0, 12.0, turn);
            let b = if swap {
                op(&post, &block, BooleanOp::Union)
            } else {
                op(&block, &post, BooleanOp::Union)
            };
            for proofs in MODES {
                let what = format!("seam {turn}, swapped {swap}, {proofs:?}");
                let made = shelled(&b, 1.5, proofs);
                if !builds {
                    let named = matches!(&made, Err(e) if e.kind() == ErrorKind::Refused);
                    assert!(named, "{what}: {made:?}");
                    continue;
                }
                let made = made.unwrap_or_else(|e| panic!("{what}: {e:?}"));
                sound(&made, proofs, &what);
                let got = vol(&made);
                assert!((got - want).abs() < 1e-7 * want, "{what}: {got}, {want}");
            }
        }
    }
}

/// A post over the block's own corner with a hole behind it, by the diagonal. At (45.7, 31.7) the hole's wall comes
/// within 1.27 of the way, under the wall of 1.5. At (45, 31) there is room, 2.2, but it is not shown: each
/// direction the clearance is asked along alone sees less. Both are refused by name, and not made with a film
/// between the two hollows.
#[test]
fn a_corner_whose_way_is_not_clear_is_refused() {
    let post = round([51.2, 37.2, 8.0], 4.0, 14.0, 0.3);
    let b = op(
        &boxed([0.0; 3], [50.0, 36.0, 18.0]),
        &post,
        BooleanOp::Union,
    );
    for (at, builds) in [
        ([45.7, 31.7], false),
        ([45.0, 31.0], false),
        ([38.0, 20.0], true),
    ] {
        let hole = round([at[0], at[1], -1.0], 2.0, 30.0, 0.0);
        let b = op(&b, &hole, BooleanOp::Subtract);
        for proofs in MODES {
            match shelled(&b, 1.5, proofs) {
                Ok(made) if builds => sound(&made, proofs, "a hole further off"),
                Err(OffsetError::Unsupported(_)) if !builds => {}
                made => panic!("{at:?}, {proofs:?}: {made:?}"),
            }
        }
    }
}

/// A hole through the block behind the pin: with more than the wall between it and the way both stand, with
/// less the hole's wall would reach into the way, and the shell is refused by name.
#[test]
fn a_hole_behind_the_way_is_left_its_wall() {
    let b = op(&pocketed(), &deep(15.0), BooleanOp::Union);
    for (gap, builds) in [(0.5, false), (0.99, false), (1.5, true), (3.0, true)] {
        // the way ends at y = 26
        let hole = round([30.0, 28.0 + gap, -1.0], 2.0, 30.0, 0.0);
        let b = op(&b, &hole, BooleanOp::Subtract);
        for proofs in MODES {
            let made = shelled(&b, 1.0, proofs);
            if !builds {
                let named = matches!(made, Err(OffsetError::Unsupported(_)));
                assert!(named, "{gap}, {proofs:?}: {made:?}");
                continue;
            }
            let made = made.unwrap_or_else(|e| panic!("{gap}, {proofs:?}: {e:?}"));
            sound(&made, proofs, "a hole behind");
            let body = 45_600.0 + PI * 6.25 * 8.0 - segment(2.5, 0.5) * 5.0 - PI * 4.0 * 20.0;
            let hollow = (58.0 * 39.0 - PI * 9.0) * 18.0 - 22.0 * 12.0 * 12.0 + PI * 2.25 * 6.0;
            let (got, want) = (vol(&made), body - hollow - way(2.5, 2.0, 1.0) * 3.0);
            assert!(
                (got - want).abs() < 1e-7 * want,
                "{gap}, {proofs:?}: {got}, {want}"
            );
        }
    }
}

/// A post over the corner of a block (issue 4613) and one over the corner of a pocket: the way runs round the corner.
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
        let all: Vec<FaceId> = b.faces().map(Face::id).collect();
        let twin = scx_bodyq::nurbs_twin_of(&b, &all).unwrap().body;
        for proofs in MODES {
            let what = format!("outer {outer}, {proofs:?}");
            for b in [&b, &twin] {
                let made = shelled(b, w, proofs).unwrap_or_else(|e| panic!("{what}: {e:?}"));
                sound(&made, proofs, &what);
                let (got, want) = (vol(&made), solid - own - block - between);
                assert!(
                    (got - want).abs() < 1e-7 * want,
                    "{what}: {got}, {want}, {between}"
                );
            }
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
    barred_at(40.0, 20.0, tilt, lean)
}

/// [`barred`] with a block `long` in x and the bar's middle at `x`.
fn barred_at(long: f64, x: f64, tilt: f64, lean: f64) -> Brep {
    let d = Vec3::new(
        fmath::sin(lean),
        -fmath::cos(lean) * fmath::cos(tilt),
        -fmath::cos(lean) * fmath::sin(tilt),
    );
    let from = Point3::new(x, 0.0, 22.0) - d * 12.0;
    let seam = Vec3::new(d.y, -d.x, 0.0);
    let at = Frame::new(from, d, seam).unwrap();
    let (r, h) = (Length::from_mm(5.0), Length::from_mm(24.0));
    let bar = with_cx(Proofs::Sample, |cx| {
        scx_make::cylinder(&at, r, h, cx).unwrap().body
    });
    op(&boxed([0.0; 3], [long, 40.0, 20.0]), &bar, BooleanOp::Union)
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

/// A level bar's hollow goes into the block under it, rounded about the two lines where its side leaves the top,
/// also where the bar lies `lean` to the side: the way then ends at a slant on the moved front. The bar is
/// even to both sides of its middle plane, so what ends at the front is as long on average as in that plane.
#[test]
fn a_level_bar_across_an_edge_opens_into_the_block() {
    let body = 32_000.0 + PI * 25.0 * 24.0 - segment(5.0, 3.0) * 12.0;
    for lean in [0.0, PI / 12.0, -PI / 6.0, 0.7] {
        let b = barred(0.0, lean);
        let (front, bottom) = (on(&b, 1, 0.0), on(&b, 2, 0.0));
        let short = 10.0 - 2.0 / fmath::cos(lean);
        for (open, block, deep) in [
            (front, 36.0 * 38.0 * 16.0, 10.0),
            (bottom, 36.0 * 36.0 * 18.0, short),
            (Vec::new(), 36.0 * 36.0 * 16.0, short),
        ] {
            for proofs in MODES {
                let what = format!("{lean} to the side, {open:?}, {proofs:?}");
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
}

/// On a long block the corner of the front may lie far from the bar, so a front a hair off square to the bar is at
/// another height there than at the bar. The way ends at the moved front by the bar: its corners lie in y = 2,
/// and the volume is the one worked out by hand to 1e-5, where a way too long by 6e-5 is off by 5e-4. Between 2e-6
/// and 3e-6 radians the way's end changes from square to slanted.
#[test]
fn a_bar_a_hair_off_square_on_a_long_block_keeps_its_wall() {
    let body = PI * 25.0 * 24.0 - segment(5.0, 3.0) * 12.0;
    for (long, x) in [(400.0, 200.0), (2000.0, 1000.0), (2000.0, 1960.0)] {
        for lean in [0.0, 1e-8, 3e-7, 2e-6, 2.4e-6, 3e-6, 1e-5] {
            for lean in [lean, -lean] {
                let b = barred_at(long, x, 0.0, lean);
                let short = 10.0 - 2.0 / fmath::cos(lean);
                for (open, wide, deep) in [(Vec::new(), 36.0, short), (on(&b, 1, 0.0), 38.0, 10.0)]
                {
                    for proofs in MODES {
                        let what = format!("{long}, {x}, {lean}, {open:?}, {proofs:?}");
                        let made = with_cx(proofs, |cx| {
                            shell(&b, &open, Length::from_mm(-2.0), Join::Extend, cx)
                        })
                        .unwrap_or_else(|e| panic!("{what}: {e:?}"))
                        .body;
                        sound(&made, proofs, &what);
                        let want = body + long * 800.0
                            - (long - 4.0) * wide * 16.0
                            - PI * 9.0 * 20.0
                            - way(5.0, 2.0, 2.0) * deep;
                        let got = vol(&made);
                        assert!((got - want).abs() < 1e-5, "{what}: {got}, {want}");
                        // the way's corners on the moved front, which lie off it by the lean over its width at most
                        let front = if open.is_empty() { 2.0 } else { 0.0 };
                        let ends: Vec<f64> = (made.vertices().map(Vertex::point))
                            .filter(|p| (p.x - x).abs() < 7.0 && p.z > 15.0 && p.z < 24.0)
                            .map(|p| p.y - front)
                            .filter(|y| y.abs() < 0.01)
                            .collect();
                        assert!(ends.len() >= 4, "{what}: {ends:?}");
                        let off = ends.iter().fold(0.0, |m: f64, y| m.max(y.abs()));
                        assert!(off <= 7.0 * lean.abs() + 1e-9, "{what}: {ends:?}");
                    }
                }
            }
        }
    }
}

/// A post cut from a rod 2000 longer, so that its axis starts far below it, over the corner of a block turned by a
/// hair about y: the wall it stands over is beside the post where it is, not where it would be at the rod's start.
/// So the shell is that of a post made where it stands.
#[test]
fn a_post_cut_from_a_long_rod_shells_as_one_made_in_place() {
    for turn in [0.0, 3e-7, -3e-7, 6e-7, -6e-7] {
        let (s, c) = (fmath::sin(turn), fmath::cos(turn));
        let at = Frame::new(Point3::ORIGIN, Vec3::new(s, 0.0, c), Vec3::new(c, 0.0, -s)).unwrap();
        let size = [50.0, 36.0, 18.0].map(Length::from_mm);
        let block = with_cx(Proofs::Sample, |cx| {
            scx_make::block(&at, size, cx).unwrap().body
        });
        let rod = round([51.2, 37.2, -1992.0], 4.0, 2014.0, 0.3);
        let below = boxed([40.0, 30.0, -2000.0], [60.0, 50.0, 8.0]);
        let cut = op(&rod, &below, BooleanOp::Subtract);
        let posts = [round([51.2, 37.2, 8.0], 4.0, 14.0, 0.3), cut];
        for proofs in MODES {
            let [near, far] = posts.each_ref().map(|post| {
                let b = op(&block, post, BooleanOp::Union);
                let made = shelled(&b, 1.5, proofs).unwrap_or_else(|e| panic!("{turn}: {e:?}"));
                sound(&made, proofs, "a post on a turned block");
                made
            });
            let (got, want) = (vol(&far), vol(&near));
            assert!(
                (got - want).abs() < 1e-6,
                "{turn}, {proofs:?}: {got}, {want}"
            );
            assert_eq!(far.vertices().len(), near.vertices().len(), "{turn}");
            for v in far.vertices() {
                let off = (near.vertices().map(|u| (u.point() - v.point()).length()))
                    .fold(f64::INFINITY, f64::min);
                assert!(off < 1e-7, "{turn}, {proofs:?}: {off} at {:?}", v.point());
            }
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
    let apart = op(&pocketed(), &pin(23.0, 0.0), BooleanOp::Union);
    // at this one a way is made between the two hollows
    let way = op(&pocketed(), &deep(15.0), BooleanOp::Union);
    // and here it is cut at a slant
    let slanted = barred(0.0, 0.3);
    for (b, wall) in [(apart, 1.5), (way, 1.0), (slanted, 2.0)] {
        counted(&b, wall);
    }
}

/// Sets the stop at the phase of this number, and counts those come to.
struct StopAt<'a>(&'a Stop, usize, Mutex<usize>);

impl Trace for StopAt<'_> {
    fn event(&self, event: Event) {
        if matches!(event, Event::Phase(_)) {
            let mut seen = self.2.lock().unwrap();
            if *seen == self.1 {
                self.0.set();
            }
            *seen += 1;
        }
    }
}

fn counted(b: &Brep, wall: f64) {
    let front = on(b, 1, 0.0);
    let run = |limit: Option<u64>, stop: &Stop| {
        let settings = Settings::new().with_proofs(Proofs::Sample);
        let settings = limit.map_or(settings, |n| settings.with_budget(n));
        with(settings, stop, |cx| {
            shell(b, &front, Length::from_mm(-wall), Join::Extend, cx).map(|d| d.report.work)
        })
    };
    let all = run(None, &Stop::new()).unwrap();
    assert_eq!(run(Some(all), &Stop::new()).unwrap(), all);
    for part in [all / 4, all / 2, all * 3 / 4, all - 1] {
        let short = run(Some(part), &Stop::new());
        assert!(
            matches!(&short, Err(e) if e.kind() == ErrorKind::Exhausted),
            "{part} of {all}: {short:?}"
        );
    }
    let stop = Stop::new();
    stop.set();
    assert!(matches!(run(None, &stop), Err(OffsetError::Stopped)));
    // and a stop that comes in the middle, at forty of the phases told
    let stopped = |at: usize| {
        let (stop, d, mut scratch) = (Stop::new(), Document::default(), Scratch::new());
        let told = StopAt(&stop, at, Mutex::default());
        let settings = Settings::new().with_proofs(Proofs::Sample);
        let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &told);
        let made = shell(b, &front, Length::from_mm(-wall), Join::Extend, &mut cx);
        (made.map(|d| d.report.work), told.2.into_inner().unwrap())
    };
    let (_, phases) = stopped(usize::MAX);
    for i in 0..40 {
        let made = stopped(i * phases / 40).0;
        let named = matches!(&made, Err(e) if e.kind() == ErrorKind::Cancelled);
        assert!(named, "phase {} of {phases}: {made:?}", i * phases / 40);
    }
}
