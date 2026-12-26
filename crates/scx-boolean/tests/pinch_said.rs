// Written for solidcorex. Apache-2.0.
//! A Boolean's result that touches itself at one point alone says so (`PF8581`):
//! [`WarningKind::Pinched`] on the vertex, once, only where no operand touched itself there, whether
//! the point is a corner of the two pieces or inside a face of one.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use std::f64::consts::PI;

use scx_boolean::{BooleanOp, Merged, Rule, boolean, boolean_all, boolean_all_proved, merge};
use scx_brep::op::{Cx, Mm, NoTrace, Proofs, Report, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document, Entity};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made;

const MODES: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];
const OR: BooleanOp = BooleanOp::Union;
const SUB: BooleanOp = BooleanOp::Subtract;

fn with<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn at(p: [f64; 3]) -> Frame {
    Frame::new(Point3::new(p[0], p[1], p[2]), Vec3::Z, Vec3::X).unwrap()
}

fn block(p: [f64; 3], size: [f64; 3]) -> Brep {
    let size = size.map(Length::from_mm);
    made::block(&at(p), size, &Document::default())
        .unwrap()
        .body
}

fn ball(p: [f64; 3], r: f64) -> Brep {
    made::sphere(&at(p), Length::from_mm(r), &Document::default())
        .unwrap()
        .body
}

fn vol(b: &Brep) -> f64 {
    let acc = RelAccuracy::new(1e-11).unwrap();
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    volume(b, acc, &mut scratch, &mut budget, &Stop::new())
        .unwrap()
        .value
}

/// Where the report says the body touches itself, each on a vertex the body has at that point.
fn said<C>(body: &Brep, report: &Report<C>) -> Vec<[f64; 3]> {
    let mut out = Vec::new();
    for w in &report.warnings {
        if let (Entity::Vertex(v), WarningKind::Pinched { at }) = (w.entity, w.kind) {
            let p = body.vertex(v).unwrap().point();
            assert_eq!([p.x, p.y, p.z], at.map(Mm::mm));
            out.push([p.x, p.y, p.z]);
        }
    }
    out
}

/// The union of `a` and `b` is as large as the two and says one touch, at `p`, both ways round;
/// what is common to them, and either less the other, says none.
fn touch_at(a: &Brep, b: &Brep, p: [f64; 3], what: &str) {
    for proofs in MODES {
        for (x, y) in [(a, b), (b, a)] {
            for op in [OR, SUB, BooleanOp::Intersect] {
                let what = format!("{what}, {op:?}, {proofs:?}");
                let done = with(proofs, |cx| boolean(x, y, op, cx)).unwrap();
                let said = said(&done.body, &done.report);
                if op != OR {
                    assert!(said.is_empty(), "{what}: {said:?}");
                    continue;
                }
                let whole = vol(a) + vol(b);
                assert!((vol(&done.body) - whole).abs() <= 1e-9 * whole, "{what}");
                assert_eq!(said.len(), 1, "{what}: {said:?}");
                let off = (0..3)
                    .map(|i| (said[0][i] - p[i]).abs())
                    .fold(0.0, f64::max);
                assert!(off <= 1e-9, "{what}: {said:?}");
            }
        }
    }
}

#[test]
fn two_balls_that_touch_say_where() {
    // away from both seams, on them, and pole to pole
    let first = ball([0.0; 3], 3.0);
    for (dir, what) in [
        ([0.6, 0.64, 0.48], "a slanting line of centres"),
        ([1.0, 0.0, 0.0], "centres along x"),
        ([0.0, 1.0, 0.0], "centres along y"),
        ([0.0, 0.0, 1.0], "one over the other"),
    ] {
        let second = ball(dir.map(|x| 5.0 * x), 2.0);
        touch_at(&first, &second, dir.map(|x| 3.0 * x), what);
    }
}

#[test]
fn a_ball_on_a_plate_and_blocks_at_a_corner_say_where() {
    let plate = block([-10.0, -10.0, -4.0], [20.0, 20.0, 4.0]);
    touch_at(
        &plate,
        &ball([1.0, 2.0, 3.0], 3.0),
        [1.0, 2.0, 0.0],
        "a ball on a plate",
    );
    let next = block([10.0, 10.0, 0.0], [5.0; 3]);
    touch_at(&plate, &next, [10.0, 10.0, 0.0], "corner to corner");
}

/// Two blocks that share an edge touch along a line, which is another matter: its ends are no
/// points where they touch alone.
#[test]
fn blocks_that_touch_along_an_edge_say_no_point() {
    let (a, b) = (
        block([0.0; 3], [4.0; 3]),
        block([4.0, 4.0, 0.0], [4.0, 4.0, 4.0]),
    );
    for proofs in MODES {
        let done = with(proofs, |cx| boolean(&a, &b, OR, cx)).unwrap();
        assert!(said(&done.body, &done.report).is_empty());
    }
}

/// A touch the operand came with is not said again by a later step elsewhere, and is gone when a
/// block is put over it.
#[test]
fn a_touch_an_operand_came_with_is_not_said_again() {
    let (a, b) = (ball([0.0; 3], 3.0), ball([5.0, 0.0, 0.0], 2.0));
    let far = block([-10.0, -1.0, -1.0], [8.0, 2.0, 2.0]);
    let over = block([2.5, -1.0, -1.0], [1.0, 2.0, 2.0]);
    for proofs in MODES {
        with(proofs, |cx| {
            let two = boolean(&a, &b, OR, cx).unwrap();
            assert_eq!(said(&two.body, &two.report).len(), 1);
            for (tool, op, left) in [
                (&far, OR, 1),
                (&far, SUB, 1),
                (&over, OR, 0),
                (&over, SUB, 0),
            ] {
                let next = boolean(&two.body, tool, op, cx).unwrap();
                assert!(
                    said(&next.body, &next.report).is_empty(),
                    "{op:?} {proofs:?}"
                );
                // as one operation made of two, the touch is said while it is there
                let both = two.clone().then(next);
                let told = said(&both.body, &both.report);
                assert_eq!(told.len(), left, "{op:?} {proofs:?}: {told:?}");
            }
        });
    }
}

/// Over many operands the last body is what counts: a touch one step makes and a later one fills
/// is not said, one that stays is said once whichever step made it, in every order.
#[test]
fn many_operands_say_what_the_last_body_touches() {
    let (a, b) = (ball([0.0; 3], 3.0), ball([5.0, 0.0, 0.0], 2.0));
    let over = block([2.5, -1.0, -1.0], [1.0, 2.0, 2.0]);
    let far = block([20.0, 0.0, 0.0], [1.0; 3]);
    let solid = block([-6.0, -6.0, -6.0], [16.0, 12.0, 12.0]);
    let truth = |r: f64| 4.0 / 3.0 * PI * r * r * r;
    for proofs in MODES {
        with(proofs, |cx| {
            for (third, left) in [(&over, 0), (&far, 1)] {
                for list in [[&a, &b, third], [third, &a, &b], [&b, third, &a]] {
                    let done = boolean_all(list[0], &list[1..], OR, cx).unwrap();
                    let told = said(&done.body, &done.report);
                    assert_eq!(told.len(), left, "{proofs:?}: {told:?}");
                    let merged: Merged<'_> = merge(&list, cx).unwrap();
                    let done = merged.select(&Rule::of(OR), cx).unwrap();
                    let told = said(&done.body, &done.report);
                    assert_eq!(told.len(), left, "merged, {proofs:?}: {told:?}");
                }
            }
            // two hollows in one block that touch: the tools' union has the touch, no operand
            let done = boolean_all(&solid, &[&a, &b], SUB, cx).unwrap();
            let want = 16.0 * 144.0 - truth(3.0) - truth(2.0);
            assert!((vol(&done.body) - want).abs() <= 1e-9 * want);
            assert_eq!(said(&done.body, &done.report).len(), 1, "{proofs:?}");
        });
    }
}

/// A touch one of many operands came with is old whichever step meets it first (t2 1279M): `c`
/// touches itself at the origin, where `a` and `b` meet too. In the order a, b, c the first step
/// makes that touch anew and the last finds it old. With a block far off the tools are united in
/// groups, the other route.
#[test]
fn a_touch_one_of_many_came_with_is_old_in_every_order() {
    let (a, b) = (block([-1.0; 3], [1.0; 3]), block([0.0; 3], [1.0; 3]));
    let (low, high) = (block([-2.0; 3], [2.0; 3]), block([0.0; 3], [2.0; 3]));
    let far = block([20.0, 0.0, 0.0], [1.0; 3]);
    for proofs in MODES {
        with(proofs, |cx| {
            let c = boolean(&low, &high, OR, cx).unwrap();
            assert_eq!(said(&c.body, &c.report), [[0.0; 3]]);
            let c = &c.body;
            let (a, b, far) = (&a, &b, &far);
            // without `c` the touch is new; with it, old
            let lists: [(&[&Brep], usize, f64); 9] = [
                (&[a, b, far], 1, 3.0),
                (&[a, b, c], 0, 16.0),
                (&[c, a, b], 0, 16.0),
                (&[a, c, b], 0, 16.0),
                (&[b, a, c], 0, 16.0),
                (&[c, a, b, far], 0, 17.0),
                (&[a, b, c, far], 0, 17.0),
                (&[far, a, b, c], 0, 17.0),
                (&[far, a, b], 1, 3.0),
            ];
            for (i, (list, touches, want)) in lists.into_iter().enumerate() {
                let one = boolean_all(list[0], &list[1..], OR, cx).unwrap();
                let (two, _) = boolean_all_proved(list[0], &list[1..], OR, cx).unwrap();
                for done in [one, two] {
                    let told = said(&done.body, &done.report);
                    assert_eq!(told.len(), touches, "list {i}, {proofs:?}: {told:?}");
                    let v = vol(&done.body);
                    assert!((v - want).abs() <= 1e-9 * want, "list {i}, {proofs:?}: {v}");
                }
            }
        });
    }
}
