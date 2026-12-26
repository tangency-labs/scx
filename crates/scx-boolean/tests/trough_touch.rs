// Written for solidcorex. Apache-2.0.
//! Parts of a result that share a line and no material are solids of their own, whichever
//! operand's line it is (row `PF10000`).
//!
//! A cradle: a block `[20, 198] x [0, 90] x [0, 25]` less a trough, the cylinder of radius
//! 100 along `y` about `x` 109, `z` 100, which touches the floor `z = 0` along the line
//! `x = 109`; the two sides meet only along that line (an edge of four fins), and a plate
//! across `y` 90 to 92 joins them: one solid, its floor one face across the line through
//! the plate's. A box `[20, 198] x [20, 70] x [0, 25]` intersected with it keeps the two
//! sides between `y` 20 and 70, which nothing joins there: two solids, each half. (PF4675 kept
//! them one, as the pin did until #38620.) The block less the trough alone has the sides as two
//! solids too, and so has the box intersected with them. What the plate still joins stays one.
//!
//! Volumes from the closed form: the trough's section in the box is the circle's segment
//! below `z = 25`, `S = 100^2 acos(0.75) - 75 sqrt(100^2 - 75^2)`, so the intersection is
//! `178 x 50 x 25 - 50 S`.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_boolean::{BooleanOp, boolean, boolean_all};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Scope, check};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made;

fn block(lo: [f64; 3], hi: [f64; 3]) -> Brep {
    let f = Frame::new(Point3::new(lo[0], lo[1], lo[2]), Vec3::Z, Vec3::X).unwrap();
    let size = [hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]];
    made::block(&f, size.map(Length::from_mm), &Document::default())
        .unwrap()
        .body
}

fn op(a: &Brep, b: &Brep, kind: BooleanOp) -> Brep {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, kind, &mut cx).unwrap().body
}

fn clean(b: &Brep, what: &str) {
    for scope in [Scope::Feature, Scope::Full] {
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let found = check(b, &mut cx, scope).unwrap();
        assert!(found.list.is_empty(), "{what} {scope:?}: {:?}", found.list);
    }
}

fn volume(body: &Brep) -> f64 {
    scx_mass::volume(
        body,
        scx_mass::RelAccuracy::new(1e-13).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The block less the trough (two sides touching along the floor's line), and the cradle
/// (the sides joined by the plate at `y` 90).
fn halves_and_cradle() -> (Brep, Brep) {
    let doc = Document::default();
    let axis = Frame::new(Point3::new(109.0, -1.0, 100.0), Vec3::Y, Vec3::X).unwrap();
    let trough = made::cylinder(&axis, Length::from_mm(100.0), Length::from_mm(92.0), &doc)
        .unwrap()
        .body;
    let halves = op(
        &block([20.0, 0.0, 0.0], [198.0, 90.0, 25.0]),
        &trough,
        BooleanOp::Subtract,
    );
    let cradle = op(
        &halves,
        &block([20.0, 90.0, 0.0], [198.0, 92.0, 25.0]),
        BooleanOp::Union,
    );
    (halves, cradle)
}

/// `178 x 50 x 25 - 50 S`.
fn filled() -> f64 {
    let segment = 10_000.0 * scx_num::fmath::acos(0.75) - 75.0 * (10_000.0_f64 - 5625.0).sqrt();
    178.0 * 50.0 * 25.0 - 50.0 * segment
}

/// The solids of `b`, each its volume and its extent in `x` and `y`, by `x` and then `y`.
fn parts(b: &Brep) -> Vec<(f64, [f64; 4])> {
    let mut all: Vec<_> = b
        .lumps()
        .map(|r| {
            let (part, _) = b.part(&[r], &Document::default()).unwrap();
            let mut at = [
                f64::INFINITY,
                f64::NEG_INFINITY,
                f64::INFINITY,
                f64::NEG_INFINITY,
            ];
            for v in part.vertices() {
                let p = v.point();
                at = [
                    at[0].min(p.x),
                    at[1].max(p.x),
                    at[2].min(p.y),
                    at[3].max(p.y),
                ];
            }
            (volume(&part), at)
        })
        .collect();
    all.sort_by(|a, b| a.1[0].total_cmp(&b.1[0]).then(a.1[2].total_cmp(&b.1[2])));
    all
}

/// `b` is clean and its solids are `want`, in the order of [`parts`]; `lines` of its edges have
/// four fins.
fn is(b: &Brep, want: &[(f64, [f64; 4])], lines: usize, what: &str) {
    clean(b, what);
    let got = parts(b);
    assert_eq!(got.len(), want.len(), "{what}: {got:?}");
    for ((v, at), (w, to)) in got.iter().zip(want) {
        assert!((v - w).abs() < 1e-9 * w, "{what}: {v} against {w}");
        assert!(
            at.iter().zip(to).all(|(a, b)| (a - b).abs() < 1e-9),
            "{what}: {at:?} against {to:?}"
        );
    }
    assert_eq!(
        b.edges().filter(|e| e.fins().len() == 4).count(),
        lines,
        "{what}"
    );
}

#[test]
fn a_box_meeting_a_cradle_that_touches_itself_leaves_its_two_halves() {
    let (halves, cradle) = halves_and_cradle();
    assert_eq!(halves.lumps().count(), 2, "the block less the trough");
    assert_eq!(cradle.lumps().count(), 1, "the cradle");
    let bx = block([20.0, 20.0, 0.0], [198.0, 70.0, 25.0]);
    let half = filled() / 2.0;
    let two = [
        (half, [20.0, 109.0, 20.0, 70.0]),
        (half, [109.0, 198.0, 20.0, 70.0]),
    ];
    for (a, b, order) in [(&cradle, &bx, "cradle, box"), (&bx, &cradle, "box, cradle")] {
        is(&op(a, b, BooleanOp::Intersect), &two, 1, order);
    }
    // the cut leaves the sides before y 20, which only the line holds, and the part past y 70,
    // which the plate joins
    let mm = half / 50.0;
    let front = [
        (20.0 * mm, [20.0, 109.0, 0.0, 20.0]),
        (
            2.0 * 20.0 * mm + 178.0 * 2.0 * 25.0,
            [20.0, 198.0, 70.0, 92.0],
        ),
        (20.0 * mm, [109.0, 198.0, 0.0, 20.0]),
    ];
    is(
        &op(&cradle, &bx, BooleanOp::Subtract),
        &front,
        2,
        "cradle less box",
    );
}

/// A cut that leaves the plate, or a bridge over the line, leaves one solid; one that takes the
/// plate away leaves two, and a join puts them together again.
#[test]
fn the_halves_are_one_solid_only_while_material_joins_them() {
    let (_, cradle) = halves_and_cradle();
    let mm = filled() / 100.0;
    let far = block([10.0, -1.0, -1.0], [210.0, 20.0, 30.0]);
    let short = op(&cradle, &far, BooleanOp::Subtract);
    let one = [(
        2.0 * 70.0 * mm + 178.0 * 2.0 * 25.0,
        [20.0, 198.0, 20.0, 92.0],
    )];
    is(&short, &one, 1, "the plate stays");
    let plate = block([10.0, 90.0, -1.0], [210.0, 93.0, 30.0]);
    let apart = op(&cradle, &plate, BooleanOp::Subtract);
    let two = [
        (90.0 * mm, [20.0, 109.0, 0.0, 90.0]),
        (90.0 * mm, [109.0, 198.0, 0.0, 90.0]),
    ];
    is(&apart, &two, 1, "the plate cut off");
    // both cuts in one step
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let both = boolean_all(&cradle, &[&far, &plate], BooleanOp::Subtract, &mut cx).unwrap();
    let two = [
        (70.0 * mm, [20.0, 109.0, 20.0, 90.0]),
        (70.0 * mm, [109.0, 198.0, 20.0, 90.0]),
    ];
    is(&both.body, &two, 1, "both cuts");
    let again = block([20.0, 90.0, 0.0], [198.0, 92.0, 25.0]);
    let whole = [(
        2.0 * 90.0 * mm + 178.0 * 2.0 * 25.0,
        [20.0, 198.0, 0.0, 92.0],
    )];
    is(
        &op(&apart, &again, BooleanOp::Union),
        &whole,
        1,
        "joined again",
    );
}

#[test]
fn a_box_meeting_sides_that_touch_along_a_made_line_keeps_two_regions() {
    let (halves, _) = halves_and_cradle();
    let bx = block([20.0, 20.0, 0.0], [198.0, 70.0, 25.0]);
    let common = op(&halves, &bx, BooleanOp::Intersect);
    clean(&common, "halves, box");
    assert_eq!(common.lumps().count(), 2, "two solids");
    let v = volume(&common);
    let want = filled();
    assert!((v - want).abs() < 1e-9 * want, "{v} against {want}");
}
