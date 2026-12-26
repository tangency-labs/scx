// Written for solidcorex. Apache-2.0.
//! A spline wall that dips past a block's top and back (row PF6749): the bowl `x^2 - d <= y <=
//! 1 - d` over `|x| <= 1`, 1 deep, against the block `y <= 0`, whole or with a window through it
//! whose side `x = 0` stands between the wall's two crossings `x = -+ sqrt(d)`.
//!
//! - **Within the coincidence (1e-5):** the crossings are 6e-4 to 3.5e-3 apart for `d` of 1e-7 to
//!   3e-6. The dip is less than the boolean tells apart, so the differences leave the
//!   operand as it is, off by no more than the overlap. The unions are built to the truth or
//!   refused at an edge: read as one contact off the crossings, they were bodies whose faces cross.
//! - **Past it** (`d = 1e-4`): each result is the closed form.
//!
//! The volumes: the bowl's `4/3`, the overlap `4/3 d^(3/2)` a length of `z` where the block is
//! whole, half that beside the window.
#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_arithmetic
)]

use scx_boolean::{BooleanError, BooleanOp, BooleanUnsupported, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::Scope;
use scx_make::{Span, extrude};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_testkit::bodies::made::block;

fn under<T>(proofs: Proofs, doc: Document, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn cuboid(lo: [f64; 3], hi: [f64; 3], doc: Document) -> Brep {
    let size = [0, 1, 2].map(|i| Length::from_mm(hi[i] - lo[i]));
    let at = Frame::new(Point3::new(lo[0], lo[1], lo[2]), Vec3::Z, Vec3::X).unwrap();
    block(&at, size, &doc).unwrap().body
}

/// The bowl over `z` in `[0, 1]`.
fn bowl(d: f64) -> Brep {
    let doc = Document::default();
    let at = |x: f64, y: f64| Point2::new(x, y - d);
    let third = 1.0 / 3.0;
    let segs = vec![
        Segment::Cubic {
            start: at(-1.0, 1.0),
            c1: at(-third, -third),
            c2: at(third, -third),
            end: at(1.0, 1.0),
        },
        Segment::line(at(1.0, 1.0), at(-1.0, 1.0)),
    ];
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let span = Span::new(Length::from_mm(0.0), Length::from_mm(1.0));
    under(Proofs::Prove, doc, |cx| extrude(&region, &frame, span, cx))
        .unwrap()
        .body
}

/// The block `|x| <= 2`, `-1 <= y <= 0`, `-1 <= z <= 2`, with a window through it along `y`
/// over `x` in `[0, 1/2]`, `z` in `[1/4, 3/4]` or none.
fn plate(window: bool) -> Brep {
    let doc = Document::default();
    let whole = cuboid([-2.0, -1.0, -1.0], [2.0, 0.0, 2.0], doc);
    if !window {
        return whole;
    }
    let hole = cuboid([0.0, -2.0, 0.25], [0.5, 1.0, 0.75], doc);
    under(Proofs::Prove, doc, |cx| {
        boolean(&whole, &hole, BooleanOp::Subtract, cx)
    })
    .unwrap()
    .body
}

#[test]
fn a_wall_dipping_into_a_block_is_no_body_whose_faces_cross() {
    let mut wrong = Vec::new();
    for d in [1e-7_f64, 4e-7, 3e-6, 1e-4] {
        for window in [false, true] {
            let (a, b) = (bowl(d), plate(window));
            let within = d < 1e-5;
            let side = 2.0 / 3.0 * d * d.sqrt();
            let over = if window { 1.5 * side } else { 2.0 * side };
            let (va, vb) = (4.0 / 3.0, if window { 11.75 } else { 12.0 });
            for (x, y, op, want, what) in [
                (&a, &b, BooleanOp::Union, va + vb - over, "union"),
                (
                    &b,
                    &a,
                    BooleanOp::Union,
                    va + vb - over,
                    "union, block first",
                ),
                (&a, &b, BooleanOp::Subtract, va - over, "bowl less block"),
                (&b, &a, BooleanOp::Subtract, vb - over, "block less bowl"),
            ] {
                for proofs in [Proofs::Prove, Proofs::Sample] {
                    let what = format!("{what}, d {d}, window {window}, {proofs:?}");
                    let doc = Document::default();
                    let done = match under(proofs, doc, |cx| boolean(x, y, op, cx)) {
                        Ok(done) => done,
                        Err(BooleanError::Unsupported(BooleanUnsupported::NonManifold {
                            ..
                        })) if within && op == BooleanOp::Union => continue,
                        Err(e) => {
                            let e: String = format!("{e:?}").chars().take(400).collect();
                            wrong.push(format!("{what}: {e}"));
                            continue;
                        }
                    };
                    let got = scx_mass::volume(
                        &done.body,
                        RelAccuracy::new(1e-12).unwrap(),
                        &mut Scratch::new(),
                        &mut Budget::unlimited(),
                        &Stop::new(),
                    )
                    .unwrap()
                    .value;
                    let gone: f64 = done.body.removed().iter().map(|r| r.bound).sum();
                    let slack = if within { 1.01 * over } else { gone };
                    if (got - want).abs() > slack + 1e-10 {
                        wrong.push(format!(
                            "{what}: volume off {:e}, gone {gone:e}",
                            got - want
                        ));
                    }
                    let r = under(Proofs::Prove, doc, |cx| {
                        scx_check::check(&done.body, cx, Scope::Full)
                    })
                    .unwrap();
                    if !r.is_clean() {
                        wrong.push(format!("{what}: {r:?}").chars().take(600).collect());
                    }
                }
            }
        }
    }
    assert!(
        wrong.is_empty(),
        "{} wrong:\n{}",
        wrong.len(),
        wrong.join("\n")
    );
}
