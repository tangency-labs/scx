// Written for solidcorex. Apache-2.0.
//! Two crossed bars whose shoulder goes over into an arc at a very small angle (PF13623).
//!
//! The outline of both bars, across and up: a foot 10 wide to either side and 2 high, its shoulder in to 8,
//! an arc about `(8 + d, 5 + d)` from there to `(5, 5)`, and a post up from it. Each bar is 40
//! long, one along each level axis; the second one's foot and top lie 0.1 higher, their shoulders in one plane. At `d = 0`
//! the arc is tangent to the shoulder and to the post, else it turns off each by `atan(d / (3 + d))`.
//!
//! A level cut of the bars at `z` is a strip from -10 to `w(z)`, so the common part has the volume
//! `int (10 + w)^2 dz` over the heights both have, and a bar `40 int (10 + w) dz`.
#![allow(clippy::unwrap_used, clippy::panic)]

use scx_boolean::{BooleanError, BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope, Undecided, check};
use scx_num::budget::Stop;
use scx_num::frame::{Frame, Sense};
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::Segment;

use crate::sc::{clean, frame, near, p, prism, quad, solids, volume};

const OPS: [BooleanOp; 3] = [BooleanOp::Intersect, BooleanOp::Subtract, BooleanOp::Union];

/// The outline's right side at height `z`.
fn w(d: f64, z: f64) -> f64 {
    if z < 2.0 {
        10.0
    } else if z < 5.0 {
        let (r2, up) = (d * d + (3.0 + d) * (3.0 + d), z - 5.0 - d);
        8.0 + d - (r2 - up * up).sqrt()
    } else {
        5.0
    }
}

/// `int f(z) dz` from `lo` to `hi`, the outline's corners between them.
fn over(f: impl Fn(f64) -> f64, lo: f64, hi: f64) -> f64 {
    quad(f, &[lo, 2.0, 5.0, hi], 400)
}

/// The bar through `at`, its foot's underside at `h` and its top at `12 + h`, along `at`'s x axis or its y axis.
fn bar(at: &Frame, d: f64, h: f64, along_x: bool) -> Brep {
    let line = |a: [f64; 2], b: [f64; 2]| Segment::line(p(a[0], a[1]), p(b[0], b[1]));
    let middle = p(8.0 + d, 5.0 + d);
    let outline = vec![
        line([-10.0, h], [10.0, h]),
        line([10.0, h], [10.0, 2.0]),
        line([10.0, 2.0], [8.0, 2.0]),
        Segment::arc(middle, p(8.0, 2.0), p(5.0, 5.0), Sense::Reversed),
        line([5.0, 5.0], [5.0, 12.0 + h]),
        line([5.0, 12.0 + h], [-10.0, 12.0 + h]),
        line([-10.0, 12.0 + h], [-10.0, h]),
    ];
    let own = if along_x {
        frame([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0])
    } else {
        frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0])
    };
    let placed = Frame::new(
        at.to_world(own.origin()),
        at.dir_to_world(*own.z()),
        at.dir_to_world(*own.x()),
    );
    prism(outline, vec![], &placed.unwrap(), -20.0, 20.0)
}

fn upright() -> Frame {
    frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0])
}

/// Turned by a 3-4-5 and a 5-12-13 angle, off the origin.
fn turned() -> Frame {
    let z = Vec3::new(0.0, -5.0 / 13.0, 12.0 / 13.0);
    let x = Vec3::new(0.8, 0.6 * 12.0 / 13.0, 0.6 * 5.0 / 13.0);
    Frame::new(Point3::new(7.0, -3.0, 11.0), z, x).unwrap()
}

fn run(a: &Brep, b: &Brep, op: BooleanOp, settings: &Settings) -> Result<Brep, BooleanError> {
    let (doc, mut scratch, stop) = (Document::default(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, op, &mut cx).map(|done| done.body)
}

/// All three Booleans of `a` and `b` in both orders and with both kinds of proof: each one clean solid of its volume.
fn all_build(a: &Brep, b: &Brep, d: f64, what: &str) {
    let common = over(|z| (10.0 + w(d, z)) * (10.0 + w(d, z)), 0.1, 12.0);
    let own = |h: f64| 40.0 * over(|z| 10.0 + w(d, z), h, 12.0 + h);
    let (va, vb) = (own(0.0), own(0.1));
    for (x, y, vx) in [(a, b, va), (b, a, vb)] {
        for op in OPS {
            let want = match op {
                BooleanOp::Intersect => common,
                BooleanOp::Subtract => vx - common,
                BooleanOp::Union => va + vb - common,
            };
            for proofs in [Proofs::Sample, Proofs::Prove] {
                let what = format!("{what}, d {d:e}, {op:?}, {proofs:?}, first {vx}");
                let got = run(x, y, op, &Settings::new().with_proofs(proofs))
                    .unwrap_or_else(|e| panic!("{what}: {e}"));
                near(volume(&got), want, 1e-11, &what);
                clean(&got, 1, &what);
            }
        }
    }
}

/// `d` from below the resolution through the angles at which the shoulder dips into the arc's cylinder by
/// less than the resolution past the arc's end (`1e-5 < d < 7.75e-3`) to a plain corner.
#[test]
fn crossed_bars_with_an_arc_a_hair_off_tangent_build() {
    for (place, at) in [("upright", upright()), ("turned", turned())] {
        for d in [0.0, 1e-5, 1.1e-5, 1e-4, 1e-3, 7.6e-3, 7.8e-3, 0.1] {
            let (a, b) = (bar(&at, d, 0.0, false), bar(&at, d, 0.1, true));
            all_build(&a, &b, d, place);
        }
    }
}

#[test]
fn spline_copies_of_the_bars_build_as_well() {
    for d in [1.1e-5, 1e-3, 7.6e-3] {
        let bars = [
            bar(&upright(), d, 0.0, false),
            bar(&upright(), d, 0.1, true),
        ];
        let [na, nb] = bars
            .each_ref()
            .map(|x| scx_bodyq::nurbs_twin(x, &[]).unwrap().body);
        let [a, _] = &bars;
        all_build(&na, &nb, d, "both on splines");
        all_build(a, &nb, d, "the second on splines");
    }
}

/// The second bar lifted or lowered by less than the resolution: the shoulders are still one plane, and the common
/// part and the union stay clean, off the integral by less than the lift over 50 square millimetres.
#[test]
fn shoulders_a_hair_apart_in_height_are_still_one() {
    for d in [2e-5, 1e-3] {
        let a = bar(&upright(), d, 0.0, false);
        let own = 40.0 * over(|z| 10.0 + w(d, z), 0.0, 12.0);
        let other = 40.0 * over(|z| 10.0 + w(d, z), 0.1, 12.1);
        for lift in [-5e-6, -1e-7, 1e-7, 5e-6] {
            let at = frame([0.0, 0.0, lift], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
            let b = bar(&at, d, 0.1, true);
            // the heights each of the two has, the second one's outline moved up by the lift
            let strip = |z: f64| (10.0 + w(d, z)) * (10.0 + w(d, z - lift));
            let mut at = [0.1 + lift, 2.0, 2.0 + lift, 5.0, 5.0 + lift, 12.0];
            at.sort_by(f64::total_cmp);
            let common = quad(strip, &at, 400);
            for (x, y) in [(&a, &b), (&b, &a)] {
                for (op, want) in [
                    (BooleanOp::Intersect, common),
                    (BooleanOp::Union, own + other - common),
                ] {
                    let what = format!("d {d:e}, lift {lift:e}, {op:?}");
                    let got =
                        run(x, y, op, &Settings::new()).unwrap_or_else(|e| panic!("{what}: {e}"));
                    let off = (volume(&got) - want).abs();
                    assert!(off <= 50.0 * lift.abs() + 1e-7, "{what}: off by {off:e}");
                    clean(&got, 1, &what);
                }
            }
        }
    }
}

/// Each bar less the other, the second one lifted or lowered as above: one solid without a finding, off the
/// integral by less than the lift over 10 square millimetres. Clean where the tool's shoulder is the lower one.
/// Where it is the higher one the thin wedge between it and the arc ends on an edge at which the Full check may leave one
/// pair of tangent faces undecided: that is owed to the check, and nothing else may be open.
#[test]
fn a_cut_between_shoulders_a_hair_apart_has_no_finding() {
    for d in [2e-5, 1e-3, 7.6e-3] {
        let a = bar(&upright(), d, 0.0, false);
        let own = 40.0 * over(|z| 10.0 + w(d, z), 0.0, 12.0);
        let other = 40.0 * over(|z| 10.0 + w(d, z), 0.1, 12.1);
        for lift in [-5e-6, -1e-7, 1e-7, 5e-6] {
            let at = frame([0.0, 0.0, lift], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
            let b = bar(&at, d, 0.1, true);
            let strip = |z: f64| (10.0 + w(d, z)) * (10.0 + w(d, z - lift));
            let mut at = [0.1 + lift, 2.0, 2.0 + lift, 5.0, 5.0 + lift, 12.0];
            at.sort_by(f64::total_cmp);
            let common = quad(strip, &at, 400);
            // how far the tool's shoulder stands over the other's
            for (x, y, whole, over_it) in [(&a, &b, own, lift), (&b, &a, other, -lift)] {
                for proofs in [Proofs::Sample, Proofs::Prove] {
                    let what = format!("d {d:e}, tool {over_it:e} higher, {proofs:?}");
                    let settings = Settings::new().with_proofs(proofs);
                    let got = run(x, y, BooleanOp::Subtract, &settings)
                        .unwrap_or_else(|e| panic!("{what}: {e}"));
                    let off = (volume(&got) - (whole - common)).abs();
                    assert!(off <= 10.0 * lift.abs() + 1e-7, "{what}: off by {off:e}");
                    if over_it < 0.0 {
                        clean(&got, 1, &what);
                        continue;
                    }
                    let doc = Document::default();
                    let found = check(&got, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
                    assert_eq!(found.class, Class::Solid, "{what}: {found:?}");
                    assert!(found.list.is_empty(), "{what}: {found:?}");
                    assert!(
                        matches!(found.undecided[..], [] | [Undecided::FacesTangent { .. }]),
                        "{what}: {found:?}"
                    );
                    assert_eq!(solids(&got), 1, "{what}");
                }
            }
        }
    }
}
