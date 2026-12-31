// Written for solidcorex. Apache-2.0.
//! PF12536 (issue #3216): an elliptic bar laid along a block, its top within the resolution of the block's
//! top, across a groove that cuts the line the two run along.
//!
//! The block is 40 x 12 x 10 with a groove of radius 1.4 across its top at x = 20. The bar runs from x = 3 to
//! 36 with half axes 1.2 and 0.65, its top `d` over the block's. Its wall is one net with a seam at a stated
//! angle of the ellipse, 90 degrees at the top: the joints of the net's four pieces stand every 90 degrees from
//! there. The volume is by hand: the block less the groove, the bar in the groove, and the cap over the top.

#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, PI};

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document};
use scx_check::{Scope, Undecided, Why};
use scx_make::{Span, block, cylinder, extrude_joined};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::Surface;

const HALF: [f64; 2] = [1.2, 0.65];
const WIDE: [f64; 2] = [1.57, 0.53];
const GROOVE: f64 = 1.4;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// The frame at `o`, all of it turned by `turn` degrees about the z axis.
fn frame(turn: f64, o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    let (s, c) = (
        scx_num::fmath::sin(turn / 90.0 * FRAC_PI_2),
        scx_num::fmath::cos(turn / 90.0 * FRAC_PI_2),
    );
    let v = |[x, y, z]: [f64; 3]| Vec3::new(c * x - s * y, s * x + c * y, z);
    Frame::new(Point3::ORIGIN + v(o), v(z), v(x)).unwrap()
}

fn grooved(turn: f64) -> Brep {
    let doc = Document::default();
    let at = frame(turn, [0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let plate = block(
        &at,
        [40.0, 12.0, 10.0].map(mm),
        &mut PlainCx::new().cx(&doc),
    );
    let at = frame(turn, [20.0, -1.0, 10.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]);
    let cut = cylinder(&at, mm(GROOVE), mm(14.0), &mut PlainCx::new().cx(&doc));
    let (plate, cut) = (plate.unwrap().body, cut.unwrap().body);
    boolean(
        &plate,
        &cut,
        BooleanOp::Subtract,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

/// The bar of half axes `half`, its top `d` over the block's, the seam of its wall at `seam` degrees.
fn bar(half: [f64; 2], turn: f64, d: f64, seam: f64) -> Brep {
    let doc = Document::default();
    let on = |i: i32| {
        let t = (seam + 90.0 * f64::from(i)) / 90.0 * FRAC_PI_2;
        [scx_num::fmath::cos(t), scx_num::fmath::sin(t)]
    };
    let p = |[x, y]: [f64; 2]| Point2::new(x * half[0], y * half[1]);
    let quarter = |i| {
        let (a, b) = (on(i), on(i + 1));
        let corner = p([a[0] + b[0], a[1] + b[1]]);
        Segment::conic(p(a), corner, p(b), FRAC_1_SQRT_2).unwrap()
    };
    let section = Region::new((0..4).map(quarter).collect(), vec![], doc.resolution()).unwrap();
    let at = frame(
        turn,
        [3.0, 6.0, 10.0 + d - half[1]],
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
    );
    let span = Span::new(mm(0.0), mm(33.0));
    extrude_joined(
        &section,
        &[vec![true; 4]],
        &at,
        span,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

/// The bar's volume in the groove under the block's top, and that of its cap over the top.
fn by_hand([a, b]: [f64; 2], d: f64) -> [f64; 2] {
    // the bar's height is `b sin s` from its middle, the block's top at `s = top`
    let top = scx_num::fmath::asin(((b - d) / b).min(1.0));
    let across = |s: f64| {
        let under = b * (1.0 - scx_num::fmath::sin(s)) - d;
        let wide = 2.0 * a * scx_num::fmath::cos(s);
        wide * 2.0 * (GROOVE * GROOVE - under * under).sqrt() * b * scx_num::fmath::cos(s)
    };
    // Simpson's rule
    let (n, from) = (2000, -FRAC_PI_2);
    let h = (top - from) / f64::from(n);
    let sum: f64 = (0..=n)
        .map(|i| {
            let w = match i {
                _ if i == 0 || i == n => 1.0,
                _ if i % 2 == 1 => 4.0,
                _ => 2.0,
            };
            w * across(from + h * f64::from(i))
        })
        .sum();
    let left = FRAC_PI_2 - top;
    let cap = a * b * (left - scx_num::fmath::sin(left) * scx_num::fmath::cos(left)) * 33.0;
    [sum * h / 3.0, cap]
}

const GROOVED: f64 = 4800.0 - PI * GROOVE * GROOVE * 6.0;

/// The volume of `a` and `b` under `op`, the result checked whole, and whether a feature was said to
/// be removed.
fn built(a: &Brep, b: &Brep, op: BooleanOp, proofs: Proofs, what: &str) -> (f64, bool) {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let got = boolean(a, b, op, &mut cx).unwrap_or_else(|e| panic!("{what}: {e}"));
    let report = scx_check::check(&got.body, &mut cx, Scope::Full).unwrap();
    assert!(report.list.is_empty(), "{what}: {:?}", report.list);
    // At exactly the resolution an end's rim and its chord stand just that far apart, which the check does
    // not decide.
    for u in &report.undecided {
        let tie = matches!(
            u,
            Undecided::EdgesWithinCoincidence {
                why: Why::AtAllowance,
                ..
            }
        );
        assert!(tie, "{what}: {u:?}");
    }
    let accuracy = RelAccuracy::new(1e-12).unwrap();
    let free = &mut Budget::unlimited();
    let v = volume(&got.body, accuracy, &mut Scratch::new(), free, &stop).unwrap();
    let gone = got
        .report
        .warnings
        .iter()
        .any(|w| matches!(w.kind, WarningKind::FeatureRemoved { .. }));
    (v.value, gone)
}

/// The bar joined to the block at the volume by hand, the cap over the top with it. Where its top stands less than
/// the resolution over the block's, the flat ends of the cap, thinner than that, are gone with the warning.
fn joins(half: [f64; 2], turn: f64, d: f64, seam: f64, proofs: Proofs) {
    let (a, b) = (grooved(turn), bar(half, turn, d, seam));
    let [under, cap] = by_hand(half, d);
    let what = format!("turn {turn} d {d:e} seam {seam}");
    let thin = d > 0.0 && d < 1e-5;
    let want = GROOVED + under + cap;
    for (x, y) in [(&a, &b), (&b, &a)] {
        let (got, gone) = built(x, y, BooleanOp::Union, proofs, &what);
        // a hundredth of the thickest cap
        assert!((got - want).abs() < 3e-8, "{what}: {got} for {want}");
        assert_eq!(gone, thin, "{what}");
    }
}

/// Issue #3216: refused with "the imprint's walk lost its way".
#[test]
fn a_bar_a_hair_over_a_grooved_top_joins() {
    for d in [1e-5, 5e-6, 1e-6] {
        joins(HALF, 0.0, d, 0.0, Proofs::Sample);
    }
}

/// The same, turned from the axes.
#[test]
fn a_turned_bar_a_hair_over_a_grooved_top_joins() {
    joins(HALF, 37.0, 5e-6, 0.0, Proofs::Sample);
}

/// Issue #3216: refused with "a lying piece ends at no merged point".
#[test]
fn a_bar_the_resolution_under_a_grooved_top_joins() {
    joins(HALF, 0.0, -1e-5, 0.0, Proofs::Sample);
}

/// The seam of the bar's wall on its top line, beside it on the flat of the top, and at a joint of
/// the net on the top line.
#[test]
fn a_seam_on_the_flat_of_the_bar_does_not_matter() {
    for (d, seam) in [
        (1e-5, 80.0),
        (5e-6, 89.9),
        (5e-6, 90.1),
        (5e-6, 90.0),
        (0.0, 45.0),
    ] {
        joins(HALF, 0.0, d, seam, Proofs::Sample);
    }
}

#[test]
fn a_bar_the_resolution_over_a_grooved_top_joins_when_proved() {
    joins(HALF, 0.0, 1e-5, 0.0, Proofs::Prove);
}

/// The cap is neither cut from the bar nor lost from it.
#[test]
fn a_grooved_block_cuts_and_meets_a_bar_a_hair_over_its_top() {
    let (a, b) = (grooved(0.0), bar(HALF, 0.0, 1e-5, 80.0));
    let [under, cap] = by_hand(HALF, 1e-5);
    let whole = PI * HALF[0] * HALF[1] * 33.0;
    let common = whole - under - cap;
    for (x, y, op, want) in [
        (&a, &b, BooleanOp::Subtract, GROOVED - common),
        (&b, &a, BooleanOp::Subtract, under + cap),
        (&a, &b, BooleanOp::Intersect, common),
    ] {
        let what = format!("{op:?}");
        let (got, _) = built(x, y, op, Proofs::Sample, &what);
        assert!((got - want).abs() < 3e-8, "{what}: {got} for {want}");
    }
}

/// A flatter and wider bar, its seam on its side and just beside its top line.
#[test]
fn a_wide_bar_joins_wherever_its_seam_is() {
    for seam in [17.0, 89.91] {
        for d in [8e-6, 1.2e-5, 8e-5] {
            joins(WIDE, 0.0, d, seam, Proofs::Sample);
        }
    }
    joins(WIDE, 0.0, 1e-5, 17.0, Proofs::Sample);
}

/// Just under the resolution, at it and just over it: under it the flat ends of the cap are gone, with the
/// warning, and from it on both are faces of the body. 1e-8 under it they were kept, though the check found
/// the two edges of each to be one.
#[test]
fn the_flat_ends_of_the_cap_stay_from_the_resolution_on() {
    for half in [HALF, WIDE] {
        for (d, stay) in [(9.99e-6, false), (1e-5, true), (1.001e-5, true)] {
            joins(half, 0.0, d, 0.0, Proofs::Sample);
            let doc = Document::default();
            let body = boolean(
                &grooved(0.0),
                &bar(half, 0.0, d, 0.0),
                BooleanOp::Union,
                &mut PlainCx::new().cx(&doc),
            )
            .unwrap()
            .body;
            for x in [3.0, 36.0] {
                let flat = body.faces().filter(|f| {
                    let Surface::Plane(p) = f.surface() else {
                        return false;
                    };
                    let (o, z) = (p.frame().origin(), p.frame().z().as_vec());
                    z.x.abs() > 0.5 && (o.x - x).abs() < 1e-9
                });
                assert_eq!(flat.count(), usize::from(stay), "{half:?} d {d:e} x {x}");
            }
        }
    }
}
