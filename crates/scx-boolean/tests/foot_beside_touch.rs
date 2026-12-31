// Written for solidcorex. Apache-2.0.
//! PF12366: a cross bore ends in a flat that touches an upright bore's far wall, and a rib in the upright
//! bore starts a hair beside that touch.
//!
//! The upright bore's wall leaves the flat by `d^2 / 2r` at `d` from the line they touch along. The rib's
//! side stands on the wall at `d`, less than the resolution off the flat, so up to there the wall and the
//! flat's rim are one place. Under Sample the wall's section with the cross bore is traced: a hair off its
//! true place it was kept beside that rim, and the operation was refused.
//!
//! The volume is an integral over `y`, with no kernel in it.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::{FRAC_PI_2, PI};

use scx_boolean::{BooleanError, BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath::{cos, sin};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{block, cylinder};

/// Half the block's sides along `x` and `y`, and half its height.
const HALF: f64 = 25.0;
const HIGH: f64 = 20.0;
/// The rib: from `DEEP` inside the upright bore's far wall to `y = TOP`.
const DEEP: f64 = 1.5;
const TOP: f64 = 4.0;
/// The upright bore's seam, from `x` towards `y`, clear of the rib and of both axes.
const UPRIGHT_SEAM: f64 = 0.5;
/// The bores' radii, and where the cross bore's seam runs, from `z` towards `y`: at each of these
/// the traced section was kept beside the rim.
const PARTS: [([f64; 2], f64); 3] = [([10.0, 11.0], 4.0), ([12.0, 8.0], 5.0), ([14.0, 15.0], 0.5)];

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn cuboid(lo: [f64; 3], hi: [f64; 3], doc: Document) -> Brep {
    let at = Frame::new(Point3::new(lo[0], lo[1], lo[2]), Vec3::Z, Vec3::X).unwrap();
    block(&at, [0, 1, 2].map(|i| mm(hi[i] - lo[i])), &doc)
        .unwrap()
        .body
}

fn rod(o: Point3, [z, x]: [Vec3; 2], r: f64, h: f64, doc: Document) -> Brep {
    let at = Frame::new(o, z, x).unwrap();
    cylinder(&at, mm(r), mm(h), &doc).unwrap().body
}

fn op(
    a: &Brep,
    b: &Brep,
    how: BooleanOp,
    proofs: Proofs,
    doc: Document,
) -> Result<Brep, BooleanError> {
    let (stop, mut scratch) = (Stop::new(), Scratch::new());
    let settings = Settings::new().with_proofs(proofs);
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, how, &mut cx).map(|m| m.body)
}

/// How the part is put together: one operation after the other, or both bores as one tool.
#[derive(Clone, Copy, Debug)]
enum Way {
    InTurn,
    OneTool,
}

/// The block less an upright bore `r`, with the rib from `y = d`, less a cross bore `cross` that ends at
/// `x = r`. `seam`: where the cross bore's seam runs, from `z` towards `y`.
fn part(
    [r, cross]: [f64; 2],
    d: f64,
    seam: f64,
    way: Way,
    proofs: Proofs,
) -> Result<Brep, BooleanError> {
    let doc = Document::default();
    let whole = cuboid([-HALF, -HALF, -HIGH], [HALF, HALF, HIGH], doc);
    let foot = Point3::new(0.0, 0.0, -HIGH);
    let upright = rod(
        foot,
        [
            Vec3::Z,
            Vec3::X * cos(UPRIGHT_SEAM) + Vec3::Y * sin(UPRIGHT_SEAM),
        ],
        r,
        2.0 * HIGH,
        doc,
    );
    let rib = cuboid([r - DEEP, d, -HIGH], [r + 1.0, TOP, HIGH], doc);
    let start = Point3::new(-HALF - 1.0, 0.0, 0.0);
    let to = Vec3::Z * cos(seam) + Vec3::Y * sin(seam);
    let across = rod(start, [Vec3::X, to], cross, HALF + 1.0 + r, doc);
    let op = |a: &Brep, b: &Brep, how| op(a, b, how, proofs, doc);
    match way {
        Way::InTurn => {
            let ribbed = op(
                &op(&whole, &upright, BooleanOp::Subtract)?,
                &rib,
                BooleanOp::Union,
            )?;
            op(&ribbed, &across, BooleanOp::Subtract)
        }
        Way::OneTool => {
            let slotted = op(&upright, &rib, BooleanOp::Subtract)?;
            op(
                &whole,
                &op(&slotted, &across, BooleanOp::Union)?,
                BooleanOp::Subtract,
            )
        }
    }
}

/// Simpson's rule over `lo..hi` in the angle that takes the roots at both ends away.
fn integral(lo: f64, hi: f64, f: impl Fn(f64) -> f64) -> f64 {
    let n = 20_000;
    let (m, h, step) = (0.5 * (lo + hi), 0.5 * (hi - lo), PI / f64::from(n));
    let term = |i: i32| {
        let a = f64::from(i) * step - FRAC_PI_2;
        f(m + h * sin(a)) * h * cos(a)
    };
    let inner: f64 = (1..n)
        .map(|i| if i % 2 == 1 { 4.0 } else { 2.0 } * term(i))
        .sum();
    (term(0) + inner + term(n)) * step / 3.0
}

/// The part's volume. The bores overlap over the upright one's width, or the cross bore's where that is less.
fn truth([r, cross]: [f64; 2], d: f64) -> f64 {
    let half = |r: f64, y: f64| (r * r - y * y).max(0.0).sqrt();
    let rib = |y: f64| (half(r, y) - (r - DEEP)).max(0.0);
    let high = |y: f64| 2.0 * half(cross, y);
    let ribbed = 8.0 * HALF * HALF * HIGH - 2.0 * HIGH * (PI * r * r - integral(d, TOP, rib));
    let both = r.min(cross);
    let taken = PI * cross * cross * (HALF + r)
        - integral(-both, both, |y| high(y) * 2.0 * half(r, y))
        + integral(d, TOP, |y| high(y) * rib(y));
    ribbed - taken
}

fn vol(b: &Brep) -> f64 {
    let within = scx_mass::RelAccuracy::new(1e-12).unwrap();
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    scx_mass::volume(b, within, &mut scratch, &mut budget, &Stop::new())
        .unwrap()
        .value
}

/// How far the volume may stand from the truth: the wall between the touch and the rib's side is taken to
/// lie on the flat, or not, a film `d` wide, `2 cross` high and up to the resolution thick.
fn film(cross: f64, d: f64) -> f64 {
    d * 2.0 * cross * 1.0e-5 + 1.0e-8
}

/// `d` as a share of the place where the wall stands the resolution off the flat.
fn beside(r: f64, share: f64) -> f64 {
    share * (2.0 * r * 1.0e-5).sqrt()
}

fn holds(sizes: [f64; 2], share: f64, seam: f64, way: Way, proofs: Proofs) {
    let d = beside(sizes[0], share);
    let what = format!("{sizes:?} at {share}, seam {seam}, {way:?}, {proofs:?}");
    let made = part(sizes, d, seam, way, proofs).unwrap_or_else(|e| panic!("{what}: {e}"));
    let (got, want) = (vol(&made), truth(sizes, d));
    assert!(
        (got - want).abs() <= film(sizes[1], d),
        "{what}: {got} for {want}"
    );
    let doc = Document::default();
    let found =
        scx_check::check(&made, &mut PlainCx::new().cx(&doc), scx_check::Scope::Full).unwrap();
    assert!(found.is_clean(), "{what}: {found:?}");
}

/// Up to the resolution, at it and past it, whether the cross bore's seam runs off the axes or on one.
#[test]
fn a_rib_beside_the_line_a_flat_touches_a_bore_along_is_cut_right() {
    for (sizes, seam) in PARTS {
        for share in [0.9, 0.985, 0.99, 0.995, 0.999_999, 1.0, 1.001, 1.03] {
            holds(sizes, share, seam, Way::InTurn, Proofs::Sample);
        }
        holds(sizes, 0.99, 0.0, Way::InTurn, Proofs::Sample);
        holds(sizes, 0.99, seam, Way::InTurn, Proofs::Prove);
    }
}

/// The same place met by a union: both bores are one tool.
#[test]
fn two_bores_as_one_tool_beside_a_rib_are_cut_right() {
    for (sizes, seam) in PARTS {
        for share in [0.985, 0.99, 1.001] {
            holds(sizes, share, seam, Way::OneTool, Proofs::Sample);
        }
    }
}
