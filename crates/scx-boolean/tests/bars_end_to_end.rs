// Written for solidcorex. Apache-2.0.
//! Two round bars end to end, the second's axis `d` to the side of the first's (PF12533).
//!
//! Within the resolution they are one bar. Past it the two rims cross twice, square to the shift,
//! and each end shows a crescent `d` wide beside the other bar. From 1e-5 to 2e-5 those crossings were
//! read as places in a band where the two walls are one, though bars end to end share no wall, and
//! were left out: every operation was refused (`loose_span`).
//!
//! Every volume is by hand: the bars share no space, so a join is `pi r^2` times both lengths and a
//! cut is the first bar whole. The crescents are the two ends' areas outside each other.
#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::{FRAC_PI_2, PI};

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Scope, check};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{block, cylinder};

/// The seams of the two bars, turned from the shift: both along it, where the crescents are widest;
/// both square to it, by the crossings; and three pairs whose pieces between a crossing and a seam have no
/// eighth in the crescent where it is only just past the resolution.
const SEAMS: [[f64; 2]; 5] = [
    [0.0, 0.0],
    [FRAC_PI_2, FRAC_PI_2],
    [0.0, 1.34],
    [1.34, 0.0],
    [0.7, 2.2],
];

fn with<R>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let doc = Document::default();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let settings = Settings::new().with_proofs(proofs);
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// A bar of radius `r` along z over `[lo, hi]`, its axis at `x`, its seam `seam` from x.
fn bar(r: f64, x: f64, [lo, hi]: [f64; 2], seam: f64) -> Brep {
    let (s, c) = fmath::sin_cos(seam);
    let f = Frame::new(Point3::new(x, 0.0, lo), Vec3::Z, Vec3::new(c, s, 0.0)).unwrap();
    let mm = Length::from_mm;
    cylinder(&f, mm(r), mm(hi - lo), &Document::default())
        .unwrap()
        .body
}

fn volume_of(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// `op` on the two, held to a clean Full check and to `want`: its count of faces.
fn made(a: &Brep, b: &Brep, op: BooleanOp, proofs: Proofs, want: f64, what: &str) -> usize {
    let done = with(proofs, |cx| boolean(a, b, op, cx))
        .unwrap_or_else(|e| panic!("{what} {op:?} {proofs:?}: {e:?}"))
        .body;
    if want == 0.0 {
        assert_eq!(done.faces().count(), 0, "{what} {op:?} {proofs:?}");
        return 0;
    }
    let found = with(Proofs::Sample, |cx| check(&done, cx, Scope::Full)).unwrap();
    assert!(found.is_clean(), "{what} {op:?} {proofs:?}: {found:?}");
    let v = volume_of(&done);
    assert!(
        (v - want).abs() <= 1e-10 * want,
        "{what} {op:?} {proofs:?}: {v} against {want}"
    );
    done.faces().count()
}

/// The join, the cuts and the common part of the bars at `d`, with `faces` of the join.
fn all(r: f64, d: f64, [sa, sb]: [f64; 2], proofs: Proofs, faces: usize) {
    let what = format!("r {r} d {d:e} seams {sa} {sb}");
    let (a, b) = (
        bar(r, 0.0, [0.0, 2.5 * r], sa),
        bar(r, d, [2.5 * r, 4.0 * r], sb),
    );
    let area = PI * r * r;
    let [va, vb] = [area * 2.5 * r, area * 1.5 * r];
    for (x, y, whole) in [(&a, &b, va), (&b, &a, vb)] {
        assert_eq!(
            made(x, y, BooleanOp::Union, proofs, va + vb, &what),
            faces,
            "{what} {proofs:?}"
        );
        assert_eq!(made(x, y, BooleanOp::Subtract, proofs, whole, &what), 3);
        made(x, y, BooleanOp::Intersect, proofs, 0.0, &what);
    }
}

/// The issue's walk: one bar within the resolution; past it two rims, and a crescent on either side.
#[test]
fn equal_bars_a_hair_off_one_axis_join_at_every_distance() {
    for (d, faces) in [
        (0.0, 3),
        (9e-6, 3),
        (1.006e-5, 6),
        (1.2e-5, 6),
        (1.5e-5, 6),
        (2e-5, 6),
        (2.1e-5, 6),
        (3e-5, 6),
    ] {
        for seams in SEAMS {
            all(12.0, d, seams, Proofs::Sample, faces);
        }
        all(12.0, d, [0.0, 1.34], Proofs::Prove, faces);
    }
}

/// How far the crossings' band would reach grows with the radius: thin rods and wide drums alike.
#[test]
fn thin_and_wide_bars_a_hair_off_one_axis_join() {
    for r in [0.5, 5000.0] {
        for d in [1.006e-5, 1.5e-5, 2e-5] {
            all(r, d, [0.7, 2.2], Proofs::Sample, 6);
        }
    }
}

/// A bar on the equal boss of a plate: the boss's wall ends on the plate, and only its top rim meets
/// the bar.
#[test]
fn a_bar_joins_an_equal_boss_a_hair_off_its_axis() {
    let mm = Length::from_mm;
    let corner = Frame::new(Point3::new(-30.0, -30.0, -10.0), Vec3::Z, Vec3::X).unwrap();
    let plate = block(
        &corner,
        [mm(60.0), mm(60.0), mm(10.0)],
        &Document::default(),
    )
    .unwrap()
    .body;
    let boss = bar(12.0, 0.0, [0.0, 30.0], 0.7);
    let part = with(Proofs::Sample, |cx| {
        boolean(&plate, &boss, BooleanOp::Union, cx)
    })
    .unwrap()
    .body;
    let want = 36_000.0 + 144.0 * PI * 50.0;
    for d in [1.2e-5, 2e-5] {
        let on = bar(12.0, d, [30.0, 50.0], 2.2);
        for (x, y) in [(&part, &on), (&on, &part)] {
            let n = made(
                x,
                y,
                BooleanOp::Union,
                Proofs::Sample,
                want,
                &format!("boss {d:e}"),
            );
            // the plate's six, two walls, two crescents, the end
            assert_eq!(n, 11, "{d:e}");
        }
    }
}
