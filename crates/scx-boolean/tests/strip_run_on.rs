// Written for solidcorex. Apache-2.0.
//! A block whose side is a part of the resolution off the flat side of a smooth wall (PF12662).
//!
//! The wall is flat for 4 mm and curves off its plane as `s^2 / 8`, `s` the way past the flat. The
//! two surfaces share the flat side though the plane is up to 1e-5 off it, and the wall stays that
//! near for some hundredths past it: longer than a wall that leaves at an angle does. The pair was
//! refused there, as neither in the plane as stored nor told to leave it.
#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_precision_loss
)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_mass::{MassSpec, RelAccuracy};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_testkit::bodies::net_tube;

/// The section's control points: a smooth closed curve, `x = 5` for `|y| <= 2`, that goes on to
/// `x = 5 - bend s^2 / 8` for the next 2 mm.
fn poles(bend: f64) -> [[f64; 2]; 11] {
    let e = 5.0 - bend;
    [
        [5.0, -1.0],
        [5.0, 1.0],
        [5.0, 3.0],
        [e, 5.0],
        [e, 9.0],
        [-4.0, 9.0],
        [-6.0, 0.0],
        [-4.0, -9.0],
        [e, -9.0],
        [e, -5.0],
        [5.0, -3.0],
    ]
}

fn mid([a, b]: [f64; 2], [c, d]: [f64; 2]) -> [f64; 2] {
    [0.5 * (a + c), 0.5 * (b + d)]
}

/// What the section holds: each span is the parabola on a control point and the middles of its two sides.
fn section_area(poles: &[[f64; 2]]) -> f64 {
    let n = poles.len();
    let cross = |[a, b]: [f64; 2], [c, d]: [f64; 2]| a * d - b * c;
    (0..n)
        .map(|i| {
            let (p, q, r) = (poles[i], poles[(i + 1) % n], poles[(i + 2) % n]);
            let (a, b) = (mid(p, q), mid(q, r));
            (cross(a, q) + cross(q, b)) / 3.0 + cross(a, b) / 6.0
        })
        .sum()
}

/// The section 10 high, its wall one face that starts and ends in the middle of the flat side.
fn tube(poles: &[[f64; 2]]) -> Brep {
    let n = poles.len();
    let pole = |k: usize| poles[k % n];
    let seam = mid(pole(0), pole(1));
    let section = [seam]
        .into_iter()
        .chain((1..=n).map(pole))
        .chain([seam])
        .collect::<Vec<_>>();
    let mut around = vec![0.0; 2];
    around.extend((0..=n).map(|k| k as f64));
    around.extend([n as f64; 2]);
    let points = section
        .iter()
        .flat_map(|&[x, y]| [0.0, 10.0].map(|z| [x, y, z]))
        .collect();
    let net = NurbsSurface::new(
        KnotVector::new(2, around).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 10.0, 10.0]).unwrap(),
        Net::new(section.len(), 2, points).unwrap(),
        None,
    )
    .unwrap()
    .with_period(ParamAxis::U)
    .unwrap();
    let cap = |z: f64, up: Vec3| Frame::new(Point3::new(0.0, 0.0, z), up, Vec3::X).unwrap();
    let doc = Document::default();
    let caps = [cap(0.0, -Vec3::Z), cap(10.0, Vec3::Z)];
    net_tube(&net, caps, &doc).unwrap().finish(&doc).unwrap().0
}

/// The box from `lo` to `hi`.
fn block(lo: [f64; 3], hi: [f64; 3]) -> Brep {
    let size = [0, 1, 2].map(|k| Length::from_mm(hi[k] - lo[k]));
    let corner = Point3::new(lo[0], lo[1], lo[2]);
    let at = Frame::new(corner, Vec3::Z, Vec3::X).unwrap();
    scx_testkit::bodies::made::block(&at, size, &Document::default())
        .unwrap()
        .body
}

/// The volume of `a` and `b` combined, the result checked in full.
fn combined(a: &Brep, b: &Brep, op: BooleanOp) -> Result<f64, String> {
    let (doc, settings) = (
        Document::default(),
        Settings::new().with_proofs(Proofs::Prove),
    );
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let body = boolean(a, b, op, &mut cx)
        .map_err(|e| format!("{e:?}"))?
        .body;
    let found = scx_check::check(&body, &mut cx, scx_check::Scope::Full).unwrap();
    if !found.is_clean() {
        return Err(format!("{found:?}"));
    }
    let spec = MassSpec::new(RelAccuracy::new(1e-10).unwrap());
    let mut scratch = Scratch::new();
    let mass = scx_mass::mass(&body, &spec, &mut scratch, &mut Budget::unlimited(), &stop);
    Ok(mass.unwrap().volume)
}

/// A block 3 high, from `y = -3` to 3 or from 0 to 3.5, its side `off` past the flat on either side:
/// what it shares with the body, and the body with the block set against it. By hand it shares
/// `3 (4 (hi - lo) - k 2 / 24)` over both curved ends (`1 / 24` is the integral of `s^2 / 8` over 1 mm).
/// What is thinner than 1e-5 over the block's side may go either way.
#[test]
fn a_block_a_part_of_the_resolution_off_a_flat_side_joins_it() {
    let mut faults = Vec::new();
    for bend in [1.0, -1.0] {
        let section = poles(bend);
        let body = tube(&section);
        let held = 10.0 * section_area(&section);
        // past the flat side, `s` mm of the curved one
        let curved = |s: f64| bend * s * s * s / 24.0;
        for off in [4e-6, -4e-6, 9e-6, -9e-6] {
            let side = 5.0 + off;
            let into = |[lo, hi]: [f64; 2]| block([1.0, lo, 3.0], [side, hi, 6.0]);
            let out = block([side, 0.0, 3.0], [9.0, 3.5, 6.0]);
            let past = 3.0 * curved(1.5);
            for (what, tool, op, want, long) in [
                (
                    "shared by 6",
                    into([-3.0, 3.0]),
                    BooleanOp::Intersect,
                    72.0 - 6.0 * curved(1.0).max(0.0),
                    6.0,
                ),
                (
                    "shared by 3.5",
                    into([0.0, 3.5]),
                    BooleanOp::Intersect,
                    42.0 - past.max(0.0),
                    3.5,
                ),
                (
                    "boss",
                    out,
                    BooleanOp::Union,
                    held + 42.0 + past.min(0.0),
                    3.5,
                ),
            ] {
                match combined(&body, &tool, op) {
                    Ok(v) if (v - want).abs() <= 3e-5 * long + 1e-6 => {}
                    Ok(v) => faults.push(format!("{what} bend {bend} off {off:e}: {v} for {want}")),
                    Err(e) => faults.push(format!("{what} bend {bend} off {off:e}: {e}")),
                }
            }
        }
    }
    assert!(faults.is_empty(), "{}\n{}", faults.len(), faults.join("\n"));
}

/// A cut flush with the flat side, where the wall beyond it bulges `e / 2` to `e` past the cut's plane
/// and comes back through it at `y = 6`: what stands outside is thinner than the resolution and holds
/// no more than `3 e` a mm. Wherever the wall's seam lies, the block takes `4 x 5 x 3`.
#[test]
fn a_cut_flush_with_a_flat_side_takes_no_notice_of_a_bulge_under_the_resolution() {
    for e in [3e-6, 9e-6] {
        for turn in [0, 5, 10] {
            let mut section = [
                [5.0, -1.0],
                [5.0, 1.0],
                [5.0, 3.0],
                [5.0 + e, 5.0],
                [5.0 + e, 7.0],
                [3.0, 9.0],
                [3.0, 14.0],
                [-6.0, 14.0],
                [-6.0, 0.0],
                [-6.0, -6.0],
                [4.0, -5.0],
                [5.0, -3.0],
            ];
            section.rotate_left(turn);
            let (body, tool) = (tube(&section), block([1.0, 1.0, 3.0], [5.0, 6.0, 6.0]));
            let v = combined(&body, &tool, BooleanOp::Subtract)
                .unwrap_or_else(|x| panic!("bulge {e:e}, seam {turn}: {x}"));
            let want = 10.0 * section_area(&section) - 60.0;
            assert!(
                (v - want).abs() <= 15.0 * e + 1e-6,
                "bulge {e:e}, seam {turn}: {v} for {want}"
            );
        }
    }
}
