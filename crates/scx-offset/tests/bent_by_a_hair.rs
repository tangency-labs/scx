// Written for solidcorex. Apache-2.0.
//! A sheet of two spline faces that meet tangent at both ends of their joint and bend by a hair
//! between them, thickened: a flat one 10 x 20, and beside it `z = e x b(y / 20)` with
//! `b(s) = 4 s (1 - s)`, so the normals part by `atan(e b)`, most at the joint's middle. Moved by
//! `t` the two faces part by `t e` there: within the resolution the joint is smooth, past it the
//! solid has the line where the two offsets cross.
//!
//! The volume by hand: what each face sweeps along its normals, less the overlap of the two on
//! the side the sheet bends towards (`t^2 tan(a / 2)` a unit of length at a bend by `a`), or plus
//! that much on the other side.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use std::sync::Arc;

use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape};
use scx_check::Scope;
use scx_make::{Bound, face};
use scx_mass::{RelAccuracy, volume};
use scx_num::Proofs;
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::units::Length;
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_offset::{Join, OffsetError, Thicken, thicken};
use scx_stitch::{Want, stitch};
use scx_surface::Surface;

fn doc() -> Document {
    Document::default()
}

/// The face over `x` from `x0` to `x0 + 10` and `y` from 0 to 20, at `z = e x b(y / 20)`.
fn strip(x0: f64, e: f64) -> Brep {
    let across = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let along = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let mut points = Vec::new();
    for (y, rise) in [(0.0, 0.0), (10.0, 2.0), (20.0, 0.0)] {
        for x in [x0, x0 + 10.0] {
            points.push([x, y, e * x * rise]);
        }
    }
    let net = NurbsSurface::new(along, across, Net::new(3, 2, points).unwrap(), None).unwrap();
    let all = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    let on = Surface::Nurbs(Arc::new(net));
    face(&on, &Bound::Box(all), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

fn sheet(e: f64, swapped: bool) -> Brep {
    let (flat, bent) = (strip(-10.0, 0.0), strip(0.0, e));
    let parts = if swapped {
        [&bent, &flat]
    } else {
        [&flat, &bent]
    };
    stitch(&parts, Want::Sheets, &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .done
        .body
}

/// The volume by hand (the module's words), `t` along +z.
fn by_hand(e: f64, t: f64) -> f64 {
    const N: usize = 400;
    let mut sum = 200.0 * t.abs();
    let (dx, dy) = (10.0 / N as f64, 20.0 / N as f64);
    for j in 0..N {
        let y = (j as f64 + 0.5) * dy;
        let s = y / 20.0;
        let (b, b1, b2) = (4.0 * s * (1.0 - s), (4.0 - 8.0 * s) / 20.0, -8.0 / 400.0);
        for i in 0..N {
            let x = (i as f64 + 0.5) * dx;
            // z = e x b: the area's factor w, twice the mean curvature and Gauss's
            let (zx, zy, zxy, zyy) = (e * b, e * x * b1, e * b1, e * x * b2);
            let w2 = 1.0 + zx * zx + zy * zy;
            let w = w2.sqrt();
            let twice = ((1.0 + zx * zx) * zyy - 2.0 * zx * zy * zxy) / (w2 * w);
            let gauss = -zxy * zxy / (w2 * w2);
            let along = t - twice * t * t / 2.0 + gauss * t * t * t / 3.0;
            sum += w * along.abs() * dx * dy;
        }
        // the tangent of half the angle whose slope is m
        let m = e * b;
        sum -= t.signum() * t * t * m / (1.0 + (1.0 + m * m).sqrt()) * dy;
    }
    sum
}

fn thick(sheet: &Brep, t: f64, proofs: Proofs) -> Result<Brep, OffsetError> {
    let (settings, mut scratch, stop) = (
        Settings::new().with_proofs(proofs),
        Scratch::new(),
        Stop::new(),
    );
    let doc = doc();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let up = sheet.faces().next().unwrap().surface();
    let middle = scx_num::vector2d::Point2::new(0.5, 0.5);
    let above = up
        .normal(middle, [scx_nurbs::Approach::Above; 2])
        .unwrap()
        .as_vec()
        .z
        > 0.0;
    let by = Length::from_mm(t.abs());
    let how = if (t > 0.0) == above {
        Thicken::Out(by)
    } else {
        Thicken::In(by)
    };
    thicken(sheet, how, Join::Extend, &mut cx).map(|d| d.body)
}

/// How far the worst end of an edge is off its vertex, every edge having two faces.
fn ends_off(b: &Brep) -> f64 {
    let mut worst = 0.0_f64;
    for e in b.edges() {
        assert_eq!(e.uses().count(), 2, "{:?}", e.id());
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            panic!("collapsed")
        };
        for (v, t) in [(e.start(), interval.min()), (e.end(), interval.max())] {
            worst = worst.max(v.point().distance(curve.point(t)));
        }
    }
    worst
}

fn holds(e: f64, t: f64, proofs: Proofs, swapped: bool) {
    let what = format!("{e} {t} {proofs:?} {swapped}");
    let made = thick(&sheet(e, swapped), t, proofs).unwrap_or_else(|w| panic!("{what}: {w:?}"));
    let count = [
        made.faces().len(),
        made.edges().len(),
        made.vertices().len(),
    ];
    assert_eq!(count, [10, 20, 12], "{what}");
    assert!(ends_off(&made) <= 1e-5, "{what}: {}", ends_off(&made));
    let v = volume(
        &made,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    // the new side within 5e-6 of the offset, over the sheet's 400
    let want = by_hand(e, t);
    assert!((v - want).abs() < 5e-6 * 400.0, "{what}: {v}, not {want}");
    let full = scx_check::check(&made, &mut PlainCx::new().cx(&doc()), Scope::Full).unwrap();
    assert!(full.list.is_empty(), "{what}: {:?}", full.list);
    // the two sides meet at so small an angle that the check may not tell how, at one place
    assert!(full.undecided.len() <= 1, "{what}: {:?}", full.undecided);
}

/// The offsets part by `e |t|`: from far inside the resolution (1e-5) to 0.05, on the side the
/// sheet bends towards and on the other, and by exactly the resolution at `e` 2e-7 and `t` 50.
#[test]
fn a_joint_bent_by_a_hair_thickens() {
    for e in [1e-7, 2e-7, 6e-7, 3e-5, -3e-5, 1e-3] {
        for t in [1.0, -1.0, 10.0, -10.0, 50.0, -50.0] {
            for proofs in [Proofs::Prove, Proofs::Sample] {
                holds(e, t, proofs, false);
            }
        }
    }
}

/// The sheets stitched in the other order.
#[test]
fn the_order_of_the_two_sheets_is_no_matter() {
    for (e, t) in [(6e-7, 10.0), (3e-5, 1.0), (3e-5, -50.0), (1e-3, 10.0)] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            holds(e, t, proofs, true);
        }
    }
}
