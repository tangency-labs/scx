// Written for solidcorex. Apache-2.0.
//! The shell of an upright cylinder (radius 25, `z` 0 to 30) with a loft from its top circle to the
//! circle of the same radius about (0, 10, 60) joined on top (row `PF9740`). The joint at `z = 30`
//! is an outside corner for `y < 0` and an inside one for `y > 0`; at (25, 0, 30) and (-25, 0, 30)
//! the walls run on into each other, and so do their offsets: the two curves the offsets meet in
//! cross at the walls' common normal, 25 - t from the axis. solidcore builds the shell of 1 inside
//! with the bottom open too, 11164.929011.
//!
//! Truth ([`truth`]): both walls are given in closed form. With `a` the angle of a foot on the loft,
//! `q = sqrt(1 + sin(a)^2 / 9)` and `t` the wall (inward positive), the loft's offset at the height
//! `h` over the joint is `(cos(a) (25 - t / q), sin(a) (25 - 10 t / (9 q)) + h / 3)`, so its sections
//! are one figure moved along `y`; it meets the cylinder of radius `25 - t` at the one `h(a)` that is
//! 0 at the smooth points. The offset body's volume is the flux of `(x, y, 0) / 2`: the two straight
//! parts, and the strips between `z = 30` and the joint's curve on either wall. Written again apart
//! from this with Gauss points and complex-step derivatives, the shell of 1 is 11164.926911719.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)] // test

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_local::split_edge;
use scx_make::loft::{Loft, LoftRules, Section, loft};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_offset::{Join, shell};
use scx_testkit::bodies::made::{self, Segment};

/// The radius of both circles.
const R: f64 = 25.0;

fn run<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn vol(b: &Brep) -> f64 {
    let acc = RelAccuracy::new(1e-11).unwrap();
    let (mut s, mut u) = (Scratch::new(), Budget::unlimited());
    volume(b, acc, &mut s, &mut u, &Stop::new()).unwrap().value
}

/// The volume of the body with both walls moved in by `t`, from `z = lo` to `hi` (module docs).
fn moved(t: f64, lo: f64, hi: f64) -> f64 {
    use scx_num::fmath::sin_cos;
    const N: u32 = 4000;
    let r = R - t;
    let step = core::f64::consts::PI / f64::from(N);
    let (mut section, mut strips) = (0.0, 0.0);
    for (from, sign) in [(0.0, 1.0), (core::f64::consts::PI, -1.0)] {
        for i in 0..N {
            let (s, c) = sin_cos(from + step * (f64::from(i) + 0.5));
            let q = (1.0 + s * s / 9.0).sqrt();
            let dq = s * c / (9.0 * q);
            let (u, w) = (R - t / q, R - 10.0 * t / (9.0 * q));
            let (x, y) = (c * u, s * w);
            let dx = c * t * dq / (q * q) - s * u;
            let dy = c * w + s * 10.0 * t * dq / (9.0 * q * q);
            let root = (r * r - x * x).sqrt();
            let h = 3.0 * (sign * root - y);
            let dh = 3.0 * (-sign * x * dx / root - dy);
            section += step * x * dy;
            let cylinder = h * (x * (dy + dh / 3.0) - (y + h / 3.0) * dx);
            let loft = h * (x * dy - dx * (y + h / 6.0));
            strips += 0.5 * step * (cylinder - loft);
        }
    }
    core::f64::consts::PI * r * r * (30.0 - lo) + section * (hi - 30.0) + strips
}

/// How the loft is walled, which way round the cylinder's seam is, and where the joint has vertices.
#[derive(Clone, Copy, Debug)]
enum Walls {
    /// One wall, its seam at the first smooth point, the cylinder's 0.6131 round from it as the part of
    /// row `PF9556` has it, and the joint cut so many mm past the second smooth point.
    One(f64),
    /// Two walls that part at the smooth points, the cylinder's seam at the first of them.
    Two,
}

/// The body, in the frame `at`.
fn joined(at: &Frame, walls: Walls) -> Brep {
    let doc = Document::default();
    let [x, y, z] = [at.x(), at.y(), at.z()].map(UnitVec3::as_vec);
    let level = |off: f64, h: f64| Frame::new(at.origin() + y * off + z * h, z, x).unwrap();
    let mm = Length::from_mm;
    let seam = match walls {
        Walls::One(_) => 0.6131,
        Walls::Two => 0.0,
    };
    let (s, c) = scx_num::fmath::sin_cos(seam);
    let turned = Frame::new(at.origin(), z, x * c + y * s).unwrap();
    let lower = made::cylinder(&turned, mm(R), mm(30.0), &doc).unwrap().body;
    let o = Point2::new(0.0, 0.0);
    let [p, q] = [R, -R].map(|x| Point2::new(x, 0.0));
    let ring: Vec<Segment> = match walls {
        Walls::One(_) => vec![Segment::circle(o, R, Sense::Forward)],
        Walls::Two => [(p, q), (q, p)]
            .map(|(a, b)| Segment::arc(o, a, b, Sense::Forward))
            .to_vec(),
    };
    let sections =
        [(0.0, 30.0), (10.0, 60.0)].map(|(y, h)| Section::new(level(y, h), ring.clone()));
    let upper = run(Proofs::Prove, |cx| {
        loft(&sections, &Loft::new(LoftRules::as_saved()), cx)
    })
    .unwrap()
    .body;
    let whole = run(Proofs::Prove, |cx| {
        boolean(&lower, &upper, BooleanOp::Union, cx)
    })
    .unwrap()
    .body;
    let Walls::One(past) = walls else {
        return whole;
    };
    // the joint's circle runs from the cylinder's seam
    let second = at.origin() + x * -R + y * -past + z * 30.0;
    let (edge, t) = (whole.edges())
        .find_map(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return None;
            };
            let t = core::f64::consts::PI - seam + past / R;
            let on = interval.min() < t
                && t < interval.max()
                && (curve.point(t) - second).length() < 1e-9;
            on.then_some((e.id(), t))
        })
        .unwrap();
    run(Proofs::Prove, |cx| split_edge(&whole, edge, t, cx))
        .unwrap()
        .done
        .body
}

/// The flat face of `b` at the height `h` of the frame `at`.
fn flat(b: &Brep, at: &Frame, h: f64) -> FaceId {
    let on = |p: Point3| ((p - at.origin()).dot(at.z().as_vec()) - h).abs() < 1e-6;
    let level = |f: &scx_brep::Face<'_>| {
        f.uses().all(|u| match u.edge().shape() {
            EdgeShape::Curve { curve, interval } => [interval.min(), interval.mid()]
                .map(|t| curve.point(t))
                .into_iter()
                .all(on),
            EdgeShape::Collapsed => false,
        })
    };
    b.faces().find(level).unwrap().id()
}

/// The body in the frame `at` shelled by `t` (inward positive), its bottom open or no face, held to
/// [`moved`] within `off` mm3 and to a clean Full check with no finding and nothing undecided.
fn holds(at: &Frame, walls: Walls, t: f64, open: bool, proofs: Proofs, off: f64) {
    let b = joined(at, walls);
    let faces: Vec<FaceId> = if open {
        vec![flat(&b, at, 0.0)]
    } else {
        Vec::new()
    };
    let made = run(proofs, |cx| {
        shell(&b, &faces, Length::from_mm(-t), Join::Extend, cx)
    })
    .unwrap_or_else(|e| panic!("{walls:?} {t} {open} {proofs:?}: {e:?}"))
    .body;
    let truth = (moved(0.0, 0.0, 60.0) - moved(t, if open { 0.0 } else { t }, 60.0 - t)).abs();
    let v = vol(&made);
    assert!(
        (v - truth).abs() <= off,
        "{walls:?} {t} {open} {proofs:?}: {v} not {truth}"
    );
    let report = run(proofs, |cx| scx_check::check(&made, cx, Scope::Full)).unwrap();
    assert!(
        report.class == Class::Solid && report.list.is_empty() && report.undecided.is_empty(),
        "{walls:?} {t} {open} {proofs:?}: {report:?}"
    );
}

/// The truth of the module docs, against its own second writing.
#[test]
fn the_volume_moved_is_the_integral_s() {
    let shell = moved(0.0, 0.0, 60.0) - moved(1.0, 0.0, 59.0);
    assert!((shell - 11_164.926_911_719).abs() < 1e-4, "{shell}");
    let grown = moved(-2.0, 0.0, 62.0) - moved(0.0, 0.0, 60.0);
    assert!((grown - 24_479.421_109_222).abs() < 1e-4, "{grown}");
}

/// Walls of 0.5 to 3 inside and outside, open at the bottom and closed, the loft of two walls. The
/// loft's offset is a net within 5e-6 of it, its area under 5200.
#[test]
fn the_walls_offsets_cross_at_the_smooth_points() {
    let at = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    for (t, open) in [
        (0.5, true),
        (1.0, false),
        (3.0, true),
        (-2.0, true),
        (-3.0, false),
    ] {
        holds(&at, Walls::Two, t, open, Proofs::Sample, 5e-6 * 5200.0);
    }
}

/// The same with one wall round, its joint's vertex on the second smooth point and 1.4633e-6 mm past it,
/// where the part of row `PF9556` has it, and with either turned and moved.
#[test]
fn one_wall_round_and_moved_ones_are_shelled_alike() {
    let at = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let far = Frame::new(
        Point3::new(1234.5, -876.25, 431.125),
        Vec3::new(0.36, 0.48, 0.8),
        Vec3::new(0.8, -0.6, 0.0),
    )
    .unwrap();
    for (at, walls, t) in [
        (&at, Walls::One(0.0), 1.0),
        (&at, Walls::One(1.4633e-6), 1.0),
        (&at, Walls::One(0.0), -2.0),
        (&far, Walls::Two, 1.0),
        (&far, Walls::One(1.4633e-6), -2.0),
    ] {
        holds(at, walls, t, true, Proofs::Sample, 5e-6 * 5200.0);
    }
}
