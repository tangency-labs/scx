// Written for solidcorex. Apache-2.0.
//! A side or end moved beside a log or a cone held as a net (row `PF9495`).
//!
//! A block stands on a round bar, every face a net. The kept net is run on past its face so that
//! the moved wall can meet it. It turned 360.00004 degrees then, and the full check found its two
//! sides on each other (`SidesOverlap`) in a body of the right volume.
//!
//! **Truth.** Over a section of radius `q` the block from `y = -w` to `hi` adds
//! `(w + hi) top - F(hi) - F(w)`, `F(y) = (y sqrt(q^2 - y^2) + q^2 asin(y / q)) / 2`, to the
//! circle's `pi q^2`; along a cone Simpson's rule sums it.

#![allow(
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::disallowed_methods
)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_local::Motion;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, direct, offset_faces};

const R: f64 = 20.0;
const TOP: f64 = 40.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let (doc, settings) = (Document::default(), Settings::new());
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// A bar of radius [`R`] at `x = 0`, narrowing by `slope`, and the block's half width.
#[derive(Debug, Clone, Copy)]
struct Bar {
    slope: f64,
    half: f64,
}

impl Bar {
    /// The bar 100 long under its block, every face a net.
    fn made(self) -> Brep {
        let (x, y) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0));
        let along = Frame::new(Point3::new(0.0, 0.0, 0.0), x, y).unwrap();
        let foot = Point3::new(0.0, -self.half, 0.0);
        let up = Frame::new(foot, Vec3::new(0.0, 0.0, 1.0), x).unwrap();
        let solid = with_cx(|cx| {
            let long = mm(100.0);
            let bar = if self.slope == 0.0 {
                scx_make::cylinder(&along, mm(R), long, cx).unwrap().body
            } else {
                let radii = [mm(R), mm(R - self.slope * 100.0)];
                scx_make::cone(&along, radii, long, cx).unwrap().body
            };
            let size = [long, mm(2.0 * self.half), mm(TOP)];
            let block = scx_make::block(&up, size, cx).unwrap().body;
            boolean(&bar, &block, BooleanOp::Union, cx).unwrap().body
        });
        scx_bodyq::nurbs_twin(&solid, &[]).unwrap().body
    }

    /// The volume with the end at `long` and the side at `hi`.
    fn volume(self, long: f64, hi: f64) -> f64 {
        let section = |x: f64| {
            let q = R - self.slope * x;
            let under = |y: f64| 0.5 * (y * (q * q - y * y).sqrt() + q * q * (y / q).asin());
            PI * q * q + (self.half + hi) * TOP - under(hi) - under(self.half)
        };
        let n = 1000_u32;
        let sum: f64 = (0..=n)
            .map(|i| {
                let k = match i {
                    0 => 1.0,
                    _ if i == n => 1.0,
                    _ if i % 2 == 1 => 4.0,
                    _ => 2.0,
                };
                k * section(long * f64::from(i) / f64::from(n))
            })
            .sum();
        sum * long / (3.0 * f64::from(n))
    }
}

fn face_at(b: &Brep, q: [f64; 3]) -> FaceId {
    let q = Point3::new(q[0], q[1], q[2]);
    let on = |f: &FaceId| {
        with_cx(|cx| {
            scx_bodyq::closest_to_point(b, &[*f], &[], q, &mut cx.budget(), cx.stop)
                .unwrap()
                .is_some_and(|n| n.distance.mm() < 1e-6)
        })
    };
    b.faces().map(scx_brep::Face::id).find(on).unwrap()
}

/// How `b` misses a clean solid of volume `want`.
fn off(b: &Brep, want: f64) -> Option<String> {
    let report = with_cx(|cx| scx_check::check(b, cx, Scope::Full).unwrap());
    if !(report.is_clean() && report.class == Class::Solid) {
        return Some(format!("{report:?}").chars().take(300).collect());
    }
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let accuracy = RelAccuracy::new(1e-10).unwrap();
    let v = volume(b, accuracy, &mut scratch, &mut Budget::unlimited(), &stop)
        .unwrap()
        .value;
    ((v - want).abs() > 1e-8 * want).then(|| format!("{v:.7}, not {want:.7}"))
}

/// The end moved by each of `ends` and the side by each of `sides`, by both operations.
fn moves(bar: Bar, ends: &[f64], sides: &[f64]) {
    let b = bar.made();
    assert_eq!(off(&b, bar.volume(100.0, bar.half)), None, "as made");
    let end = face_at(&b, [100.0, 0.0, 30.0]);
    let side = face_at(&b, [50.0, bar.half, 30.0]);
    let (x, y) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0));
    let asked = (ends
        .iter()
        .map(|&d| (end, d, x, bar.volume(100.0 + d, bar.half))))
    .chain((sides.iter()).map(|&d| (side, d, y, bar.volume(100.0, bar.half + d))));
    let mut missed = Vec::new();
    for (f, d, out, want) in asked {
        let offset = with_cx(|cx| offset_faces(&b, &[(f, mm(d))], Join::Extend, cx).unwrap());
        let by = Motion::Translate(out * d);
        let moved = with_cx(|cx| direct::move_faces(&b, &[f], by, cx).unwrap());
        for (how, x) in [("offset", &offset.body), ("move", &moved.body)] {
            missed.extend(off(x, want).map(|m| format!("{how} {f:?} by {d}: {m}")));
        }
    }
    assert!(missed.is_empty(), "{bar:?} {missed:#?}");
}

#[test]
fn a_wall_moved_beside_a_log_on_a_net_leaves_a_clean_body() {
    let log = Bar {
        slope: 0.0,
        half: 10.0,
    };
    moves(log, &[2.0], &[-2.0, -4.0]);
}

/// To six tenths, and to a tenth, of the wide end's radius: the sides are nearest at the narrow end.
#[test]
fn an_end_moved_beside_a_cone_on_a_net_leaves_a_clean_body() {
    for (narrow, half, side) in [(0.6, 5.0, -0.6), (0.1, 0.8, -0.05)] {
        let slope = R * (1.0 - narrow) / 100.0;
        moves(Bar { slope, half }, &[0.3], &[side]);
    }
}
