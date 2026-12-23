// Written for solidcorex. Apache-2.0.
//! The pin's #34118 (solidcraft#34026, row PF7214): a block trimmed by a ball moved in, and
//! shelled, past the wall at which the ball's strips along its upright edges close. The strips go
//! and the planes beside them meet.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{asin, cos, sin};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, OffsetError, offset_faces, shell};

/// Seams at +X, and where an app puts them.
const SEAMS: [f64; 2] = [0.0, 0.6131];

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn p3([x, y, z]: [f64; 3]) -> Point3 {
    Point3::new(x, y, z)
}

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        p3(o),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

/// The frame at `o` about +Z with its x axis `seam` radians off +X.
fn about(o: [f64; 3], seam: f64) -> Frame {
    frame(o, [0.0, 0.0, 1.0], [cos(seam), sin(seam), 0.0])
}

fn block(o: [f64; 3], s: [f64; 3]) -> Brep {
    with_cx(|cx| scx_make::block(&about(o, 0.0), s.map(mm), cx))
        .unwrap()
        .body
}

fn sphere(f: &Frame, r: f64) -> Brep {
    with_cx(|cx| scx_make::sphere(f, mm(r), cx)).unwrap().body
}

fn op(a: &Brep, b: &Brep, o: BooleanOp) -> Brep {
    with_cx(|cx| boolean(a, b, o, cx)).unwrap().body
}

fn vol(b: &Brep) -> f64 {
    let acc = RelAccuracy::new(1e-11).unwrap();
    volume(
        b,
        acc,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// What is wrong with `made` as a clean solid of volume `want`, `faces` faces where given.
fn wrong<E: core::fmt::Debug>(
    made: &Result<Brep, E>,
    want: f64,
    faces: Option<usize>,
) -> Option<String> {
    let b = match made {
        Ok(b) => b,
        Err(e) => return Some(format!("{e:?}")),
    };
    let class = with_cx(|cx| scx_check::check(b, cx, Scope::Import))
        .unwrap()
        .class;
    let (v, n) = (vol(b), b.faces().count());
    let good = class == Class::Solid
        && (v - want).abs() < 1e-9 * want.abs()
        && faces.is_none_or(|f| f == n);
    (!good).then(|| format!("{class:?}, volume {v} for {want}, {n} faces for {faces:?}"))
}

/// Gathers what is wrong in a table's cases, all of them named at once.
#[derive(Default)]
struct Table(Vec<String>);

impl Table {
    fn case<E: core::fmt::Debug>(
        &mut self,
        what: &str,
        made: &Result<Brep, E>,
        want: f64,
        faces: Option<usize>,
    ) {
        if let Some(why) = wrong(made, want, faces) {
            self.0.push(format!("{what}: {why}"));
        }
    }

    fn done(self) {
        assert!(self.0.is_empty(), "{}", self.0.join("\n"));
    }
}

fn shelled(b: &Brep, open: &[FaceId], t: f64) -> Result<Brep, OffsetError> {
    with_cx(|cx| shell(b, open, mm(-t), Join::Extend, cx)).map(|d| d.body)
}

fn moved(b: &Brep, faces: &[FaceId], d: f64) -> Result<Brep, OffsetError> {
    let asks: Vec<_> = faces.iter().map(|&f| (f, mm(d))).collect();
    with_cx(|cx| offset_faces(b, &asks, Join::Extend, cx)).map(|d| d.body)
}

/// The block 2 a x 2 b x 2 c about the ball of radius `r` at its middle, their common part: by
/// Simpson's rule over an octant's heights, a section past the corner losing the region between
/// the corner and the circle.
fn trimmed_volume([a, b, c]: [f64; 3], r: f64) -> f64 {
    let z0 = (r * r - a * a - b * b).max(0.0).sqrt();
    if z0 >= c {
        return 8.0 * a * b * c;
    }
    let lost = |z: f64| {
        let rho2 = r * r - z * z;
        let rho = rho2.sqrt();
        let (y1, x1) = (
            (rho2 - a * a).max(0.0).sqrt(),
            (rho2 - b * b).max(0.0).sqrt(),
        );
        a * b - 0.5 * (a * y1 + b * x1 + rho2 * (asin(a / rho) - asin(x1 / rho)))
    };
    let (n, h) = (2000, (c - z0) / 2000.0);
    let mut s = lost(z0) + lost(c);
    for i in 1..n {
        s += if i % 2 == 1 { 4.0 } else { 2.0 } * lost(z0 + f64::from(i) * h);
    }
    8.0 * (a * b * c - s * h / 3.0)
}

/// The pin's `issue_34026_deep_inward_offset_of_ball_trimmed_block`: 60 x 40 x 25 about a ball
/// r 35.75. Every face moved in by `t`: past t = 3.89888 the inset block's corners lie within
/// the inset ball, and the plain box is left; before, the ball still cuts them. Shelled closed,
/// that same body is the cavity.
#[test]
fn a_ball_trimmed_block_moves_in_past_its_corners_to_the_plain_box() {
    let mut table = Table::default();
    let inset = |t: f64| trimmed_volume([30.0 - t, 20.0 - t, 12.5 - t], 35.75 - t);
    assert!((inset(4.0) - 28288.0).abs() < 1e-9 && (inset(3.0) - 34882.1241).abs() < 1e-3);
    for seam in SEAMS {
        let b = op(
            &block([-30.0, -20.0, 0.0], [60.0, 40.0, 25.0]),
            &sphere(&about([0.0, 0.0, 12.5], seam), 35.75),
            BooleanOp::Intersect,
        );
        let all: Vec<FaceId> = b.faces().map(scx_brep::Face::id).collect();
        for t in [1.0, 3.0, 3.8, 3.95, 4.0, 6.0, 12.0] {
            let faces = (t > 3.9).then_some(6);
            let what = format!("in {t}, seam {seam}");
            table.case(&what, &moved(&b, &all, -t), inset(t), faces);
            table.case(
                &format!("hollow {what}"),
                &shelled(&b, &[], t),
                inset(0.0) - inset(t),
                faces.map(|n| n + all.len()),
            );
        }
    }
    table.done();
}

/// The pin's `spherical_large_component_is_not_eliminated_when_small_strip_is`: the ball r 35.75
/// cut by x = 30, y = 20, z = 0 and z = 25 leaves two faces between the same four planes, the
/// strip at the corner and all the rest. Moved in by 4 the strip goes, the planes meet along an
/// edge at (26, 16), and the rest stays a ball of 31.75: a section at `h` from its middle is the
/// disc of radius `rho` less its segments past 26 and past 16, which share the corner past both.
#[test]
fn only_the_strip_at_the_corner_goes_where_the_same_planes_cut_the_rest_of_the_ball() {
    let segment = |rho: f64, x: f64| {
        let y = (rho * rho - x * x).max(0.0).sqrt();
        rho * rho * asin(y / rho) - x * y
    };
    // x > a, y > b in the disc: the integral of sqrt(rho^2 - x^2) - b
    let corner = |rho: f64, a: f64, b: f64| {
        let end = (rho * rho - b * b).sqrt();
        let under = |x: f64| 0.5 * (x * (rho * rho - x * x).sqrt() + rho * rho * asin(x / rho));
        under(end) - under(a) - b * (end - a)
    };
    let section = |h: f64| {
        let rho = (31.75_f64 * 31.75 - h * h).sqrt();
        core::f64::consts::PI * rho * rho - segment(rho, 26.0) - segment(rho, 16.0)
            + corner(rho, 26.0, 16.0)
    };
    // Simpson's rule over the heights 0 to 8.5, twice
    let (n, step) = (400, 8.5 / 400.0);
    let sum: f64 = (0..=n)
        .map(|i| {
            let w = match i {
                0 => 1.0,
                i if i == n => 1.0,
                i if i % 2 == 1 => 4.0,
                _ => 2.0,
            };
            w * section(f64::from(i) * step)
        })
        .sum();
    let want = 2.0 * sum * step / 3.0;
    let mut table = Table::default();
    for seam in SEAMS {
        let b = op(
            &block([-50.0, -50.0, 0.0], [80.0, 70.0, 25.0]),
            &sphere(&about([0.0, 0.0, 12.5], seam), 35.75),
            BooleanOp::Intersect,
        );
        let all: Vec<FaceId> = b.faces().map(scx_brep::Face::id).collect();
        assert_eq!(all.len(), 6);
        table.case(
            &format!("seam {seam}"),
            &moved(&b, &all, -4.0),
            want,
            Some(5),
        );
    }
    table.done();
}
