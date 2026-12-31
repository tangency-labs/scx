// Written for solidcorex. Apache-2.0.
//! A bead along a drawn spline (scx#3252): [`sweep_point_path`] given the spline itself
//! ([`PathPiece::Spline`]), not arcs fitted to it, makes one wall for each piece of the
//! section's outline however many fit points there are, and two caps on an open path.
//!
//! The volumes are closed forms on the spline's length, which is worked out here from the fit
//! points alone. Every section is square to the path, so an element of volume is
//! `(A - A kappa . c) ds` with `c` the section's centroid measured from the path and `kappa` the
//! path's curvature vector (Pappus): `A L` for a section centred on the path, and
//! `A (L - a theta)` for one whose centroid stands `a` to the left of a path in one plane that
//! turns by `theta` to the left in all.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_make::{PathFrame, Shape};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_paths::{PathPiece, PointPath, sweep_point_path};
use scx_planar::{Region, Segment};

/// How far a volume may be from its closed form, as a share of it.
const VOLUME: f64 = 1e-6;

/// The legs of the bead's section, a right triangle with its corner on the path.
const LEG: f64 = 1.5;

fn points(fit: &[[f64; 3]]) -> Vec<Point3> {
    fit.iter().map(|p| Point3::new(p[0], p[1], p[2])).collect()
}

/// The control points of each span of the centripetal Catmull-Rom spline through `fit`, by its
/// definition: the point before the first and after the last mirrored over them on an open
/// spline, and taken from the other end on one whose last fit point is its first.
fn spans(fit: &[Point3]) -> Vec<[Point3; 4]> {
    let n = fit.len();
    let closed = fit[0] == fit[n - 1];
    let before = if closed {
        fit[n - 2]
    } else {
        fit[0] + (fit[0] - fit[1])
    };
    let after = if closed {
        fit[1]
    } else {
        fit[n - 1] + (fit[n - 1] - fit[n - 2])
    };
    let mut all = vec![before];
    all.extend_from_slice(fit);
    all.push(after);
    let step = |a: Point3, b: Point3| a.distance(b).sqrt();
    all.windows(4)
        .map(|w| {
            let (a, h, c) = (step(w[0], w[1]), step(w[1], w[2]), step(w[2], w[3]));
            let leaving = (w[1] - w[0]) * (1.0 / a) - (w[2] - w[0]) * (1.0 / (a + h))
                + (w[2] - w[1]) * (1.0 / h);
            let arriving = (w[2] - w[1]) * (1.0 / h) - (w[3] - w[1]) * (1.0 / (h + c))
                + (w[3] - w[2]) * (1.0 / c);
            [
                w[1],
                w[1] + leaving * (h / 3.0),
                w[2] - arriving * (h / 3.0),
                w[2],
            ]
        })
        .collect()
}

/// The length of the spline through `fit`: Simpson's rule on each span's speed.
fn length(fit: &[Point3]) -> f64 {
    const N: u32 = 2000;
    let of = |b: &[Point3; 4]| {
        let speed = |i: u32| {
            let s = f64::from(i) / f64::from(N);
            let r = 1.0 - s;
            let d = (b[1] - b[0]) * (3.0 * r * r)
                + (b[2] - b[1]) * (6.0 * r * s)
                + (b[3] - b[2]) * (3.0 * s * s);
            d.length()
        };
        let inner: f64 = (1..N)
            .map(|i| speed(i) * if i % 2 == 1 { 4.0 } else { 2.0 })
            .sum();
        (speed(0) + inner + speed(N)) / (3.0 * f64::from(N))
    };
    spans(fit).iter().map(of).sum()
}

/// A disk of radius 1 centred on the path.
fn disk() -> Region {
    let o = Point2::new(0.0, 0.0);
    region(vec![Segment::circle(o, 1.0, Sense::Forward)])
}

/// The polygon through `corners`, given counter-clockwise.
fn polygon(corners: &[[f64; 2]]) -> Region {
    let at = |i: usize| {
        let c = corners[i % corners.len()];
        Point2::new(c[0], c[1])
    };
    region(
        (0..corners.len())
            .map(|i| Segment::line(at(i), at(i + 1)))
            .collect(),
    )
}

/// The bead's section: one leg up, the other to the left of the path. The plane's x axis is
/// world z and its y axis `tangent x z`, which is to the right.
fn bead() -> Region {
    polygon(&[[0.0, 0.0], [0.0, -LEG], [LEG, 0.0]])
}

fn region(outline: Vec<Segment>) -> Region {
    Region::new(outline, Vec::new(), Document::default().resolution()).unwrap()
}

/// `region`, its x axis up, swept along the drawn spline through `fit`: the body, which passes
/// the full check as one solid.
fn swept(region: &Region, fit: &[Point3], reversed: bool) -> Brep {
    let path = PointPath {
        pieces: vec![PathPiece::Spline {
            fit: fit.to_vec(),
            reversed,
        }],
    };
    let all = spans(fit);
    let (at, along) = if reversed {
        let b = all[all.len() - 1];
        (b[3], b[2] - b[3])
    } else {
        (all[0][0], all[0][1] - all[0][0])
    };
    let plane = Frame::new(at, along, Vec3::Z).unwrap();
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let made = sweep_point_path(
        region,
        &plane,
        &path,
        &PathFrame::Shaped(Shape::PLAIN),
        &mut cx,
        &mut Budget::unlimited(),
    )
    .unwrap();
    let owed = Owed::PathSkin;
    assert_eq!(made.faces.basis, Some(Basis::Sampled { owed }));
    let mut plain = scx_brep::op::PlainCx::new();
    let report =
        scx_check::check(&made.body, &mut plain.cx(&doc), scx_check::Scope::Import).unwrap();
    assert!(report.list.is_empty(), "{:?}", report.list);
    assert_eq!(report.class, scx_check::Class::Solid);
    made.body
}

/// `body` has `faces` faces and the volume `want`.
fn holds(body: &Brep, faces: usize, want: f64, what: &str) {
    assert_eq!(body.faces().count(), faces, "{what}: faces");
    let spec = MassSpec::new(RelAccuracy::new(1e-10).unwrap()).with_about(Point3::ORIGIN);
    let got = mass(
        body,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .volume;
    let off = (got - want).abs() / want;
    assert!(
        off <= VOLUME,
        "{what}: volume {got}, want {want}, off by {off:e} of it"
    );
}

/// The angle a spline in the xy plane turns by to the left from its start to its end, for one
/// that turns by less than half a turn.
fn turned(fit: &[Point3]) -> f64 {
    let all = spans(fit);
    let (first, last) = (all[0], all[all.len() - 1]);
    let (a, b) = (first[1] - first[0], last[3] - last[2]);
    fmath::atan2(a.cross(b).dot(Vec3::Z), a.dot(b))
}

/// A wave in a plane through nine points, up and down four times, longer at its end.
fn wave() -> Vec<Point3> {
    points(&[
        [0.0, 0.0, 0.0],
        [10.0, 4.0, 0.0],
        [20.0, 0.0, 0.0],
        [30.0, 4.0, 0.0],
        [40.0, 0.0, 0.0],
        [50.0, 4.0, 0.0],
        [60.0, 0.0, 0.0],
        [70.0, 4.0, 0.0],
        [85.0, 9.0, 0.0],
    ])
}

/// The curve in space of scx#3252.
fn in_space() -> Vec<Point3> {
    points(&[
        [0.0, 0.0, 0.0],
        [10.0, 4.0, 0.0],
        [20.0, 0.0, 3.0],
        [30.0, 4.0, 0.0],
    ])
}

#[test]
fn a_wave_in_a_plane_is_one_wall_a_side() {
    let fit = wave();
    let long = length(&fit);
    holds(&swept(&disk(), &fit, false), 3, PI * long, "disk");
    // the section's centroid stands a third of a leg to the left of the path
    let area = 0.5 * LEG * LEG;
    let want = area * (long - LEG / 3.0 * turned(&fit));
    holds(&swept(&bead(), &fit, false), 5, want, "bead");
}

#[test]
fn a_curve_in_space_is_one_wall_a_side() {
    let fit = in_space();
    let long = length(&fit);
    holds(&swept(&disk(), &fit, false), 3, PI * long, "disk");
    holds(&swept(&disk(), &fit, true), 3, PI * long, "disk, reversed");
    let square = polygon(&[[-1.0, -1.0], [1.0, -1.0], [1.0, 1.0], [-1.0, 1.0]]);
    holds(&swept(&square, &fit, false), 6, 4.0 * long, "square");
    // no closed form for a section off the path: its faces and the full check only
    assert_eq!(swept(&bead(), &fit, false).faces().count(), 5, "bead");
}

#[test]
fn a_closed_spline_is_one_wall_a_side_and_no_caps() {
    // counter-clockwise, so the bead stands on the inside
    let flat = points(&[
        [0.0, 0.0, 0.0],
        [20.0, -4.0, 0.0],
        [40.0, 0.0, 0.0],
        [44.0, 20.0, 0.0],
        [20.0, 30.0, 0.0],
        [-4.0, 18.0, 0.0],
        [0.0, 0.0, 0.0],
    ]);
    let long = length(&flat);
    holds(&swept(&disk(), &flat, false), 1, PI * long, "flat, disk");
    let area = 0.5 * LEG * LEG;
    let want = area * (long - LEG / 3.0 * 2.0 * PI);
    holds(&swept(&bead(), &flat, false), 3, want, "flat, bead");

    let space = points(&[
        [0.0, 0.0, 0.0],
        [20.0, -4.0, 6.0],
        [40.0, 0.0, 0.0],
        [44.0, 20.0, 5.0],
        [20.0, 30.0, -3.0],
        [-4.0, 18.0, 4.0],
        [0.0, 0.0, 0.0],
    ]);
    let long = length(&space);
    holds(&swept(&disk(), &space, false), 1, PI * long, "space, disk");
}
