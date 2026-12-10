// Written for solidcorex. Apache-2.0.
//! A sweep through corners of a few hundredths of a milliradian next to an arc piece
//! (PF2592, SolidCraft's `sweep` design: a handle). Its path is a line, an arc through a point
//! rounded to three decimals and a line, so the arc meets each line about `2.3e-5` rad off its
//! tangent: a corner, since the section turned across it moves `1.1e-4` mm, past the zone.
//! Each run is carried `0.008` mm past its corner and cut back to the mitre; the union then
//! met a run's lead wall beside the next run's wall, planes `2.3e-5` rad apart, and merged
//! them as one plane though the long wall's far edge stands `6.9e-4` mm off the short one's
//! plane (the two-plane closed form tested the short face's box alone).

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_boolean::{BooleanOp, boolean, boolean_with};
use scx_brep::op::{MergeFaces, PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_make::{Path, PathFrame, Piece, Shape, Turn, block, polyhedron, revolve, sweep};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};

fn doc() -> Document {
    Document::default()
}

/// The circle through three points of the plane `y = 0`, given as `(x, z)`: its centre.
fn centre_through(a: (f64, f64), b: (f64, f64), c: (f64, f64)) -> (f64, f64) {
    let d = 2.0 * (a.0 * (b.1 - c.1) + b.0 * (c.1 - a.1) + c.0 * (a.1 - b.1));
    let s = |p: (f64, f64)| p.0 * p.0 + p.1 * p.1;
    let ux = (s(a) * (b.1 - c.1) + s(b) * (c.1 - a.1) + s(c) * (a.1 - b.1)) / d;
    let uz = (s(a) * (c.0 - b.0) + s(b) * (a.0 - c.0) + s(c) * (b.0 - a.0)) / d;
    (ux, uz)
}

/// The design's path in the plane `y = 0`: up `z` 30, the three-point arc through
/// `(8.787, 51.213)` to `(30, 60)`, then along `x` to 60. Its length too.
fn handle() -> (Vec<Piece>, f64) {
    let (a, b, c) = ((0.0, 30.0), (8.787, 51.213), (30.0, 60.0));
    let (ux, uz) = centre_through(a, b, c);
    let centre = Point3::new(ux, 0.0, uz);
    let start = Point3::new(a.0, 0.0, a.1);
    let end = Point3::new(c.0, 0.0, c.1);
    let (va, vc) = (start - centre, end - centre);
    let angle = fmath::atan2(va.cross(vc).length(), va.dot(vc));
    let axis = va.cross(vc).normalized().unwrap();
    let pieces = vec![
        Piece::Line {
            from: Point3::ORIGIN,
            to: start,
        },
        Piece::Arc {
            centre,
            axis,
            start,
            angle,
        },
        Piece::Line {
            from: end,
            to: Point3::new(60.0, 0.0, 60.0),
        },
    ];
    (pieces, 60.0 + va.length() * angle)
}

fn rectangle(hx: f64, hy: f64) -> Vec<Segment> {
    let q = Point2::new;
    let c = [q(-hx, -hy), q(hx, -hy), q(hx, hy), q(-hx, hy)];
    (0..4)
        .map(|i| Segment::line(c[i], c[(i + 1) % 4]))
        .collect()
}

/// Volume and area to a relative `1e-12`, with their stated errors.
fn volume_area(b: &Brep) -> [(f64, f64); 2] {
    let spec = MassSpec::new(RelAccuracy::new(1e-12).unwrap()).with_about(Point3::ORIGIN);
    let m = mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    [(m.volume, m.error.volume), (m.area, m.error.area)]
}

#[track_caller]
fn assert_within((got, error): (f64, f64), want: f64, what: &str) {
    let allowed = 1e-9 * want.abs();
    assert!(
        (got - want).abs() <= allowed && error <= allowed,
        "{what}: {got:e} (stated error {error:e}) vs {want:e}, allowed {allowed:e}"
    );
}

#[track_caller]
fn assert_full_clean(b: &Brep, what: &str) {
    let found =
        scx_check::check(b, &mut PlainCx::new().cx(&doc()), scx_check::Scope::Full).unwrap();
    assert!(found.list.is_empty(), "{what}: {found:?}");
    assert!(found.undecided.is_empty(), "{what}: {:?}", found.undecided);
    assert_eq!(found.class, scx_check::Class::Solid, "{what}");
}

/// The 8 x 5 rectangle along the handle builds, checks clean, and has the swept volume and
/// area: the rectangle's centroid is on the path, so each straight stretch is a prism to its
/// mitre plane through the joint and the arc Pappus's turn; the mitre's departure from
/// that is of the third order in the half corner (about 1e-15 here), and the caps add twice
/// the rectangle to the area.
#[test]
fn a_rectangle_round_an_arc_met_a_hair_off_tangent_builds_the_swept_volume() {
    let (pieces, length) = handle();
    let res = doc().resolution();
    let path = Path::new(&pieces, res).unwrap();
    let r = Region::new(rectangle(4.0, 2.5), Vec::new(), res).unwrap();
    let plane = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let m = sweep(
        &r,
        &plane,
        &path,
        &PathFrame::Shaped(Shape::PLAIN),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    assert_full_clean(&m.body, "handle");
    let [volume, area] = volume_area(&m.body);
    assert_within(volume, 40.0 * length, "volume");
    assert_within(area, 26.0 * length + 80.0, "area");
}

/// The volume a plane takes from the start of a torus segment, by Gauss-Legendre over the
/// tube's half-disc it reaches (`n` points each way: the integrand is analytic there). The
/// segment runs from its start meridian (`u = 0`, at `centre + major e_x`) towards `e_u`;
/// the plane passes through the meridian's centre, parallel to the torus's axis, and its
/// normal `m` points to the side taken. A point at distance `rho` from the axis is taken
/// over `u` in `[0, u_m(rho)]`, where `rho (a cos u + b sin u) = major a` (`a = e_x . m`,
/// `b = e_u . m`), on the half `rho > major` or `rho < major` where `(rho - major) a > 0`.
fn taken_from_start(major: f64, minor: f64, a: f64, b: f64, n: usize) -> f64 {
    let h = fmath::hypot(a, b);
    // `a cos u + b sin u = h sin(u + phi)` on the branch through `u = 0`, `b` taken positive
    let (a1, b1) = if b > 0.0 { (a, b) } else { (-a, -b) };
    let phi = fmath::atan2(a1, b1);
    // the half-disc on the taken side: cos v of one sign
    let side = a.signum();
    let (nodes, weights) = gauss_legendre(n);
    let half_pi = core::f64::consts::FRAC_PI_2;
    let mut sum = 0.0;
    for (i, &x) in nodes.iter().enumerate() {
        let v = half_pi * x; // v in (-pi/2, pi/2): cos v > 0
        for (j, &y) in nodes.iter().enumerate() {
            let s = 0.5 * minor * (y + 1.0);
            let rho = major + side * s * fmath::cos(v);
            let u = fmath::asin(major * a1 / (rho * h)) - phi;
            sum += weights[i] * weights[j] * rho * u * s;
        }
    }
    sum * half_pi * 0.5 * minor
}

/// Gauss-Legendre nodes and weights on `[-1, 1]`, by Newton on the Legendre recurrence.
fn gauss_legendre(n: usize) -> (Vec<f64>, Vec<f64>) {
    let pi = core::f64::consts::PI;
    let mut nodes = Vec::with_capacity(n);
    let mut weights = Vec::with_capacity(n);
    for i in 0..n {
        let mut x = fmath::cos(pi * (i as f64 + 0.75) / (n as f64 + 0.5));
        let mut dp = 1.0;
        for _ in 0..100 {
            let (mut p0, mut p1) = (1.0, x);
            for k in 2..=n {
                let k = k as f64;
                let p2 = ((2.0 * k - 1.0) * x * p1 - (k - 1.0) * p0) / k;
                p0 = p1;
                p1 = p2;
            }
            dp = n as f64 * (x * p1 - p0) / (x * x - 1.0);
            let step = p1 / dp;
            x -= step;
            if step.abs() < 1e-16 {
                break;
            }
        }
        nodes.push(x);
        weights.push(2.0 / ((1.0 - x * x) * dp * dp));
    }
    (nodes, weights)
}

/// The handle's arc run alone, a circle of radius 2 turned along the arc, less a box on the
/// line run's side of their mitre plane (PF2606). The plane is turned `1.16e-5` rad from the
/// torus's start meridian about the corner's axis, so it takes a sliver `2.3e-5` mm wide at
/// most from the torus's quarter faces beside the start: a loop whose area in the torus's
/// uv (about `2.3e-8`) the chart's enclosures of the cut's pcurve, `4e-5` wide over each
/// part where the curve runs along the meridian at `u = 0`, never showed (`LoopSense`).
/// The result checks clean and has the segment's Pappus volume less the sliver's.
#[test]
fn a_mitre_a_hair_off_an_arc_run_s_start_cuts_its_sliver() {
    let (pieces, _) = handle();
    let res = doc().resolution();
    let Piece::Arc {
        centre,
        axis,
        start,
        angle,
    } = pieces[1]
    else {
        panic!("the handle's second piece is its arc");
    };
    // the arc run's tube: the circle in the start meridian turned about the arc's axis
    let major = (start - centre).length();
    let radial = (start - centre).normalized().unwrap();
    let meridian = Frame::new(
        centre,
        radial.as_vec().cross(axis.as_vec()),
        radial.as_vec(),
    )
    .unwrap();
    let circle = Segment::circle(Point2::new(major, 0.0), 2.0, Sense::Forward);
    let region = Region::new(vec![circle], Vec::new(), res).unwrap();
    let mut cx = PlainCx::new();
    let run = revolve(
        &region,
        &meridian,
        Turn::Partial {
            from: 0.0,
            to: angle,
        },
        &mut cx.cx(&doc()),
    )
    .unwrap()
    .body;
    // the mitre: through the joint, square to the bisector of the line's and the arc's
    // tangents there; the box on the line's side
    let t1 = axis.as_vec().cross(radial.as_vec()).normalized().unwrap();
    let n = (Vec3::Z + t1.as_vec()).normalized().unwrap();
    let m = -n.as_vec();
    let x = axis.as_vec();
    let y = m.cross(x);
    let o = start - x * 5.0 - y * 5.0;
    let frame = Frame::new(o, m, x).unwrap();
    let ten = Length::from_mm(10.0);
    let cutter = block(&frame, [ten; 3], &mut cx.cx(&doc())).unwrap().body;
    let done = boolean(&run, &cutter, BooleanOp::Subtract, &mut cx.cx(&doc()))
        .unwrap_or_else(|e| panic!("{e}"));
    assert_full_clean(&done.body, "arc run less the box");
    let pi = core::f64::consts::PI;
    let e_x = radial.as_vec();
    let e_u = t1.as_vec();
    let taken = taken_from_start(major, 2.0, e_x.dot(m), e_u.dot(m), 48);
    let want = pi * 4.0 * major * angle - taken;
    assert!(taken > 0.0 && taken < 1e-3, "{taken:e}");
    assert_within(volume_area(&done.body)[0], want, "volume");
}

/// The hexahedron of `c` (corner `i` at `x = i & 1`, `y = i >> 1 & 1`, `z = i >> 2` of a box,
/// each face flat).
fn hexahedron(c: &[Point3; 8]) -> Brep {
    let rings: [[usize; 4]; 6] = [
        [0, 2, 3, 1],
        [4, 5, 7, 6],
        [0, 1, 5, 4],
        [2, 6, 7, 3],
        [0, 4, 6, 2],
        [1, 3, 7, 5],
    ];
    polyhedron(c, &rings, &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

/// The merge's question in brief: a 30 mm block and a 0.008 mm slab beside it whose top is
/// turned `2.3e-5` rad about their shared top edge. Over the slab the tops are one plane
/// within the zone; over the block they are `6.9e-4` mm apart at its far edge. United either
/// way round, the tops stay two faces (the other sides merge), and the body checks clean with
/// the two volumes.
#[test]
fn tops_a_hair_apart_in_angle_stay_two_faces_in_a_union() {
    let theta: f64 = 2.315e-5;
    let (w, d, h) = (0.008, 5.0, 8.0);
    let p = Point3::new;
    let block = hexahedron(&[
        p(0.0, 0.0, 0.0),
        p(30.0, 0.0, 0.0),
        p(0.0, d, 0.0),
        p(30.0, d, 0.0),
        p(0.0, 0.0, h),
        p(30.0, 0.0, h),
        p(0.0, d, h),
        p(30.0, d, h),
    ]);
    let rise = w * fmath::tan(theta);
    let slab = hexahedron(&[
        p(-w, 0.0, 0.0),
        p(0.0, 0.0, 0.0),
        p(-w, d, 0.0),
        p(0.0, d, 0.0),
        p(-w, 0.0, h + rise),
        p(0.0, 0.0, h),
        p(-w, d, h + rise),
        p(0.0, d, h),
    ]);
    let want = 30.0 * d * h + w * d * (h + rise / 2.0);
    for (what, a, b) in [
        ("block, slab", &block, &slab),
        ("slab, block", &slab, &block),
    ] {
        let done = boolean_with(
            a,
            b,
            BooleanOp::Union,
            MergeFaces::AcrossOperandEdges,
            &mut PlainCx::new().cx(&doc()),
        )
        .unwrap_or_else(|e| panic!("{what}: {e}"));
        assert_eq!(done.body.faces().count(), 7, "{what}");
        assert_full_clean(&done.body, what);
        assert_within(volume_area(&done.body)[0], want, what);
    }
}
