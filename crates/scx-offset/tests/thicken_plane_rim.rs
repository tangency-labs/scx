// Written for solidcorex. Apache-2.0.
//! `thicken` of a plane sheet whose rim has edges of any curve kind (row `PF3013`,
//! SolidCraft's weld sheets tilted off the axes): a plane's offset moves every point by one
//! vector, so every rim edge's image is the edge translated along the normal at its own
//! parameter, and its wall is the edge slid along the normal: a plane on a line, a cylinder
//! on a circle, the procedural extrusion of the ellipse on an ellipse (a tilted plane cut
//! by an upright tube), the ruled surface between the rim and its image on a NURBS curve.
//!
//! Each sheet is on a plane tilted off the axes, of either side, and is thickened out, in
//! and both ways. Each result is judged Full-clean with the volume `A t`, `A` the region's
//! area in closed form (an upright tube of radius `r` cuts the plane tilted by `a` in an
//! ellipse of semi-axes `r / cos a` and `r`), read nowhere from the kernel's build.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use core::f64::consts::{PI, TAU};

use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document, EdgeShape};
use scx_check::{Class, Scope};
use scx_curve::Curve;
use scx_make::Bound;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, Thicken, thicken};
use scx_planar::{Region, Segment};
use scx_surface::{Cylinder, Surface};

/// The square sheet's half side.
const HALF: f64 = 20.0;
/// The upright tube's radius.
const R: f64 = 2.625;

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn doc() -> Document {
    Document::default()
}

/// The plane tilted by `deg` about `y` through `(0, 0, 1.5)`: its normal `-(R z)` (the
/// lower face of a tilted plate, as SolidCraft's weld test copies it out) or, `up`, `R z`;
/// its `x` along `R x`.
fn tilted(deg: f64, up: bool) -> Frame {
    let (s, c) = fmath::sin_cos(deg.to_radians());
    let z = if up {
        Vec3::new(s, 0.0, c)
    } else {
        Vec3::new(-s, 0.0, -c)
    };
    Frame::new(Point3::new(0.0, 0.0, 1.5), z, Vec3::new(c, 0.0, -s)).unwrap()
}

/// The point of `frame`'s plane at its local `(x, y)`.
fn on(frame: &Frame, x: f64, y: f64) -> Point3 {
    frame.origin() + frame.x().as_vec() * x + frame.z().as_vec().cross(frame.x().as_vec()) * y
}

/// A sheet of `outer` on `frame`.
fn sheet(outer: Vec<Segment>, frame: &Frame) -> Brep {
    let d = doc();
    let region = Region::new(outer, vec![], d.resolution()).unwrap();
    scx_make::sheet(&[region], frame, &mut PlainCx::new().cx(&d))
        .unwrap()
        .body
}

/// The square `[-HALF, HALF]^2` on `frame`.
fn square(frame: &Frame) -> Brep {
    let p = [[-HALF, -HALF], [HALF, -HALF], [HALF, HALF], [-HALF, HALF]];
    let outer = (0..4)
        .map(|i| {
            let (a, b) = (p[i], p[(i + 1) % 4]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect();
    sheet(outer, frame)
}

/// The upright tube of radius `R` about the line through `(x, 0)` along `z`, whole round,
/// from `z = -20` to `20`.
fn tube(x: f64) -> Brep {
    let frame = Frame::new(Point3::new(x, 0.0, -20.0), Vec3::Z, Vec3::X).unwrap();
    let cyl = Surface::Cylinder(Cylinder::new(frame, mm(R), Sense::Forward).unwrap());
    let bound = Bound::Box(Extent2d::from_bounds(0.0, 0.0, TAU * R, 40.0).unwrap());
    scx_make::face(&cyl, &bound, &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

/// The square on `frame` trimmed by the tube about `(x, 0)`, keeping the part at local
/// `keep` (its `x`, on the plane's `y = 0`).
fn cut(frame: &Frame, x: f64, keep: f64) -> Brep {
    let got = scx_boolean::trim(
        &square(frame),
        &tube(x),
        &[on(frame, keep, 0.0)],
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    assert_eq!(got.faces().len(), 1);
    got
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// How many of `b`'s edges are of each kind: ellipses, NURBS curves.
fn kinds(b: &Brep) -> [usize; 2] {
    let mut n = [0; 2];
    for e in b.edges() {
        match e.shape() {
            EdgeShape::Curve {
                curve: Curve::Ellipse(_),
                ..
            } => n[0] += 1,
            EdgeShape::Curve {
                curve: Curve::Nurbs(_),
                ..
            } => n[1] += 1,
            _ => {}
        }
    }
    n
}

/// `sheet` thickened out, in and both ways: Solid, Full-clean, `faces` faces and the
/// volume `area` times the whole thickness.
fn judge(name: &str, sheet: &Brep, area: f64, faces: usize) {
    let ways = [
        (Thicken::Out(mm(0.03)), 0.03),
        (Thicken::In(mm(0.03)), 0.03),
        (Thicken::Out(mm(1.5)), 1.5),
        (Thicken::In(mm(0.7)), 0.7),
        (
            Thicken::Both {
                out: mm(0.4),
                inside: mm(0.25),
            },
            0.65,
        ),
    ];
    for (how, t) in ways {
        let body = thicken(sheet, how, Join::Extend, &mut PlainCx::new().cx(&doc()))
            .unwrap_or_else(|e| panic!("{name} {how:?}: {e:?}"))
            .body;
        let found = scx_check::check(&body, &mut PlainCx::new().cx(&doc()), Scope::Full).unwrap();
        assert_eq!(found.class, Class::Solid, "{name} {how:?}");
        assert!(found.is_clean(), "{name} {how:?}: {found:?}");
        assert_eq!(body.faces().len(), faces, "{name} {how:?}");
        let (got, want) = (vol(&body), area * t);
        assert!(
            (got - want).abs() <= 1e-8 * want,
            "{name} {how:?}: {got} vs {want}"
        );
    }
}

/// The tilts and sides each sheet is built on: a hair off flat (the weld test's 5 degrees)
/// and steep, each side up.
fn frames() -> Vec<(f64, bool)> {
    vec![(5.0, false), (5.0, true), (35.0, false), (35.0, true)]
}

/// The disc an upright tube cuts out of a tilted square (SolidCraft's spot under a tilted
/// sheet): one closed ellipse rim, its wall the ellipse's extrusion; the sheet, its offset
/// and the wall.
#[test]
fn a_tilted_disc_with_an_ellipse_rim_thickens() {
    for (deg, up) in frames() {
        let frame = tilted(deg, up);
        let x = 3.0;
        let disc = cut(&frame, x, x / fmath::cos(deg.to_radians()));
        assert_eq!(kinds(&disc)[0], 1, "{deg} {up}");
        let area = PI * R * R / fmath::cos(deg.to_radians());
        judge(&format!("disc {deg} {up}"), &disc, area, 3);
    }
}

/// The square with the half ellipse an upright tube on its right side's middle cuts out:
/// five lines and the ellipse arc, each line's wall a plane and the arc's its extrusion.
#[test]
fn a_tilted_square_notched_by_an_ellipse_thickens() {
    for (deg, up) in frames() {
        let frame = tilted(deg, up);
        let c = fmath::cos(deg.to_radians());
        let notched = cut(&frame, HALF * c, 0.0);
        assert_eq!(kinds(&notched)[0], 1, "{deg} {up}");
        let area = 4.0 * HALF * HALF - PI * R * R / (2.0 * c);
        judge(&format!("notch {deg} {up}"), &notched, area, 2 + 6);
    }
}

/// The half ellipse the notch leaves: the arc and one line.
#[test]
fn a_tilted_half_ellipse_thickens() {
    for (deg, up) in frames() {
        let frame = tilted(deg, up);
        let c = fmath::cos(deg.to_radians());
        let half = cut(&frame, HALF * c, HALF - 0.5);
        assert_eq!(kinds(&half)[0], 1, "{deg} {up}");
        let area = PI * R * R / (2.0 * c);
        judge(&format!("half {deg} {up}"), &half, area, 2 + 2);
    }
}

/// An oval drawn on the tilted plane (two ellipse arcs, SolidCraft's oval weld): its rim two
/// rational NURBS edges, each wall the surface ruled between the arc and its image.
#[test]
fn a_tilted_oval_with_nurbs_rims_thickens() {
    let (a, b) = (6.0, 2.5);
    let at = |t: f64| Point2::new(1.0 + a * fmath::cos(t), -2.0 + b * fmath::sin(t));
    let arc = |t0: f64, t1: f64| Segment::Ellipse {
        centre: Point2::new(1.0, -2.0),
        major: Vec2::new(a, 0.0),
        ratio: b / a,
        start: at(t0),
        end: at(t1),
        sense: Sense::Forward,
    };
    for (deg, up) in frames() {
        let oval = sheet(vec![arc(0.0, PI), arc(PI, TAU)], &tilted(deg, up));
        assert_eq!(kinds(&oval)[1], 2, "{deg} {up}");
        judge(&format!("oval {deg} {up}"), &oval, PI * a * b, 2 + 2);
    }
}

/// A rim of a line, a cubic and an ellipse arc (mixed kinds round one loop): the line's wall
/// a plane, the cubic's and the arc's ruled. The area is the closed form of each piece's
/// `(x y' - y x') / 2` (Green's theorem): the cubic's integrand a polynomial of degree 5,
/// exact under three Gauss points.
#[test]
fn a_tilted_sheet_of_mixed_rim_kinds_thickens() {
    let (p0, c1, c2, p3) = (
        Point2::new(8.0, 0.0),
        Point2::new(6.0, 6.0),
        Point2::new(-2.0, 7.0),
        Point2::new(-6.0, 4.0),
    );
    // The ellipse arc from `p3` round to `(-6, -4)`, centre `(-6, 0)`, semi-axes 3 and 4.
    let e_at = |t: f64| Point2::new(-6.0 + 3.0 * fmath::cos(t), 4.0 * fmath::sin(t));
    let arc = Segment::Ellipse {
        centre: Point2::new(-6.0, 0.0),
        major: Vec2::new(3.0, 0.0),
        ratio: 4.0 / 3.0,
        start: e_at(PI / 2.0),
        end: e_at(3.0 * PI / 2.0),
        sense: Sense::Forward,
    };
    let outer = vec![
        Segment::Cubic {
            start: p0,
            c1,
            c2,
            end: p3,
        },
        arc,
        Segment::line(e_at(3.0 * PI / 2.0), p0),
    ];
    // The cubic's part of the area.
    let gauss = [
        (-0.6_f64.sqrt(), 5.0 / 9.0),
        (0.0, 8.0 / 9.0),
        (0.6_f64.sqrt(), 5.0 / 9.0),
    ];
    let mut cubic = 0.0;
    for (g, w) in gauss {
        let s = 0.5 * (g + 1.0);
        let m = 1.0 - s;
        let p = |a: f64, b: f64, c: f64, d: f64| {
            m * m * m * a + 3.0 * m * m * s * b + 3.0 * m * s * s * c + s * s * s * d
        };
        let dp = |a: f64, b: f64, c: f64, d: f64| {
            3.0 * (m * m * (b - a) + 2.0 * m * s * (c - b) + s * s * (d - c))
        };
        let (x, y) = (p(p0.x, c1.x, c2.x, p3.x), p(p0.y, c1.y, c2.y, p3.y));
        let (dx, dy) = (dp(p0.x, c1.x, c2.x, p3.x), dp(p0.y, c1.y, c2.y, p3.y));
        cubic += 0.5 * w * 0.5 * (x * dy - y * dx);
    }
    // The ellipse arc's: `(x y' - y x') / 2` with `x = -6 + 3 cos t`, `y = 4 sin t` is
    // `(12 - 24 cos t) / 2`, over `[pi/2, 3 pi/2]`.
    let ellipse = 6.0 * PI + 12.0 * 2.0;
    // The line's from `(-6, -4)` to `(8, 0)`: `(x0 y1 - y0 x1) / 2`.
    let line = 0.5 * (-6.0 * 0.0 - (-4.0) * 8.0);
    let area = cubic + ellipse + line;
    for (deg, up) in frames() {
        let mixed = sheet(outer.clone(), &tilted(deg, up));
        assert_eq!(kinds(&mixed)[1], 2, "{deg} {up}");
        judge(&format!("mixed {deg} {up}"), &mixed, area, 2 + 3);
    }
}

/// The plane through `(0.2, -0.1, 1.5)` with normal `(0.31, -0.42, 0.85)` (or, `up` false,
/// its opposite): tilted about a general axis, not `y` (review `thicken-review-1`). A trim
/// there gives a closed ellipse rim the interval `2 pi` plus or minus an ulp (pi to 3 pi
/// exactly about `y`), which the wall's extrusion read as past a turn (normal down) or as one
/// ulp short of closing round its seam (normal up).
fn general(up: bool) -> Frame {
    let n = Vec3::new(0.31, -0.42, 0.85).normalized().unwrap().as_vec();
    let n = if up { n } else { -n };
    let x = Vec3::new(0.0, 1.0, 0.0)
        .cross(n)
        .normalized()
        .unwrap()
        .as_vec();
    Frame::new(Point3::new(0.2, -0.1, 1.5), n, x).unwrap()
}

/// The point of `frame`'s plane straight above world `(x, y)`.
fn above(frame: &Frame, x: f64, y: f64) -> Point3 {
    let (o, n) = (frame.origin(), frame.z().as_vec());
    Point3::new(x, y, o.z - ((x - o.x) * n.x + (y - o.y) * n.y) / n.z)
}

/// The upright tube of radius `r` about the line through `(x, y)` along `z`, whole round,
/// from `z = -40` to `40`.
fn tube_at(x: f64, y: f64, r: f64) -> Brep {
    let frame = Frame::new(Point3::new(x, y, -40.0), Vec3::Z, Vec3::X).unwrap();
    let cyl = Surface::Cylinder(Cylinder::new(frame, mm(r), Sense::Forward).unwrap());
    let bound = Bound::Box(Extent2d::from_bounds(0.0, 0.0, TAU * r, 80.0).unwrap());
    scx_make::face(&cyl, &bound, &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

/// `body` trimmed by `tool`, keeping the part at `keep`: one face.
fn trimmed(body: &Brep, tool: &Brep, keep: Point3) -> Brep {
    let got = scx_boolean::trim(body, tool, &[keep], &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    assert_eq!(got.faces().len(), 1);
    got
}

/// The disc an upright tube about `(3, 1)` cuts out of the square on a plane tilted about a
/// general axis, each side up: one closed ellipse rim, its wall the extrusion over exactly
/// one turn.
#[test]
fn a_generally_tilted_disc_with_an_ellipse_rim_thickens() {
    for up in [false, true] {
        let frame = general(up);
        let nz = frame.z().as_vec().z.abs();
        let disc = trimmed(
            &square(&frame),
            &tube_at(3.0, 1.0, R),
            above(&frame, 3.0, 1.0),
        );
        assert_eq!(kinds(&disc)[0], 1, "{up}");
        judge(&format!("general disc {up}"), &disc, PI * R * R / nz, 3);
    }
}

/// The square with the ellipse hole the same tube leaves: four plane walls and the hole's
/// extruded wall.
#[test]
fn a_generally_tilted_square_with_an_ellipse_hole_thickens() {
    for up in [false, true] {
        let frame = general(up);
        let nz = frame.z().as_vec().z.abs();
        let holed = trimmed(
            &square(&frame),
            &tube_at(3.0, 1.0, R),
            above(&frame, -8.0, -8.0),
        );
        assert_eq!(kinds(&holed)[0], 1, "{up}");
        let area = 4.0 * HALF * HALF - PI * R * R / nz;
        judge(&format!("general hole {up}"), &holed, area, 2 + 5);
    }
}

/// The ring between two closed ellipse rims (a disc cut again by a thinner tube inside it):
/// two extruded walls, each over exactly one turn.
#[test]
fn a_generally_tilted_ellipse_ring_thickens() {
    let inner = 1.0;
    for up in [false, true] {
        let frame = general(up);
        let nz = frame.z().as_vec().z.abs();
        let disc = trimmed(
            &square(&frame),
            &tube_at(3.0, 0.0, R),
            above(&frame, 3.0, 0.0),
        );
        let ring = trimmed(&disc, &tube_at(3.5, 0.4, inner), above(&frame, 1.0, 0.0));
        assert_eq!(kinds(&ring)[0], 2, "{up}");
        let area = PI * (R * R - inner * inner) / nz;
        judge(&format!("general ring {up}"), &ring, area, 2 + 2);
    }
}
