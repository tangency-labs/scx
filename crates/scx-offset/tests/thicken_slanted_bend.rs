// Written for solidcorex. Apache-2.0.
//! `thicken` of a bend cut at a slant (issue #1796): a cylinder sheet's rim on a plane that is not
//! square to its axis is an arc of an ellipse, and its offset is that ellipse scaled square to the
//! axis. The scaled axes stay square, but their product came out as a rounding and not as 0 for
//! about half the planes, and the sheet was refused (`Unsupported(Sheet(Edge))`). The sheets are a
//! quarter tube below planes that rise in 24 directions, the same tube with a window turned out of
//! its axis, and the issue's own folded sheet over eight slopes. Each is thickened to both sides
//! and judged Full-clean with its volume in closed form. The walls along a rim run square to the
//! cylinder, so a sheet of area `A` in angle and height gives `A |(R + t)^2 - R^2| / 2`.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::{FRAC_PI_2, FRAC_PI_4, SQRT_2};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_make::{Bound, Span};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, Thicken, thicken};
use scx_planar::{Polycurve, Segment};
use scx_surface::{Cylinder, Surface};

/// The tube's radius, and the heights its quarter runs between.
const R: f64 = 30.0;
const LOW: f64 = -20.0;
const HIGH: f64 = 60.0;

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// A quarter tube about the z axis, on x and y not negative.
fn quarter() -> Brep {
    let tube = Surface::Cylinder(Cylinder::new(Frame::WORLD, mm(R), Sense::Forward).unwrap());
    let bound = Bound::Box(Extent2d::from_bounds(0.0, LOW, R * FRAC_PI_2, HIGH).unwrap());
    with_cx(|cx| scx_make::face(&tube, &bound, cx))
        .unwrap()
        .body
}

/// `sheet` without what is in the block with one corner at `at`, its sides along `x`, square to
/// it, and along `z`.
fn without(sheet: &Brep, at: Point3, z: Vec3, x: Vec3, sizes: [f64; 3]) -> Brep {
    let frame = Frame::new(at, z, x).unwrap();
    let block = with_cx(|cx| scx_make::block(&frame, sizes.map(mm), cx)).unwrap();
    with_cx(|cx| boolean(sheet, &block.body, BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

/// `sheet` without what is above the plane through `at` with the normal `up`.
fn below(sheet: &Brep, at: Point3, up: Vec3) -> Brep {
    let frame = Frame::new(at, up, Vec3::X).unwrap();
    let (x, y) = (frame.x().as_vec(), frame.y().as_vec());
    without(sheet, at - x * 200.0 - y * 200.0, up, x, [400.0; 3])
}

/// Holds a thicken to its volume and the Full check.
fn held(what: &str, sheet: &Brep, how: Thicken, want: f64) {
    let made = with_cx(|cx| thicken(sheet, how, Join::Extend, cx));
    let made = made
        .unwrap_or_else(|e| panic!("{what}, {how:?}: {e:?}"))
        .body;
    let accuracy = RelAccuracy::new(1e-12).unwrap();
    let got = volume(
        &made,
        accuracy,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    );
    let got = got.unwrap().value;
    assert!(
        (got - want).abs() <= 1e-8 * want,
        "{what}, {how:?}: {got} != {want}"
    );
    let found = with_cx(|cx| scx_check::check(&made, cx, Scope::Full)).unwrap();
    assert!(
        found.list.is_empty() && found.undecided.is_empty(),
        "{what}, {how:?}: {found:?}"
    );
    assert_eq!(found.class, Class::Solid, "{what}, {how:?}");
}

/// The quarter tube's sheet of area `area` (radians times mm), 1 mm thick to each side.
fn held_both(what: &str, sheet: &Brep, area: f64) {
    held(
        what,
        sheet,
        Thicken::Out(mm(1.0)),
        area * ((R + 1.0) * (R + 1.0) - R * R) / 2.0,
    );
    held(
        what,
        sheet,
        Thicken::In(mm(1.0)),
        area * (R * R - (R - 1.0) * (R - 1.0)) / 2.0,
    );
}

/// The planes `z = 20 + a x + b y` of one slope, rising in 24 directions. The height over the
/// quarter turn is `20 + a R cos t + b R sin t`, so the area is `(20 - LOW) pi/2 + R (a + b)`.
fn planes(degrees: f64) {
    let rise = fmath::tan(degrees.to_radians());
    for k in 0..24 {
        let (sn, cs) = fmath::sin_cos(f64::from(k) * FRAC_PI_4 / 3.0);
        let (a, b) = (rise * cs, rise * sn);
        let sheet = below(
            &quarter(),
            Point3::new(0.0, 0.0, 20.0),
            Vec3::new(-a, -b, 1.0),
        );
        let area = (20.0 - LOW) * FRAC_PI_2 + R * (a + b);
        held_both(&format!("z = 20 + {a} x + {b} y"), &sheet, area);
    }
}

#[test]
fn a_bend_cut_at_5_degrees_thickens_whichever_way_the_plane_rises() {
    planes(5.0);
}

#[test]
fn a_bend_cut_at_20_degrees_thickens_whichever_way_the_plane_rises() {
    planes(20.0);
}

#[test]
fn a_bend_cut_at_45_degrees_thickens_whichever_way_the_plane_rises() {
    planes(45.0);
}

/// The quarter tube below `planes`' planes of other slopes, rising in 8 directions, turned and moved
/// off the world's axes: as a cylinder, as its spline copy, and as the copy with its round edges on
/// splines too. Each is made to one side, to the other and to both at once.
#[test]
fn a_turned_bend_and_its_spline_copies_thicken_to_either_side_and_both() {
    let doc = Document::default();
    let turn =
        Affine::rotation(Point3::new(3.0, 1.0, -2.0), Vec3::new(1.0, 2.0, 3.0), 0.7).unwrap();
    for degrees in [1.0_f64, 33.0, 50.0] {
        let rise = fmath::tan(degrees.to_radians());
        for k in 0..8 {
            let (sn, cs) = fmath::sin_cos(f64::from(k) * FRAC_PI_4);
            let (a, b) = (rise * cs, rise * sn);
            let up = Vec3::new(-a, -b, 1.0);
            let sheet = below(&quarter(), Point3::new(0.0, 0.0, 20.0), up);
            let mut turned = sheet.edit();
            turned.transform(&turn, &doc).unwrap();
            let sheet = turned.finish(&doc).unwrap().0;
            let face = [sheet.faces().next().unwrap().id()];
            let copy = with_cx(|cx| scx_local::convert_faces(&sheet, &face, cx)).unwrap();
            let copy = copy.done.body;
            let edges = scx_testkit::relations::arcs_as_nets(&copy).unwrap();
            let area = (20.0 - LOW) * FRAC_PI_2 + R * (a + b);
            for (kind, sheet) in [("cylinder", &sheet), ("spline", &copy), ("edges", &edges)] {
                let what = format!("{kind}, {degrees} degrees, direction {k}");
                held_both(&what, sheet, area);
                let how = Thicken::Both {
                    out: mm(1.0),
                    inside: mm(0.5),
                };
                let want = area * ((R + 1.0) * (R + 1.0) - (R - 0.5) * (R - 0.5)) / 2.0;
                held(&what, sheet, how, want);
            }
        }
    }
}

/// A square window of 12 mm, its middle `middle` degrees round the quarter, turned by `degrees`
/// out of the tube's axis. It takes the area of `1 / (R cos t)` over the square, `R sin t` the
/// distance from the middle, here by Simpson's rule over 64 by 64 parts.
#[test]
fn a_bend_with_a_turned_window_thickens() {
    for middle in [20.0_f64, 33.0, 45.0, 62.0] {
        let (sm, cm) = fmath::sin_cos(middle.to_radians());
        let (out, round) = (Vec3::new(cm, sm, 0.0), Vec3::new(-sm, cm, 0.0));
        for degrees in [0.0_f64, 10.0, 25.0, 45.0, 70.0] {
            let (sn, cs) = fmath::sin_cos(degrees.to_radians());
            let (x, y) = (round * cs + Vec3::Z * sn, Vec3::Z * cs - round * sn);
            let at = Point3::new(0.0, 0.0, 20.0) + out * (R - 10.0) - x * 6.0 - y * 6.0;
            let sheet = without(&quarter(), at, out, x, [12.0, 12.0, 20.0]);
            let part = |i: u32| {
                (
                    f64::from(i) * 12.0 / 64.0 - 6.0,
                    weight(i) * 12.0 / 64.0 / 3.0,
                )
            };
            let mut window = 0.0;
            for (p, wp) in (0..=64).map(part) {
                for (q, wq) in (0..=64).map(part) {
                    let s = p * cs - q * sn;
                    window += wp * wq / (R * R - s * s).sqrt();
                }
            }
            let area = (HIGH - LOW) * FRAC_PI_2 - window;
            held_both(
                &format!("at {middle}, turned by {degrees} degrees"),
                &sheet,
                area,
            );
        }
    }
}

/// Simpson's weight of place `i` out of 64.
fn weight(i: u32) -> f64 {
    match i {
        0 | 64 => 1.0,
        i if i % 2 == 1 => 4.0,
        _ => 2.0,
    }
}

/// The issue's sheet: a floor 10 long, a bend of 45 degrees with radius 2 about the line x = 0,
/// z = 2, and a wall 10 long, y from -8 to 0, cut by the plane `y = -4 + k (x - (1 + sqrt 2) z)`
/// with the side towards y = 0 kept.
///
/// It is `4 - k g` wide where `g = x - (1 + sqrt 2) z`. The integral of `g` is -50 along the
/// floor, `10 g(end) + 50 cos 45 (1 - (1 + sqrt 2))` along the wall from the bend's end, and
/// `2 (1 - cos 45) - 2 (1 + sqrt 2) (pi/4 - sin 45)` over the bend's angle.
#[test]
fn the_folded_sheet_of_issue_1796_thickens_at_every_slope() {
    let lean = 1.0 + SQRT_2;
    let half = 0.5 * SQRT_2;
    let end = Point2::new(2.0 * half, 2.0 - 2.0 * half);
    let foot = Point2::new(0.0, 0.0);
    let segments = vec![
        Segment::line(Point2::new(-10.0, 0.0), foot),
        Segment::arc(Point2::new(0.0, 2.0), foot, end, Sense::Forward),
        Segment::line(end, Point2::new(end.x + 10.0 * half, end.y + 10.0 * half)),
    ];
    let profile = Polycurve::new(segments, Document::default().resolution()).unwrap();
    // x along x, y along z, up along -y
    let frame = Frame::new(Point3::ORIGIN, -Vec3::Y, Vec3::X).unwrap();
    let span = Span::new(mm(0.0), mm(8.0));
    let whole = with_cx(|cx| scx_make::extrude_sheet(&profile, &frame, span, cx))
        .unwrap()
        .body;
    let floor = -50.0;
    let wall = 10.0 * (end.x - lean * end.y) + 50.0 * half * (1.0 - lean);
    let bend = 2.0 * (1.0 - half) - 2.0 * lean * (FRAC_PI_4 - half);
    for k in [0.0, 0.0005, 0.001, 0.002, 0.01, 0.05, 0.125, 0.25] {
        let sheet = below(
            &whole,
            Point3::new(0.0, -4.0, 0.0),
            Vec3::new(k, -1.0, -k * lean),
        );
        let flat = 80.0 - k * (floor + wall);
        let turn = 4.0 * FRAC_PI_4 - k * bend;
        for (z, inner, outer) in [(1.9, 1.0, 2.0), (-5.0, 2.0, 3.0)] {
            // towards the bend's axis, and away from it
            let how = Thicken::Toward {
                point: Point3::new(-5.0, -1.0, z),
                thickness: mm(1.0),
            };
            let want = flat + turn * (outer * outer - inner * inner) / 2.0;
            held(&format!("k = {k}"), &sheet, how, want);
        }
    }
}
