// Written for solidcorex. Apache-2.0.
//! `thicken` of a cylinder sheet whose rim has spline edges (row `PF2760`, SolidCraft's weld
//! zones on a tube): a cylinder's offset scales every point's part square to the axis by
//! `(R + d) / R`, an affine map, so each spline rim's image is the rim mapped by it at its own
//! parameter, and its wall is the surface ruled between the two. The sheets are a tube's
//! strip trimmed by a second, radial tube, as the weld zones are: one with a half-round notch
//! out of its lower side (the rim a circle arc, the spline, a circle arc), one the zone inside
//! the radial tube above a circle (the rim the spline and one arc), one the whole inside of
//! the radial tube (the rim one closed spline, row `PF2769`). Each is thickened out and
//! in, on a cylinder of either sense, and judged Full-clean with the volume of the closed
//! form `A |(R + t)^2 - R^2| / 2`, `A` the region's area in angle and height, the notch's
//! half round integrated in closed-form variables by Gauss quadrature, read nowhere from the
//! kernel's build.

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_make::Bound;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, OffsetError, Thicken, thicken};
use scx_surface::{Cylinder, Surface};

/// The tube's radius, the weld sheets' own.
const R: f64 = 50.0;
/// The radial tube's radius.
const RHO: f64 = 2.5;
/// The strip's length round the tube in its `u` (an angle of about 0.167): its sides are
/// about 4.2 to each side of the radial tube's axis, clear of it.
const U1: f64 = 9.0;
/// The level of the radial tube's axis, and the strip's height.
const Z0: f64 = -10.0;
const H: f64 = 20.0;

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn doc() -> Document {
    Document::default()
}

fn tube(sense: Sense) -> Surface {
    Surface::Cylinder(Cylinder::new(Frame::WORLD, mm(R), sense).unwrap())
}

/// The strip's angle, read off its far side's point.
fn angle() -> f64 {
    let p = tube(Sense::Forward).point(Point2::new(U1, 0.0));
    fmath::atan2(p.y, p.x)
}

/// The radial tube's axis direction: at the strip's middle angle.
fn radial() -> Vec3 {
    let mid = angle() / 2.0;
    Vec3::new(fmath::cos(mid), fmath::sin(mid), 0.0)
}

/// The tube's face over `u` in `[0, U1]` (angles `[0, angle()]`) and heights `[z0, z1]`, of
/// `sense`.
fn strip(sense: Sense, z0: f64, z1: f64) -> Brep {
    let cyl = tube(sense);
    let bound = Bound::Box(Extent2d::from_bounds(0.0, z0, U1, z1).unwrap());
    scx_make::face(&cyl, &bound, &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

/// The radial tube, whole round, from inside the strip's tube to past it, its seam on its far
/// side from the strip.
fn tool() -> Brep {
    let frame = Frame::new(Point3::new(0.0, 0.0, Z0), radial(), -Vec3::Z).unwrap();
    let tube = Surface::Cylinder(Cylinder::new(frame, mm(RHO), Sense::Forward).unwrap());
    let round = 2.0 * core::f64::consts::PI * RHO;
    let bound = Bound::Box(Extent2d::from_bounds(0.0, R - 10.0, round, R + 10.0).unwrap());
    scx_make::face(&tube, &bound, &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

/// The point of the strip's tube at its middle angle and height `z`.
fn at(z: f64) -> Point3 {
    let r = radial() * R;
    Point3::new(r.x, r.y, z)
}

fn trimmed(target: &Brep, keep: Point3) -> Brep {
    let sheet = scx_boolean::trim(target, &tool(), &[keep], &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    assert_eq!(sheet.faces().len(), 1);
    sheet
}

/// The strip above the radial tube's axis with the half round inside the tube cut out.
fn notch(sense: Sense) -> Brep {
    trimmed(&strip(sense, Z0, Z0 + H), at(Z0 + H - 1.0))
}

/// The zone inside the radial tube above its axis's level: the half round the notch leaves.
fn zone(sense: Sense) -> Brep {
    trimmed(&strip(sense, Z0, Z0 + H), at(Z0 + 1.0))
}

/// The area, in angle and height, of the half of the radial tube's inside on one side of its
/// axis's level: with `R sin(theta) = RHO sin(phi)` the half round's height is
/// `RHO cos(phi)` and `d theta = RHO cos(phi) d phi / sqrt(R^2 - RHO^2 sin^2 phi)`, a smooth
/// integrand over `[-pi/2, pi/2]`, by five Gauss points on each of 16 cells.
fn half_round() -> f64 {
    let g = [
        (-0.906_179_845_938_664, 0.236_926_885_056_189_1),
        (-0.538_469_310_105_683, 0.478_628_670_499_366_5),
        (0.0, 0.568_888_888_888_888_9),
        (0.538_469_310_105_683, 0.478_628_670_499_366_5),
        (0.906_179_845_938_664, 0.236_926_885_056_189_1),
    ];
    let cells = 16;
    let pi = core::f64::consts::PI;
    let w = pi / f64::from(cells);
    let mut total = 0.0;
    for i in 0..cells {
        for &(a, wa) in &g {
            let phi = -pi / 2.0 + w * (f64::from(i) + f64::midpoint(a, 1.0));
            let (s, c) = fmath::sin_cos(phi);
            total += wa / 2.0 * w * RHO * RHO * c * c / (R * R - RHO * RHO * s * s).sqrt();
        }
    }
    total
}

fn thicken_with(sheet: &Brep, how: Thicken) -> Result<Brep, OffsetError> {
    let d = doc();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    thicken(sheet, how, Join::Extend, &mut cx).map(|done| done.body)
}

fn thick(sheet: &Brep, how: Thicken) -> Brep {
    thicken_with(sheet, how).unwrap()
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

/// Thickened each way on a cylinder of each sense: Full-clean, `faces` faces, and the
/// volume of `area` swept between the radii the thickness spans.
fn judge(name: &str, sheet: impl Fn(Sense) -> Brep, area: f64, faces: usize) {
    for sense in [Sense::Forward, Sense::Reversed] {
        let s = sheet(sense);
        for (how, t) in [(Thicken::Out(mm(0.03)), 0.03), (Thicken::In(mm(0.5)), -0.5)] {
            // the radius the layer moves to: along the natural normal, outward on a forward
            // tube
            let other = R + t * sense.sign();
            let body = thick(&s, how);
            let found =
                scx_check::check(&body, &mut PlainCx::new().cx(&doc()), Scope::Full).unwrap();
            let want = area * (other * other - R * R).abs() / 2.0;
            let got = vol(&body);
            assert_eq!(found.class, Class::Solid, "{name} {sense:?} {how:?}");
            assert!(found.is_clean(), "{name} {sense:?} {how:?}: {found:?}");
            assert_eq!(body.faces().len(), faces, "{name} {sense:?} {how:?}");
            assert!(
                (got - want).abs() <= 1e-7 * want,
                "{name} {sense:?} {how:?}: {got} vs {want}"
            );
        }
    }
}

/// The strip with the half-round notch: its lower rim a circle arc, the spline the radial
/// tube cuts, and another arc; each arc's wall a plane, the spline's ruled.
#[test]
fn a_tube_strip_notched_by_a_radial_tube_thickens() {
    judge("notch", notch, angle() * H - half_round(), 8);
}

/// The zone inside the radial tube above its axis's level (SolidCraft's edge zone): the
/// spline and one arc.
#[test]
fn a_tube_zone_inside_a_radial_tube_thickens() {
    judge("zone", zone, half_round(), 4);
}

/// The whole inside of the radial tube, out of a strip of a forward tube that runs past it on
/// every side (SolidCraft's edge zones held a hair past the band): its rim one closed spline.
/// (On a reversed tube the trim refuses `DoesNotCut` today, a boolean gap of its own.)
fn round() -> Brep {
    trimmed(&strip(Sense::Forward, Z0 - 5.0, Z0 + 5.0), at(Z0))
}

/// Full finds nothing on `body`, and decides all but at most one sheet-to-wall crossing near
/// the closed rim's vertex: the undecided `SsiRefused { Unresolved }` between the sheet's
/// face and the ruled wall that row `PF2765` owns (tighten to `is_clean` when it lands).
fn full_but_pf2765(body: &Brep, what: &str) {
    let found = scx_check::check(body, &mut PlainCx::new().cx(&doc()), Scope::Full).unwrap();
    assert_eq!(found.class, Class::Solid, "{what}");
    assert!(found.list.is_empty(), "{what}: {found:?}");
    assert!(found.undecided.len() <= 1, "{what}: {found:?}");
    assert!(
        found.undecided.iter().all(|u| {
            matches!(u, scx_check::Undecided::SsiRefused { .. })
                && format!("{u:?}").contains("Unresolved")
        }),
        "{what}: {found:?}"
    );
}

/// The whole round, out and in: the sheet, its offset and the one ruled wall, with the
/// volume of twice the half round.
#[test]
fn a_tube_zone_whole_inside_a_radial_tube_thickens() {
    let sheet = round();
    let area = 2.0 * half_round();
    for (how, t) in [(Thicken::Out(mm(0.03)), 0.03), (Thicken::In(mm(0.5)), -0.5)] {
        let body = thick(&sheet, how);
        full_but_pf2765(&body, &format!("{how:?}"));
        assert_eq!(body.faces().len(), 3, "{how:?}");
        let other = R + t;
        let want = area * (other * other - R * R).abs() / 2.0;
        let got = vol(&body);
        assert!(
            (got - want).abs() <= 1e-7 * want,
            "{how:?}: {got} vs {want}"
        );
    }
}

/// The weld test's thicknesses, halved from 0.024 down past the resolution (row `PF2769`):
/// the round builds with its closed-form volume while the thickness is above the section
/// tolerance; at or under it, where its ruled wall's two sides (the rim and its image, the
/// thickness apart) run together under the health check, `Thickness` is answered and
/// nothing is built.
#[test]
fn a_round_thickened_by_halves_builds_until_its_wall_sides_run_together() {
    let sheet = round();
    let area = 2.0 * half_round();
    let mut t: f64 = 0.024;
    let (mut built, mut refused) = (0, 0);
    while t > 4.0e-6 {
        match thicken_with(&sheet, Thicken::Out(mm(t))) {
            Ok(body) => {
                assert!(t > scx_surface::SECTION_TOL, "{t}");
                full_but_pf2765(&body, &format!("{t}"));
                let other = R + t;
                let want = area * (other * other - R * R) / 2.0;
                let got = vol(&body);
                assert!((got - want).abs() <= 1e-7 * want, "{t}: {got} vs {want}");
                built += 1;
            }
            Err(OffsetError::Thickness { value }) => {
                assert!(t <= scx_surface::SECTION_TOL, "{t}");
                assert_eq!(value, t);
                refused += 1;
            }
            Err(e) => panic!("{t}: {e:?}"),
        }
        t /= 2.0;
    }
    // 0.024 / 2^10 = 2.34e-5 is the last above 2e-5; 1.17e-5 (above the zone) and 5.9e-6
    // (under it) are refused
    assert_eq!((built, refused), (11, 2));
}

/// A rim of circles and lines stands on planes: a thickness between the zone and the
/// section tolerance still builds, as there is no ruled wall.
#[test]
fn a_strip_with_no_spline_rim_builds_under_the_section_tolerance() {
    let t = 1.5e-5;
    assert!(t > 1.0e-5 && t <= scx_surface::SECTION_TOL);
    let body = thick(&strip(Sense::Forward, Z0, Z0 + H), Thicken::Out(mm(t)));
    let found = scx_check::check(&body, &mut PlainCx::new().cx(&doc()), Scope::Full).unwrap();
    assert!(found.is_clean(), "{found:?}");
    let other = R + t;
    let want = angle() * H * (other * other - R * R) / 2.0;
    let got = vol(&body);
    assert!((got - want).abs() <= 1e-7 * want, "{got} vs {want}");
}
