// Written for solidcorex. Apache-2.0.
//! The shell's seam step (research 80 `SE1b`, from the seam proposal researched by N3MI):
//! a drum drilled through its wall just short of its seam, whose hole's offset crosses the
//! seam, shelled closed and held to its closed-form volume; the outer wall keeps its seam.
//!
//! The case is the pin's #3353 drum (`issue_1453_shelled_cylinder_exact_edges.rs`), its
//! volume derived here in closed form (complete elliptic integrals by the AGM) where the
//! pin integrates it numerically.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;
use scx_brep::op::PlainCx;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, shell};
use scx_surface::Surface;

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn doc() -> Document {
    Document::default()
}

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = doc();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The complete elliptic integrals `K(k)` and `E(k)` by the arithmetic-geometric mean
/// (Abramowitz and Stegun 17.6).
fn elliptic(k: f64) -> (f64, f64) {
    let (mut a, mut b, mut c) = (1.0_f64, (1.0 - k * k).sqrt(), k);
    let (mut sum, mut p) = (0.5 * c * c, 0.5);
    while c.abs() > 1e-17 {
        (a, b, c) = ((a + b) / 2.0, (a * b).sqrt(), (a - b) / 2.0);
        p *= 2.0;
        sum += p * c * c;
    }
    let big_k = PI / (2.0 * a);
    (big_k, big_k * (1.0 - sum))
}

/// The volume a drill of radius `r` takes from a drum of radius `big_r` (`r < big_r`), its
/// axis square to the drum's through the drum's axis, starting `d` from that axis:
/// `int (sqrt(R^2 - y^2) - d) dA` over the drill's disc, where
/// `int_{-r}^{r} 2 sqrt((r^2 - y^2)(R^2 - y^2)) dy = 4R/3 ((R^2 + r^2) E(k) - (R^2 - r^2) K(k))`
/// with `k = r / R`.
fn hole(big_r: f64, r: f64, d: f64) -> f64 {
    let (k, e) = elliptic(r / big_r);
    let lens = 4.0 * big_r / 3.0 * ((big_r * big_r + r * r) * e - (big_r * big_r - r * r) * k);
    lens - PI * r * r * d
}

/// The drum of radius 50 and height 120 about z, its seam at +x, drilled with a hole of
/// radius 3 from 30 out through the wall at height 60, the hole's rim stopping 1.7 degrees
/// short of the seam.
fn drum() -> Brep {
    let d = doc();
    let plain = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let drum = scx_make::cylinder(&plain, mm(50.0), mm(120.0), &mut PlainCx::new().cx(&d)).unwrap();
    let at = fmath::asin(3.0 / 50.0) + 1.7_f64.to_radians();
    let (c, s) = (fmath::cos(at), fmath::sin(at));
    let dir = Vec3::new(c, s, 0.0);
    let start = Point3::new(30.0 * c, 30.0 * s, 60.0);
    let frame = Frame::new(start, dir, Vec3::Z).unwrap();
    let drill = scx_make::cylinder(&frame, mm(3.0), mm(25.0), &mut PlainCx::new().cx(&d)).unwrap();
    with_cx(|cx| boolean(&drum.body, &drill.body, BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

/// The face on the cylinder of radius `r`.
fn wall(b: &Brep, r: f64) -> Surface {
    b.faces()
        .map(|f| f.surface().clone())
        .find(|s| matches!(s, Surface::Cylinder(c) if (c.radius().mm() - r).abs() < 1e-9))
        .unwrap()
}

#[test]
fn a_drum_drilled_short_of_its_seam_shells_closed() {
    let b = drum();
    let want = PI * 50.0 * 50.0 * 120.0
        - hole(50.0, 3.0, 30.0)
        - (PI * 48.0 * 48.0 * 116.0 - hole(48.0, 5.0, 28.0));
    let run = || {
        with_cx(|cx| shell(&b, &[], mm(-2.0), Join::Extend, cx))
            .unwrap()
            .body
    };
    let s = run();
    let v = vol(&s);
    assert!((v - want).abs() <= 1e-9 * want, "{v} != {want}");
    assert_eq!(
        with_cx(|cx| scx_check::check(&s, cx, Scope::Import).unwrap().class),
        Class::Solid
    );
    // The outer drum and its hole, the cavity and its tube.
    assert_eq!(s.faces().count(), 10);
    // The outer wall is turned back: its seam is where the drum had it.
    assert_eq!(wall(&s, 50.0), wall(&b, 50.0));
    assert_eq!(
        scx_record::encode(&s).unwrap(),
        scx_record::encode(&run()).unwrap()
    );
}

/// The pin's case `shell/25115-shell-half-torus-notched-at-its-seam`: the upper half of a
/// torus (major radius 500, tube 0.5) with a vertical notch (a cylinder of radius 0.06 about
/// `(500.5 cos a, 500.5 sin a)`, up to 0.25) at its outer rim, shelled 0.05 inward with its
/// flat annulus open. The pin turns the torus band's seam clear of the notch first
/// (`shell_seams::placement_with`, `Clearance::TorusRims`); scx's shell needs no turn and
/// builds it with the notch on the seam (`a = 0`) and off it alike. Truth: the pin case's
/// analytic volume, `π² 500 (0.5² - 0.45²)` less the notch's overlap with the outer tube plus
/// its overlap with the cavity, enclosed in [234.40342077459, 234.40342080273] (the case's
/// tolerance, 2.5e-7, includes the enclosure).
#[test]
fn a_half_torus_notched_at_its_seam_shells_open() {
    let frame = |o: [f64; 3]| Frame::new(Point3::new(o[0], o[1], o[2]), Vec3::Z, Vec3::X).unwrap();
    let torus = scx_make::torus(
        &frame([0.0; 3]),
        mm(500.0),
        mm(0.5),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let upper = scx_make::block(
        &frame([-600.0, -600.0, 0.0]),
        [mm(1200.0), mm(1200.0), mm(1.0)],
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let half = with_cx(|cx| boolean(&torus, &upper, BooleanOp::Intersect, cx))
        .unwrap()
        .body;
    for a in [0.0_f64, 1.0] {
        let notch = scx_make::cylinder(
            &frame([500.5 * fmath::cos(a), 500.5 * fmath::sin(a), -0.1]),
            mm(0.06),
            mm(0.35),
            &mut PlainCx::new().cx(&doc()),
        )
        .unwrap()
        .body;
        let body = with_cx(|cx| boolean(&half, &notch, BooleanOp::Subtract, cx))
            .unwrap()
            .body;
        let open: Vec<_> = body
            .faces()
            .filter(|f| matches!(f.surface(), Surface::Plane(_)))
            .map(scx_brep::Face::id)
            .collect();
        assert_eq!(open.len(), 1, "a {a}");
        let done = with_cx(|cx| shell(&body, &open, mm(-0.05), Join::Extend, cx)).unwrap();
        let v = vol(&done.body);
        assert!(
            (v - 234.403_420_788_661_86).abs() <= 2.5e-7,
            "a {a}: volume {v}"
        );
        let class = with_cx(|cx| {
            scx_check::check(&done.body, cx, Scope::Import)
                .unwrap()
                .class
        });
        assert_eq!(class, Class::Solid, "a {a}");
    }
}

/// The volume a radial disc of radius `r`, its centre `off` from the axis's plane, takes out
/// of the cylinder of radius `big` about +z when it runs out from `x0` along +x: the integral
/// over the disc of `sqrt(big^2 - y^2) - x0`, with `y = off + r sin t` (the disc's width
/// `2 r cos t`), by Simpson's rule on 20000 panels (the integrand is smooth on the closed
/// interval; the rule's error is far under the 1e-9 the test asks).
fn radial_disc_to_wall(big: f64, r: f64, off: f64, x0: f64) -> f64 {
    let n = 20_000;
    let h = PI / f64::from(n);
    let g = |t: f64| {
        let (s, c) = (fmath::sin(t), fmath::cos(t));
        let y = off + r * s;
        2.0 * r * r * c * c * ((big * big - y * y).sqrt() - x0)
    };
    let mut sum = g(-PI / 2.0) + g(PI / 2.0);
    for i in 1..n {
        let t = -PI / 2.0 + f64::from(i) * h;
        sum += if i % 2 == 1 { 4.0 } else { 2.0 } * g(t);
    }
    sum * h / 3.0
}

/// A cylinder r 10, h 20 about +z (its seam the line at +x) with a blind radial hole r 2
/// from the wall in to x = 6 at z = 10, the hole's axis `off` beside the seam's plane (at
/// `2 + 1e-5` its wall passes 1e-5 from the seam line); with `quarter`, the hole a quarter
/// turn round the axis (the pin's `radial_hole_off_seam`, tangency-labs/solidcore#3475).
fn radial_hole_off_seam(off: f64, quarter: bool) -> Brep {
    let d = doc();
    let up = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let body = scx_make::cylinder(&up, mm(10.0), mm(20.0), &mut PlainCx::new().cx(&d)).unwrap();
    let at = if quarter {
        Frame::new(
            Point3::new(-off, 6.0, 10.0),
            Vec3::Y,
            Vec3::new(0.0, 0.0, -1.0),
        )
    } else {
        Frame::new(
            Point3::new(6.0, off, 10.0),
            Vec3::X,
            Vec3::new(0.0, 0.0, -1.0),
        )
    }
    .unwrap();
    let hole = scx_make::cylinder(&at, mm(2.0), mm(8.0), &mut PlainCx::new().cx(&d)).unwrap();
    with_cx(|cx| boolean(&body.body, &hole.body, BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

fn counts(b: &Brep) -> [usize; 3] {
    [b.faces().count(), b.edges().count(), b.vertices().count()]
}

/// The pin's `a_cylinder_with_a_radial_hole_a_hair_off_its_seam_shells_to_its_closed_form`
/// (tangency-labs/solidcore#3475): the cylinder with a radial hole a hair off its seam,
/// shelled 1 in and open at its top, is the same part as the hole a quarter turn round the
/// axis. The hole 1e-5 across the seam line and 1e-3 off it are checked beside it.
///
/// Every face but the open top moves in by 1 and the convex edges are extended, so the
/// cavity is the r 9 cylinder from z = 1 to the top less the hole grown to r 3 from its
/// floor moved out to x = 5: `pi 81 19 - int over the r 3 disc of (sqrt(81 - y^2) - 5)`.
/// The body before is `pi 100 20 - int over the r 2 disc of (sqrt(100 - y^2) - 6)`.
///
/// With the hole's wall 1e-5 off the seam line or 1e-5 across it, scx's boolean puts the
/// hole's mouth through a vertex on the seam line, as the pin's does (the body has more
/// edges and vertices than its twin): the trigger of the pin's `shell_seams::touching_holes`.
/// scx's seam step carries a seam its loops split as one edge (`scx_brep::seam`), so the
/// shell needs no reading of the rim as a hole touching the seam. 1e-5 off the line and 1e-3
/// off it the shelled part has its twin's faces, edges and vertices; 1e-5 across the line the
/// outside's seam is cut across the mouth's sliver past the line, as the pin keeps it (the
/// pin asserts only the counts the shell adds): the same part, three edges more. Every shell
/// is Full-clean.
#[test]
fn a_cylinder_with_a_radial_hole_a_hair_off_its_seam_shells_to_its_closed_form() {
    for off in [2.0 + 1e-5, 2.0 - 1e-5, 2.0 + 1e-3] {
        let before = PI * 100.0 * 20.0 - radial_disc_to_wall(10.0, 2.0, off, 6.0);
        let cavity = PI * 81.0 * 19.0 - radial_disc_to_wall(9.0, 3.0, off, 5.0);
        let want = before - cavity;
        let mut seen: Vec<([usize; 3], [usize; 3])> = Vec::new();
        for quarter in [false, true] {
            let at = format!("off {off}, quarter {quarter}");
            let b = radial_hole_off_seam(off, quarter);
            let got = vol(&b);
            assert!(
                (got - before).abs() <= 1e-9 * before,
                "{at}: the body {got:.13} want {before:.13}"
            );
            let top = b
                .faces()
                .find(|f| {
                    matches!(f.surface(), Surface::Plane(p)
                        if (p.frame().origin().z - 20.0).abs() < 1e-9)
                })
                .unwrap()
                .id();
            let s = with_cx(|cx| shell(&b, &[top], mm(-1.0), Join::Extend, cx))
                .unwrap_or_else(|e| panic!("{at}: {e:?}"))
                .body;
            assert_eq!(
                with_cx(|cx| scx_check::check(&s, cx, Scope::Import).unwrap().class),
                Class::Solid,
                "{at}"
            );
            let got = vol(&s);
            assert!(
                (got - want).abs() <= 1e-9 * want,
                "{at}: {got:.13} want {want:.13}"
            );
            let full = with_cx(|cx| scx_check::check(&s, cx, Scope::Full).unwrap());
            assert!(full.list.is_empty(), "{at}: {:?}", full.list);
            seen.push((counts(&b), counts(&s)));
        }
        let [(input, shelled), (twin_input, twin)] = seen.as_slice() else {
            panic!("off {off}: two shells");
        };
        if off < 2.0 + 1e-4 {
            assert_ne!(
                input, twin_input,
                "off {off}: the mouth through a vertex of the seam"
            );
        }
        // 1e-5 across the line the outside's seam crosses the mouth's sliver past it twice,
        // each crossing proved single (row `PF2841`), so the seam is cut across the mouth as
        // the pin's is: the sliver an edge of its own between two seam pieces, three edges and
        // two vertices more than the twin
        let want = if off < 2.0 { [9, 15, 10] } else { *twin };
        assert_eq!(
            *shelled, want,
            "off {off}: the shell's faces, edges and vertices"
        );
        assert_eq!(*twin, [9, 12, 8], "off {off}: the twin");
    }
}
