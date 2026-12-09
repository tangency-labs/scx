// Written for solidcorex. Apache-2.0.
//! The octahedron `|x| + |y| + |z| <= 10` chamfered edge after edge, each chamfer `sqrt(6)`
//! along both faces (row `PF2359`; blend-track's stand-in for solidcraft #13706,
//! `13706-chamfer-octahedron-edges-one-after-another-mitred-d2-449`, by @dudedagger42). The
//! chamfer of the equator edge from `(10, 0, 0)` to `(0, 10, 0)` is the plane `x + y = 8`,
//! square to the neighbouring equator edges. Their chamfers' rails meet it exactly at its
//! corners `(8, 0, ±2)`, at the end's own station: the end face is the section's plane, and
//! the chamfer ends on it with its whole end.
//!
//! **Truth.** Each cut body is convex: the octahedron less the half-spaces of its chamfers'
//! planes. Its volume is integrated in closed form over `z` (each `z` section a polygon,
//! its area quadratic in `z` between the breaks at `|z| = 2`, so Simpson's rule on each
//! piece is exact): one chamfer leaves `1296`, two `3784/3`, three `3680/3`.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)] // test

use scx_blend::{BlendAsk, Chamfer, Size, blend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Contacts, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_surface::blend::Section;

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn cx_run<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// `|x| + |y| + |z| <= 10`.
fn octahedron() -> Brep {
    let corners = [
        p(10.0, 0.0, 0.0),
        p(0.0, 10.0, 0.0),
        p(-10.0, 0.0, 0.0),
        p(0.0, -10.0, 0.0),
        p(0.0, 0.0, 10.0),
        p(0.0, 0.0, -10.0),
    ];
    // counter-clockwise from outside: the upper four round the top, the lower four round the
    // bottom the other way
    let rings = [
        vec![0, 1, 4],
        vec![1, 2, 4],
        vec![2, 3, 4],
        vec![3, 0, 4],
        vec![1, 0, 5],
        vec![2, 1, 5],
        vec![3, 2, 5],
        vec![0, 3, 5],
    ];
    cx_run(|cx| scx_make::polyhedron(&corners, &rings, cx).unwrap().body)
}

/// The straight edge whose midpoint is `m`.
fn edge_at(body: &Brep, m: Point3) -> EdgeId {
    let mut found = body.edges().filter(|e| {
        matches!(e.shape(), EdgeShape::Curve { curve, interval }
            if (curve.point(interval.mid()) - m).length() < 1e-9)
    });
    let e = found.next().expect("an edge there").id();
    assert!(found.next().is_none());
    e
}

fn chamfer(body: &Brep, m: Point3) -> Brep {
    let ask = BlendAsk {
        edges: vec![edge_at(body, m)],
        size: Size::Chamfer(Chamfer::Equal(Length::from_mm(6.0_f64.sqrt()))),
        section: Section::Chord,
    };
    cx_run(|cx| blend(body, &[ask], cx))
        .unwrap_or_else(|e| panic!("chamfer at {m:?}: {e:?}"))
        .done
        .body
}

fn vol(b: &Brep) -> f64 {
    let (mut s, mut u, stop) = (Scratch::new(), Budget::unlimited(), Stop::new());
    volume(b, RelAccuracy::new(1e-11).unwrap(), &mut s, &mut u, &stop)
        .unwrap()
        .value
}

fn sound(b: &Brep) {
    cx_run(|cx| {
        let report = scx_check::check(b, cx, Scope::Import).unwrap();
        assert_eq!(report.class, Class::Solid, "{report:?}");
        scx_check::contract(b, cx, Contacts::Refused).unwrap();
    });
    assert!(scx_brep::op::sampled_warnings(b).is_empty());
}

/// Row `PF2359`: the second and third equator chamfers each end at both ends on an earlier
/// chamfer square to their edge, their rails through that chamfer's corners at the station.
/// They were refused `Unrolled Partway` (the rail through the corner read as an overflow onto
/// the face beyond); they build to the closed form, as the pin builds them.
#[test]
fn equator_chamfers_end_on_the_earlier_chamfers_square_to_them() {
    let one = chamfer(&octahedron(), p(5.0, 5.0, 0.0));
    let two = chamfer(&one, p(4.5, -5.5, 0.0));
    let three = chamfer(&two, p(-5.5, 4.5, 0.0));
    for (b, want, faces) in [
        (&one, 1296.0, 9),
        (&two, 3784.0 / 3.0, 10),
        (&three, 3680.0 / 3.0, 11),
    ] {
        sound(b);
        let v = vol(b);
        assert!((v - want).abs() <= 1e-9 * want, "{v} against {want}");
        assert_eq!(b.faces().count(), faces);
    }
}

/// Row `PF2359`: after the four equator chamfers, the upper and lower edges are chamfered in
/// the case's order (13706 calls #17 to #38). Each one's end runs onto two earlier chamfers
/// meeting along a ridge (the first, `x + z = 8`, onto `x + y = 8` and `x - y = 8`, whose ridge
/// `x = 8, y = 0` it crosses at `(8, 0, 0)`, past its rails' ends along its spine). They were
/// refused `GeomError::Crossing` (the crossing was searched only across the round's width);
/// they build to the closed form, as the pin builds them, down to the case's `2944/3`.
#[test]
fn upper_and_lower_chamfers_end_on_two_earlier_chamfers() {
    let mut b = octahedron();
    for m in [
        p(5.0, 5.0, 0.0),
        p(4.5, -5.5, 0.0),
        p(-5.5, 4.5, 0.0),
        p(-5.0, -5.0, 0.0),
    ] {
        b = chamfer(&b, m);
    }
    // each edge's midpoint on the body it is chamfered on, and the volume after it: the
    // octahedron less every chamfer's half-space (module docs), the sections' areas
    // quadratic in `z` between whole numbers
    for (m, want, faces) in [
        (p(4.0, 0.0, 6.0), 1164.0, 13),
        (p(4.0, 0.0, -6.0), 3400.0 / 3.0, 14),
        (p(-4.5, 0.0, 5.5), 3316.0 / 3.0, 15),
        (p(-4.5, 0.0, -5.5), 3232.0 / 3.0, 16),
        (p(0.0, 5.0, 5.0), 3160.0 / 3.0, 17),
        (p(0.0, 5.0, -5.0), 3088.0 / 3.0, 18),
        (p(0.0, -5.0, 5.0), 3016.0 / 3.0, 19),
        (p(0.0, -5.0, -5.0), 2944.0 / 3.0, 20),
    ] {
        b = chamfer(&b, m);
        sound(&b);
        let v = vol(&b);
        assert!(
            (v - want).abs() <= 1e-9 * want,
            "at {m:?}: {v} against {want}"
        );
        assert_eq!(b.faces().count(), faces, "at {m:?}");
    }
}
