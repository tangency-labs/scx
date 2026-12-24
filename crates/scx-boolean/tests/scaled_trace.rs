// Written for solidcorex. Apache-2.0.
//! A body with traced edges moved by a similarity (row PF4213): a cylinder bitten by another
//! and a ball, united, meet along traced NURBS curves whose pcurves on the cylinders are the
//! curves seen through the cylinder's chart (`OnChart`). A uniform scale maps each cylinder
//! onto a cylinder and each curve onto its image, so the pcurves carry over (the moved curve
//! through the moved chart, the lift scaled with the cylinder's arc length and height) and the
//! moved body builds with `s^3` times the volume, Full clean, at any scale and with a turn and
//! a shift. On main the scale refused `Pcurve NoClosedForm` (curve Nurbs, surface Cylinder):
//! the pcurve was made again by `pcurve_of`, which has no closed form for a curve spanning
//! half a turn or more about its chord, as the bite's loop does.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
// The operands' geometry and the closed forms the test checks against, not code under test.
#![allow(clippy::disallowed_methods)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document, UseGeom};
use scx_check::Scope;
use scx_curve::Curve2;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_testkit::bodies::made::{cone, cylinder, sphere, torus};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn union(a: &Brep, b: &Brep) -> Brep {
    boolean(
        a,
        b,
        BooleanOp::Union,
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap_or_else(|e| panic!("union: {e:?}"))
    .body
}

/// A cylinder of radius 2 standing on z = 0, 8 high, bitten by one of radius 1.5 along x at
/// y = 1, z = 3 (it runs out of the first's side, so their curve is one loop over more than
/// half of each turn), and a ball of radius 1.5 about (1.1, 0.4, 6) on the first's wall.
fn traced() -> Brep {
    let doc = Document::default();
    let up = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let across = Frame::new(Point3::new(-4.0, 1.0, 3.0), Vec3::X, Vec3::Y).unwrap();
    let ball = Frame::new(Point3::new(1.1, 0.4, 6.0), Vec3::Z, Vec3::X).unwrap();
    let a = cylinder(&up, mm(2.0), mm(8.0), &doc).unwrap().body;
    let b = cylinder(&across, mm(1.5), mm(8.0), &doc).unwrap().body;
    let c = sphere(&ball, mm(1.5), &doc).unwrap().body;
    union(&union(&a, &b), &c)
}

fn moved(b: &Brep, a: &Affine) -> Brep {
    let doc = Document::default();
    let mut d = b.edit();
    d.transform(a, &doc)
        .unwrap_or_else(|e| panic!("transform: {e}"));
    d.finish(&doc)
        .unwrap_or_else(|u| panic!("finish after the map: {}", u.cause))
        .0
}

fn vol(b: &Brep) -> f64 {
    let accuracy = RelAccuracy::new(1e-10).unwrap();
    let (scratch, budget) = (&mut Scratch::new(), &mut Budget::unlimited());
    volume(b, accuracy, scratch, budget, &Stop::new())
        .unwrap()
        .value
}

/// How many uses lie on a cylinder with an exact pcurve through its chart (a traced edge's).
fn traced_on_cylinders(b: &Brep) -> usize {
    b.faces()
        .filter(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .flat_map(scx_brep::Face::uses)
        .filter(|u| {
            matches!(
                u.geom(),
                UseGeom::Pcurve {
                    curve: Curve2::OnChart(_),
                    ..
                }
            )
        })
        .count()
}

/// The Full check is clean, but for `WideEdge` findings where `wide` is set.
fn full_clean(b: &Brep, wide: bool, what: &str) {
    let mut found =
        scx_check::check(b, &mut PlainCx::new().cx(&Document::default()), Scope::Full).unwrap();
    if wide {
        found
            .list
            .retain(|f| !matches!(f, scx_check::Finding::WideEdge { .. }));
    }
    assert!(
        found.list.is_empty() && found.undecided.is_empty(),
        "{what}: {:?} {:?}",
        found.list,
        found.undecided
    );
}

/// Scaled by 3, 0.5, 1e3 and 1e-3 about a point off the origin, and by 3 with a turn and a
/// shift: each builds, Full clean (but for 1e3's edges at the validity limit, PF4221), its
/// volume `s^3` times the original's, its faces and its traced pcurves on the cylinders the
/// original's.
#[test]
fn a_traced_body_scales_with_its_pcurves() {
    let body = traced();
    let (v, faces, traced) = (vol(&body), body.faces().count(), traced_on_cylinders(&body));
    assert!(traced > 0, "the union has traced pcurves on its cylinders");
    full_clean(&body, false, "original");
    let turn =
        Affine::rotation(Point3::new(0.3, -1.2, 0.7), Vec3::new(1.0, 2.0, -0.5), 0.9).unwrap();
    let shift = Affine::translation(Vec3::new(4.0, -3.5, 12.25));
    for (s, extra, what) in [
        (3.0, None, "3"),
        (0.5, None, "0.5"),
        (1e3, None, "1e3"),
        (1e-3, None, "1e-3"),
        (3.0, Some(shift * turn), "3, turned and shifted"),
    ] {
        let k = Affine::uniform_scaling(Point3::new(1.5, -0.25, 2.0), s).unwrap();
        let a = extra.map_or(k, |m| m * k);
        let m = moved(&body, &a);
        assert_eq!(m.faces().count(), faces, "{what}");
        assert_eq!(traced_on_cylinders(&m), traced, "{what}");
        let want = s * s * s * v;
        let got = vol(&m);
        assert!((got - want).abs() <= 1e-8 * want, "{what}: {got} vs {want}");
        // A scale of 1e3 widens every edge recorded within the resolution to the validity
        // limit, 1e3 zones, on any body: row PF4221, outside this one.
        full_clean(&m, s >= 1e3, what);
    }
}

/// A cylinder, a cone, a ball and a ring, each with a bore across it, and its volume from a
/// quadrature over the bore's disc outside the kernel.
fn bored() -> [(&'static str, Brep, f64); 4] {
    let doc = Document::default();
    let up = Frame::WORLD;
    let less = |a: Brep, o: Point3, (z, x): (Vec3, Vec3), r: f64| {
        let f = Frame::new(o, z, x).unwrap();
        let tool = cylinder(&f, mm(r), mm(18.0), &doc).unwrap().body;
        let cx = &mut PlainCx::new();
        boolean(&a, &tool, BooleanOp::Subtract, &mut cx.cx(&doc))
            .unwrap()
            .body
    };
    let across =
        |a: Brep, y: f64, z: f64, r: f64| less(a, Point3::new(-9.0, y, z), (Vec3::X, Vec3::Y), r);
    let can = cylinder(&up, mm(2.0), mm(8.0), &doc).unwrap().body;
    let taper = cone(&up, [mm(3.0), mm(2.0)], mm(8.0), &doc).unwrap().body;
    let ball = sphere(&up, mm(3.0), &doc).unwrap().body;
    let ring = torus(&up, mm(5.0), mm(1.5), &doc).unwrap().body;
    let down = (Vec3::Z, Vec3::X);
    [
        ("cylinder", across(can, 0.5, 4.0, 1.2), 83.979_351_422_539),
        ("cone", across(taper, 0.4, 4.0, 0.7), 151.655_679_376_589),
        ("ball", across(ball, 0.5, 0.6, 0.8), 101.683_424_963_721),
        (
            "ring",
            less(ring, Point3::new(5.2, 0.0, -9.0), down, 0.6),
            218.777_543_963_154,
        ),
    ]
}

/// Placed first and scaled after (row PF7850): the traced pcurves stay in the frame they were
/// made in while the body moves, and the scale still carries them. Turned and shifted, mirrored,
/// and moved between two scales: `s^3` times the volume, Full clean, on each kind of face.
#[test]
fn a_traced_body_placed_first_scales_with_its_pcurves() {
    let turn =
        Affine::rotation(Point3::new(0.3, -1.2, 0.7), Vec3::new(1.0, 2.0, -0.5), 0.9).unwrap();
    let shift = Affine::translation(Vec3::new(4.0, -3.5, 12.25));
    let mirror = Affine::reflection(Point3::new(0.5, 1.0, -2.0), Vec3::new(0.3, -1.0, 0.8));
    let mirror = mirror.unwrap();
    let by = |s: f64| Affine::uniform_scaling(Point3::new(1.5, -0.25, 2.0), s).unwrap();
    for (name, body, v) in bored() {
        for (what, maps, s) in [
            ("turned, shifted", vec![turn, shift, by(3.0)], 3.0),
            ("mirrored", vec![mirror, by(0.3)], 0.3),
            ("twice", vec![shift, by(3.0), turn, by(0.5)], 1.5),
        ] {
            let m = maps.iter().fold(body.clone(), |b, a| moved(&b, a));
            let (got, want) = (vol(&m), s * s * s * v);
            assert!(
                (got - want).abs() <= 1e-9 * want,
                "{name}, {what}: {got} vs {want}"
            );
            full_clean(&m, false, &format!("{name}, {what}"));
        }
    }
}
