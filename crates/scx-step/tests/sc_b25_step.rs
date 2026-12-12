// Written for solidcorex. Apache-2.0.
//! The STEP half of SolidCraft's
//! `curved_internal_void_and_disconnected_material_keep_analytic_volume` (PF3018 batch B25,
//! `crates/kernel-solidcore/src/body_lump_tests.rs`; the Boolean half is scx-make's
//! `sc_b25_lumps.rs`): a 40 cube hollowed by a ball of radius 10, with a ball of radius 4 joined
//! in the void and a ball of radius 2 cut from its middle, written to STEP and read back. It
//! reads clean, with two lumps between the bodies built (SolidCraft splits lumps into bodies;
//! scx's reader may keep them in one), the same volume `64000 - 4/3 pi (1000 - 64 + 8)`, and
//! material at x = 3 and x = 15 but none at 0 and 7.
#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;

use scx_bodyq::{PointClass, classify_point};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_make::{block, sphere};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_p21::parse;
use scx_step::write::{Body, WriteOptions, write_bodies};
use scx_step::{ReadOptions, import};

fn run<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn at(o: [f64; 3]) -> Frame {
    Frame::new(
        Point3::from(o),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn ball(r: f64) -> Brep {
    run(|cx| sphere(&at([0.0; 3]), Length::from_mm(r), cx))
        .unwrap()
        .body
}

fn op(a: &Brep, b: &Brep, o: BooleanOp) -> Brep {
    run(|cx| boolean(a, b, o, cx))
        .unwrap_or_else(|e| panic!("{o:?}: {e:?}"))
        .body
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// Whether `p` is in the material of one of `bodies`' lumps.
fn held(bodies: &[&Brep], p: [f64; 3]) -> usize {
    bodies
        .iter()
        .filter(|b| {
            match classify_point(b, Point3::from(p), &mut Budget::unlimited(), &Stop::new())
                .unwrap()
            {
                PointClass::In(r) => b.lumps().any(|l| l == r),
                other => panic!("{p:?}: {other:?}"),
            }
        })
        .count()
}

#[test]
fn curved_internal_void_and_disconnected_material_keep_analytic_volume_through_step() {
    let cube = run(|cx| block(&at([-20.0; 3]), [Length::from_mm(40.0); 3], cx))
        .unwrap()
        .body;
    let hollow = op(&cube, &ball(10.0), BooleanOp::Subtract);
    let joined = op(&ball(4.0), &hollow, BooleanOp::Union);
    let body = op(&joined, &ball(2.0), BooleanOp::Subtract);
    let want = 64_000.0 - 4.0 / 3.0 * PI * (1000.0 - 64.0 + 8.0);
    let text = run(|cx| {
        write_bodies(
            "part",
            &[Body::new("curved nested cavities", &body)],
            &WriteOptions::default(),
            cx,
        )
    })
    .unwrap()
    .text;
    let ex = parse(&text)
        .unwrap_or_else(|e| panic!("{}", e.one_line()))
        .exchange;
    let imp = run(|cx| import(&ex, &ReadOptions::default(), cx)).unwrap();
    assert!(imp.unbuilt.is_empty(), "{:?}", imp.unbuilt);
    for b in &imp.built {
        assert!(b.findings.list.is_empty(), "{:?}", b.findings.list);
    }
    let bodies: Vec<&Brep> = imp.built.iter().map(|b| &b.body).collect();
    assert_eq!(bodies.iter().map(|b| b.lumps().count()).sum::<usize>(), 2);
    let got: f64 = bodies.iter().map(|b| vol(b)).sum();
    assert!((got - want).abs() <= 1e-9 * want, "{got} vs {want}");
    for (x, n) in [(0.0, 0), (3.0, 1), (7.0, 0), (15.0, 1)] {
        assert_eq!(held(&bodies, [x, 0.0, 0.0]), n, "at x = {x}");
    }
}
