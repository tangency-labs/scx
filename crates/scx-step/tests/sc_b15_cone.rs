// Written for solidcorex. Apache-2.0.
//! SolidCraft's `crates/kernel-solidcore/src/seam_faces_tests.rs` (3ca17ff6e4, PF3018 batch
//! B15) `a_block_pressed_into_a_read_cones_side_matches_the_built_cone`: a cone's side read
//! back from STEP is one face along its seam as well, so a block cut into it is the block cut
//! into the built cone, and both are the closed form.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::Stop;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_p21::parse;
use scx_planar::{Region, Segment};
use scx_step::write::{Body, WriteOptions, write_bodies};
use scx_step::{ReadOptions, import};

fn doc() -> Document {
    Document::default()
}

fn run<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn volume(b: &Brep) -> f64 {
    run(|cx| {
        let spec = MassSpec::new(RelAccuracy::new(1e-10).unwrap()).with_about(Point3::ORIGIN);
        mass(b, &spec, cx.scratch, &mut cx.budget(), cx.stop)
            .unwrap()
            .volume
    })
}

fn clean(b: &Brep) {
    let r = run(|cx| scx_check::check(b, cx, scx_check::Scope::Full)).unwrap();
    assert!(r.list.is_empty() && r.undecided.is_empty(), "{r:?}");
}

/// `int_{-a}^{a} sqrt(r^2 - x^2) dx`.
fn chord_area(r: f64, a: f64) -> f64 {
    a * (r * r - a * a).sqrt() + r * r * fmath::asin(a / r)
}

/// The cone of radius 8 at z = 0 to 5 at z = 20 about the z axis (SolidCraft's outline
/// (0, 0), (8, 0), (5, 20), (0, 20) in the yz plane, revolved a whole turn), and the block
/// x -2..2, y 4..12, z 6..12 pressed into its side. In the block the cone's radius is
/// `r(z) = 8 - 0.15 z`, from 7.1 to 6.2, and every point of the block's x range is inside it
/// beyond y = 4 (`r^2 - 4 >= 34.44 > 16`) and none past y = 12, so the common part is
/// `int_6^12 (int_{-2}^{2} sqrt(r^2 - x^2) dx - 16) dz`: the inner integral in closed form, the
/// outer by Simpson on 2000 steps (smooth, far below the tolerance).
#[test]
fn a_block_pressed_into_a_read_cones_side_matches_the_built_cone() {
    let outline = Region::new(
        [[0.0, 0.0], [8.0, 0.0], [5.0, 20.0], [0.0, 20.0]]
            .windows(2)
            .map(|w| Segment::line(Point2::new(w[0][0], w[0][1]), Point2::new(w[1][0], w[1][1])))
            .chain(core::iter::once(Segment::line(
                Point2::new(0.0, 20.0),
                Point2::new(0.0, 0.0),
            )))
            .collect(),
        Vec::new(),
        doc().resolution(),
    )
    .unwrap();
    // the plane with x along world y and y along world z: the axis (its y) is world z
    let yz = Frame::new(Point3::ORIGIN, Vec3::X, Vec3::Y).unwrap();
    let cone = scx_make::revolve(
        &outline,
        &yz,
        scx_make::Turn::Full,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    clean(&cone);
    let want_cone = core::f64::consts::PI * 20.0 / 3.0 * (64.0 + 25.0 + 40.0);
    let got = volume(&cone);
    assert!(
        (got - want_cone).abs() <= 1e-9 * want_cone,
        "cone {got} vs {want_cone}"
    );
    let written = run(|cx| {
        write_bodies(
            "part",
            &[Body::new("cone", &cone)],
            &WriteOptions::default(),
            cx,
        )
    })
    .unwrap();
    let ex = parse(&written.text).unwrap().exchange;
    let imp = run(|cx| import(&ex, &ReadOptions::default(), cx)).unwrap();
    assert!(imp.unbuilt.is_empty(), "{:?}", imp.unbuilt);
    assert_eq!(imp.built.len(), 1);
    let read = imp.built[0].body.clone();
    let block = scx_make::block(
        &Frame::new(Point3::new(-2.0, 4.0, 6.0), Vec3::Z, Vec3::X).unwrap(),
        [4.0, 8.0, 6.0].map(Length::from_mm),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let steps = 2000;
    let h = 6.0 / f64::from(steps);
    let f = |z: f64| chord_area(8.0 - 0.15 * z, 2.0) - 16.0;
    let mut want = f(6.0) + f(12.0);
    for i in 1..steps {
        let z = 6.0 + f64::from(i) * h;
        want += if i % 2 == 1 { 4.0 } else { 2.0 } * f(z);
    }
    want *= h / 3.0;
    for (what, body) in [("built", &cone), ("read", &read)] {
        let cut = boolean(
            body,
            &block,
            BooleanOp::Intersect,
            &mut PlainCx::new().cx(&doc()),
        )
        .unwrap()
        .body;
        clean(&cut);
        let got = volume(&cut);
        assert!((got - want).abs() <= 1e-8 * want, "{what}: {got} vs {want}");
    }
}
