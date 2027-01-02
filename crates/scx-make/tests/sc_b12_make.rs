// Written for solidcorex. Apache-2.0.
//! SolidCraft makers from batch B12 of PF3018 (its shell/offset batch, ported to the crate of
//! the op they test): `kernel-solidcore/src/tests.rs` `extrude_on_other_planes_and_offsets`
//! and `loft_joined_onto_a_box_top_is_one_shell`. (Its
//! `compound_planar_extrusion_normalizes_overlap_and_retains_islands` is `prism.rs`'s.)

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;
use scx_num::fmath;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_make::loft::{Loft, LoftRules, Section, loft};
use scx_make::{Span, block, extrude};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment, Sense};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

fn up(z: f64) -> Frame {
    frame([0.0, 0.0, z], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0])
}

fn polygon(pts: &[Point2]) -> Vec<Segment> {
    let n = pts.len();
    (0..n)
        .map(|i| Segment::line(pts[i], pts[(i + 1) % n]))
        .collect()
}

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn solid_shells(b: &Brep) -> usize {
    b.regions()
        .filter(|g| g.is_solid())
        .map(|g| g.shells().count())
        .sum()
}

fn clean(b: &Brep, what: &str) {
    let r = scx_check::check(b, &mut PlainCx::new().cx(&Document::default()), Scope::Full).unwrap();
    assert!(r.is_clean() && r.class == Class::Solid, "{what}: {r:?}");
}

fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs()
}

/// `extrude_on_other_planes_and_offsets`: a 10 by 5 rectangle on the XZ plane (normal +y)
/// extruded from -2 to 3 is 250, spanning y in [-2, 3].
#[test]
fn extrude_on_other_planes_and_offsets() {
    let doc = Document::default();
    let xz = frame([0.0; 3], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]);
    let pts = [(0.0, 0.0), (10.0, 0.0), (10.0, 5.0), (0.0, 5.0)].map(|(x, y)| Point2::new(x, y));
    let region = Region::new(polygon(&pts), vec![], doc.resolution()).unwrap();
    let b = extrude(
        &region,
        &xz,
        Span::new(mm(-2.0), mm(3.0)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    assert!(rel(volume(&b), 250.0) < 1e-12, "{}", volume(&b));
    let (lo, hi) = b
        .vertices()
        .map(|v| v.point().y)
        .fold((f64::MAX, f64::MIN), |(lo, hi), y| (lo.min(y), hi.max(y)));
    assert!(
        (lo + 2.0).abs() < 1e-12 && (hi - 3.0).abs() < 1e-12,
        "{lo}..{hi}"
    );
    clean(&b, "XZ prism");
}

/// `loft_joined_onto_a_box_top_is_one_shell`: a loft from a circle of diameter 12 on a 40 by
/// 30 by 20 box's top to a hexagon of circumradius 4 at z = 35, joined to the box, is one
/// shell, the loft's bottom disc gone, of 24000 and the loft's volume, either order of the
/// operands. Overhanging the box edge (x = 20), a join that builds is one shell too.
#[test]
fn loft_joined_onto_a_box_top_is_one_shell() {
    let doc = Document::default();
    let corner = frame([-20.0, -15.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let bx = block(
        &corner,
        [mm(40.0), mm(30.0), mm(20.0)],
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let loft_at = |x: f64| {
        let hex: Vec<Point2> = (0..6)
            .map(|k| f64::from(k) * PI / 3.0)
            .map(|a| Point2::new(x + 4.0 * fmath::cos(a), 4.0 * fmath::sin(a)))
            .collect();
        let sections = [
            Section::new(
                up(20.0),
                vec![Segment::circle(Point2::new(x, 0.0), 6.0, Sense::Forward)],
            ),
            Section::new(up(35.0), polygon(&hex)),
        ];
        loft(
            &sections,
            &Loft::new(LoftRules::as_saved()),
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body
    };
    let union = |a: &Brep, b: &Brep| {
        boolean(a, b, BooleanOp::Union, &mut PlainCx::new().cx(&doc)).map(|d| d.body)
    };
    let l = loft_at(0.0);
    let vl = volume(&l);
    for (a, b) in [(&bx, &l), (&l, &bx)] {
        let u = union(a, b).unwrap_or_else(|e| panic!("{e:?}"));
        assert_eq!(solid_shells(&u), 1);
        assert_eq!(
            u.faces().len(),
            bx.faces().len() + l.faces().len() - 1,
            "the loft's bottom disc goes"
        );
        clean(&u, "loft on a box");
        assert!(
            rel(volume(&u), 24000.0 + vl) < 1e-9,
            "{} vs {}",
            volume(&u),
            24000.0 + vl
        );
    }
    if let Ok(r) = union(&bx, &loft_at(17.0)) {
        assert_eq!(solid_shells(&r), 1, "touching shells");
    }
}
