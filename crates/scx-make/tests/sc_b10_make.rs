// Written for solidcorex. Apache-2.0.
//! SolidCraft's tests of PF3018 batch B10 that make bodies: `torus_cut_through_its_middle_plane`
//! (`crates/kernel-solidcore/src/tests.rs`), revolved bodies cut where a box's face meets them,
//! and the extrusion half of `free_form_cut_outs_stay_exact_whole_or_cut` (`src/prism.rs`),
//! restated over scx's revolve, extrude and boolean and held to closed-form volumes and the
//! full check.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use core::f64::consts::{FRAC_1_SQRT_2, PI};

use scx_boolean::{BooleanOp, boolean};
use scx_brep::Brep;
use scx_brep::Document;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_check::{Class, Scope};
use scx_make::{Span, Turn, block, extrude, revolve};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, RegionOp, Segment, Sense};

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn box_solid(lo: [f64; 3], hi: [f64; 3]) -> Brep {
    let f = Frame::new(
        Point3::new(lo[0], lo[1], lo[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let size = [hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]].map(Length::from_mm);
    with_cx(|cx| block(&f, size, cx).unwrap().body)
}

/// The region `outer` in the world's xz plane (its x along x, its y along z) revolved a whole
/// turn about the z axis.
fn revolved(outer: Vec<Segment>) -> Brep {
    let f = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    with_cx(|cx| {
        let region = Region::new(outer, Vec::new(), cx.doc.resolution()).unwrap();
        revolve(&region, &f, Turn::Full, cx).unwrap().body
    })
}

fn op(a: &Brep, b: &Brep, o: BooleanOp) -> Brep {
    with_cx(|cx| boolean(a, b, o, cx)).unwrap().body
}

fn vol(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn sound(what: &str, b: &Brep) {
    let r = with_cx(|cx| scx_check::check(b, cx, Scope::Full)).unwrap();
    assert!(r.is_clean() && r.class == Class::Solid, "{what}: {r:?}");
}

/// SolidCraft's `torus_cut_through_its_middle_plane`: a torus (tube 4 about a circle of 22)
/// whose tube centre lies in a box's top face, revolved from a circle seamed in that plane:
/// the box's top cuts it where the tube is upright and the cut takes half of it
/// (`pi^2 22 16`). Then a revolved tube (radii 5 to 10, 30 tall) cut across by a box's top
/// at 10: both walls cross the top face, nested loops on it; what is left is `pi 75 10`.
#[test]
fn torus_cut_through_its_middle_plane() {
    let bx = box_solid([-30.0, -30.0, -10.0], [30.0, 30.0, 0.0]);
    let torus = revolved(vec![Segment::circle(
        Point2::new(22.0, 0.0),
        4.0,
        Sense::Forward,
    )]);
    let c = op(&bx, &torus, BooleanOp::Subtract);
    let want = 36000.0 - PI * PI * 22.0 * 16.0;
    assert!(
        (vol(&c) - want).abs() < 1e-8 * want,
        "{} vs {want}",
        vol(&c)
    );
    sound("box less the torus", &c);
    let tube = revolved(
        [[5.0, 0.0], [10.0, 0.0], [10.0, 30.0], [5.0, 30.0]]
            .iter()
            .zip([[10.0, 0.0], [10.0, 30.0], [5.0, 30.0], [5.0, 0.0]])
            .map(|(a, b)| Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1])))
            .collect(),
    );
    let bx = box_solid([-40.0, -40.0, -40.0], [40.0, 40.0, 10.0]);
    let i = op(&tube, &bx, BooleanOp::Intersect);
    let want = PI * 75.0 * 10.0;
    assert!(
        (vol(&i) - want).abs() < 1e-8 * want,
        "{} vs {want}",
        vol(&i)
    );
    sound("tube cut across", &i);
}

/// The extrusion half of SolidCraft's `free_form_cut_outs_stay_exact_whole_or_cut`: a plate
/// 100 x 60 less an ellipse (semi-axes 15 and 8, drawn as four conics of weight `1/sqrt 2`)
/// extrudes 2 with the exact elliptic wall: the plate's four sides, two caps, every other face
/// on the elliptic cylinder; `(6000 - pi 15 8) 2`; sound.
#[test]
fn a_free_form_cut_out_extrudes_with_its_exact_wall() {
    let p = Point2::new;
    let plate = [p(0.0, 0.0), p(100.0, 0.0), p(100.0, 60.0), p(0.0, 60.0)];
    let c = p(40.0, 30.0);
    let k = [p(55.0, 30.0), p(40.0, 38.0), p(25.0, 30.0), p(40.0, 22.0)];
    let body = with_cx(|cx| {
        let res = cx.doc.resolution();
        let plate = Region::new(
            (0..4)
                .map(|i| Segment::line(plate[i], plate[(i + 1) % 4]))
                .collect(),
            vec![],
            res,
        )
        .unwrap();
        let hole = (0..4)
            .map(|i| {
                let (s, e) = (k[i], k[(i + 1) % 4]);
                Segment::conic(s, p(s.x + e.x - c.x, s.y + e.y - c.y), e, FRAC_1_SQRT_2).unwrap()
            })
            .collect();
        let hole = Region::new(hole, vec![], res).unwrap();
        let cut = scx_planar::boolean(
            &[&plate],
            &[&hole],
            RegionOp::Subtract,
            res,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        assert_eq!(cut.len(), 1);
        let span = Span::new(Length::ZERO, Length::from_mm(2.0));
        extrude(&cut[0].region, &Frame::WORLD, span, cx)
            .unwrap()
            .body
    });
    let exact = 6000.0 - PI * 15.0 * 8.0;
    assert!(
        (vol(&body) - 2.0 * exact).abs() < 1e-9 * exact,
        "{}",
        vol(&body)
    );
    sound("plate less the ellipse", &body);
    let planes = body
        .faces()
        .filter(|f| matches!(f.surface(), scx_surface::Surface::Plane(_)))
        .count();
    assert_eq!(planes, 4 + 2);
    assert!(body.faces().count() > planes);
}
