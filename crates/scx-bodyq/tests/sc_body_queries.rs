// Written for solidcorex. Apache-2.0.
//! SolidCraft's body-query tests in `crates/kernel-solidcore/src/body_lump_tests.rs` (PF3018
//! batch B8), restated on the scx queries they wrap: principal curvatures signed by the
//! outward normal and where a rim cuts an outline, each against its closed form.

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use core::f64::consts::{PI, TAU};

use scx_bodyq::{outline_cuts, principal_curvatures};
use scx_brep::{Brep, Document, FaceId};
use scx_curve::{Circle, Curve};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{Hole, cut_sphere, cylinder, plate, sphere, torus};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(Point3::from(o), Vec3::from(z), Vec3::from(x)).unwrap()
}

/// `[k1, k2]` of face `f` at `p`, `k1 >= k2`.
fn k(body: &Brep, f: FaceId, p: [f64; 3]) -> [f64; 2] {
    let got = principal_curvatures(
        body,
        f,
        Point3::from(p),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    [got.k1, got.k2]
}

fn near(got: [f64; 2], want: [f64; 2]) {
    assert!(
        (got[0] - want[0]).abs() < 1e-12 && (got[1] - want[1]).abs() < 1e-12,
        "{got:?} vs {want:?}"
    );
}

/// SolidCraft's `face_principal_curvatures_are_signed_by_the_outward_normal`: positive round
/// the material. A cylinder of radius 5 reads `[1/5, 0]` on its side and `0` on its caps; a
/// bore of radius 5 through a block reads `[0, -1/5]`; a torus R20 r5 reads `[1/5, 1/25]` on
/// its outer side and the saddle `[1/5, -1/15]` on its inner side. (SolidCraft reads every
/// face at the point and keeps those it lies on; scx names the face, so the "off every face"
/// part is SolidCraft's own.)
#[test]
fn face_principal_curvatures_are_signed_by_the_outward_normal() {
    let doc = Document::default();
    let rod = cylinder(
        &frame([0.0, 0.0, -20.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        mm(5.0),
        mm(40.0),
        &doc,
    )
    .unwrap();
    near(k(&rod.body, rod.faces.wall, [5.0, 0.0, 0.0]), [0.2, 0.0]);
    near(k(&rod.body, rod.faces.top, [1.0, 1.0, 20.0]), [0.0, 0.0]);
    // A block 20 across with the bore of radius 5 through its middle.
    let bored = plate(
        &frame([-10.0, -10.0, -10.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        [20.0, 20.0],
        mm(20.0),
        &[Hole {
            centre: [10.0, 10.0],
            radius: 5.0,
        }],
        &doc,
    )
    .unwrap();
    near(
        k(&bored.body, bored.faces.walls[1][0], [0.0, 5.0, 0.0]),
        [0.0, -0.2],
    );
    let ring = torus(&Frame::WORLD, mm(20.0), mm(5.0), &doc).unwrap();
    near(
        k(&ring.body, ring.faces.face, [25.0, 0.0, 0.0]),
        [0.2, 1.0 / 25.0],
    );
    near(
        k(&ring.body, ring.faces.face, [-15.0, 0.0, 0.0]),
        [0.2, -1.0 / 15.0],
    );
}

fn cuts(body: &Brep, faces: &[FaceId], contour: &Curve, normal: Vec3) -> Vec<f64> {
    let mut got = outline_cuts(
        body,
        faces,
        contour,
        &Extent1d::new(0.0, TAU).unwrap(),
        Point3::new(0.0, 0.0, 0.0),
        normal,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    got.sort_by(f64::total_cmp);
    got
}

/// SolidCraft's `outline_cuts_answer_through_solidcore`: a ball of radius 5 less everything
/// above z = 3, its sphere face ending at the circle of radius 4 there. The contour seen along
/// (0.8, -0.6, 0), the circle of radius 5 in the plane of x = (0.6, 0.8, 0) and z, meets that
/// rim where `5 sin t = 3`: at `asin 0.6` and `pi` less it, away from the rim's vertex. A whole
/// ball's face has no rim. (SolidCraft's mesh-body refusal is its own.)
#[test]
fn outline_cuts_answer_through_solidcore() {
    let doc = Document::default();
    // cut_sphere cuts beyond its frame's y = offset: y along world z.
    let made = cut_sphere(
        &frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]),
        mm(5.0),
        mm(3.0),
        &doc,
    )
    .unwrap();
    let plane = frame([0.0; 3], [0.8, -0.6, 0.0], [0.6, 0.8, 0.0]);
    let contour = Curve::Circle(Circle::new(plane, mm(5.0), Sense::Forward).unwrap());
    let normal = Vec3::new(0.8, -0.6, 0.0);
    let got = cuts(&made.body, &[made.faces.sphere], &contour, normal);
    let low = fmath::asin(0.6);
    assert!(
        got.len() == 2 && (got[0] - low).abs() < 1e-9 && (got[1] - (PI - low)).abs() < 1e-9,
        "{got:?}"
    );
    let ball = sphere(&Frame::WORLD, mm(5.0), &doc).unwrap();
    assert_eq!(
        cuts(&ball.body, &[ball.faces.face], &contour, normal),
        Vec::<f64>::new()
    );
}
