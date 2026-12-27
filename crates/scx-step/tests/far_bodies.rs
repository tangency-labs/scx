// Written for solidcorex. Apache-2.0.
//! The figures of a part whose bodies stand far apart, or far from the origin (row PF10174).
//! Each body is measured about its own middle and only its moments are carried to the part's:
//! measured about the part's, 10 mm cubes 300 m apart have their volumes known to 1.2e-6, past
//! the 1e-6 the writer asks, and the part lost its figures.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_p21::parse;
use scx_step::validation;
use scx_step::write::{Body, WriteOptions, write_bodies};
use scx_testkit::bodies::made;

/// The side of a cube.
const SIDE: f64 = 10.0;

/// The first corners of three cubes, `apart` from each other in a skew plane.
fn corners(start: Point3, apart: f64) -> [Point3; 3] {
    let across = Vec3::new(2.0, 1.0, 2.0) / 3.0;
    let up = Vec3::new(-2.0, 2.0, 1.0) / 3.0;
    [
        start,
        start + across * apart,
        start + across * (0.5 * apart) + up * (0.75_f64.sqrt() * apart),
    ]
}

/// The area of a cube as it is stored, from its corners. They are rounded to their places' last
/// digits, so 1e6 mm out it is 1e-9 mm2 off `6 SIDE^2`, and that is not the measure's error.
/// Taken from differences of near corners, it is good to a few 1e-13.
fn stored_area(cube: &Brep) -> f64 {
    let face = |f: scx_brep::Face<'_>| {
        let corners: Vec<Point3> = f.uses().map(|u| u.start().point()).collect();
        let [a, b, c, d] = corners[..] else {
            panic!("a cube's face has four corners")
        };
        // Half the diagonals' product: a quadrilateral's area.
        (c - a).cross(d - b).length() / 2.0
    };
    cube.faces().map(face).sum()
}

#[test]
fn far_cubes_keep_their_figures_and_what_they_state_holds() {
    let doc = Document::default();
    let near = Point3::new(12.345, -7.1, 3.3);
    let far = Point3::new(1e6, -6.5e5, 8.6e5);
    let turned = (
        Vec3::new(0.3947, -0.0714, 0.9160),
        Vec3::new(0.9, 0.2, -0.38),
    );
    let along = (Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0));
    for (z, x) in [along, turned] {
        for (start, apart) in [(near, 1e4), (near, 3e5), (near, 1e6), (far, 40.0)] {
            let frames = corners(start, apart).map(|o| Frame::new(o, z, x).unwrap());
            let cubes = frames.map(|f| -> Brep {
                made::block(&f, [Length::from_mm(SIDE); 3], &doc)
                    .unwrap()
                    .body
            });
            for n in [1, 2, 3] {
                let what = format!("{n} cubes {apart} mm apart from {start:?}, z {z:?}");
                let bodies: Vec<_> = cubes[..n].iter().map(|b| Body::new("cube", b)).collect();
                let options = WriteOptions::default();
                let w = write_bodies("p", &bodies, &options, &mut PlainCx::new().cx(&doc)).unwrap();
                assert!(w.omitted.is_empty(), "{what}: {:?}", w.omitted);
                let v = w.validation[0];
                // said apart from the gaps and from a retry
                assert!(v.rounding_estimated && v.gaps_proved, "{what}");
                assert_eq!(v.owed, None, "{what}");
                let count = f64::from(u8::try_from(n).unwrap());
                let volume = count * SIDE * SIDE * SIDE;
                let off = (v.volume.unwrap() - volume).abs();
                assert!(
                    off <= v.volume_error,
                    "{what}: off {off:e} of {:e}",
                    v.volume_error
                );
                let area: f64 = cubes[..n].iter().map(stored_area).sum();
                let off = (v.area - area).abs();
                assert!(
                    off <= v.area_error,
                    "{what}: area off {off:e} of {:e}",
                    v.area_error
                );
                // The middle of equal cubes, summed from the first corner on.
                let half = SIDE / 2.0;
                let mut middle = Vec3::new(0.0, 0.0, 0.0);
                for f in &frames[..n] {
                    middle += (f.origin() - start) / count;
                }
                let f = &frames[0];
                let middle = start + middle + (*f.x() + *f.y() + *f.z()) * half;
                let c = v.centroid.unwrap();
                let off = (Point3::new(c[0], c[1], c[2]) - middle).length();
                let rounding = 4.0 * f64::EPSILON * (middle - Point3::ORIGIN).length();
                assert!(
                    off <= v.centroid_error + rounding,
                    "{what}: centre off {off:e}, stated {:e}",
                    v.centroid_error
                );
                let file = parse(&w.into_parts().0.text).unwrap();
                assert_eq!(validation::read(&file.exchange).len(), 3, "{what}");
            }
        }
    }
}
