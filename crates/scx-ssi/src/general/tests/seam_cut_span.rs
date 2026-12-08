// Written for solidcorex. Apache-2.0.
//! PF2247: a run cut at a seam a hair short of the trace's next vertex. The pin test
//! `a_ball_with_its_poles_on_a_rolls_face_and_its_seam_turned_slightly_off_is_cut` (frame 14)
//! cuts a half roll with an r 6 ball centred on its outside, its seam turned 1e-8 rad: the
//! section runs into each pole along the ball's seam meridian and crosses the seam about
//! 4e-3 from the south pole, 2.4e-7 before a vertex of the trace. Written as it fell, the
//! branch's first span was 2.4e-7 long, every control point within test 15's zone of the
//! first (an inner pole, which the body check fails); the writer drops that vertex and adds
//! the gap to the cut's bound. The pair is the case's own, bit for bit.

use scx_curve::INNER_POLE_ZONE;
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Cylinder, Sphere, Surface};

use super::super::{CurveBound, intersect_sampled};
use super::mm;

#[test]
fn a_seam_cut_beside_a_vertex_writes_no_span_inside_the_inner_pole_zone() {
    let roll = Surface::Cylinder(
        Cylinder::new(
            Frame::from_axes(
                Point3::new(0.0, 7.105_427_357_601_002e-15, 40.000_000_000_000_01),
                Vec3::new(
                    -1.0,
                    7.832_787_669_450_354e-17,
                    -1.421_085_471_520_200_4e-16,
                ),
                Vec3::new(-1.421_085_471_520_200_2e-16, 3.552_713_678_800_5e-16, 1.0),
            )
            .unwrap(),
            mm(50.000_000_000_000_01),
            Sense::Reversed,
        )
        .unwrap(),
    );
    let roll_e = Extent2d::from_bounds(
        -157.079_632_679_489_98,
        -7.105_427_357_601_003e-15,
        1.136_868_377_216_160_5e-13,
        40.000_000_000_000_02,
    )
    .unwrap();
    let ball = Surface::Sphere(
        Sphere::new(
            Frame::from_axes(
                Point3::new(0.0, 50.0, 20.0),
                Vec3::new(1.0, 1e-8, 0.0),
                Vec3::new(0.0, -0.0, 1.0),
            )
            .unwrap(),
            mm(6.0),
            Sense::Forward,
        )
        .unwrap(),
    );
    let ball_e = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    let mut budget = Budget::unlimited();
    let (t, _) = intersect_sampled(
        &roll,
        &roll_e,
        &ball,
        &ball_e,
        [Accuracy::ZERO; 2],
        Resolution::new(mm(1e-5)).unwrap(),
        mm(5e-6),
        &mut budget,
        &Stop::new(),
    )
    .unwrap();
    assert!(!t.branches.is_empty());
    for (i, b) in t.branches.iter().enumerate() {
        let p = b.curve.points();
        let d = b.curve.degree();
        for (s, w) in p.windows(d + 1).enumerate() {
            let [x, y, z] = w[0];
            let near = w.iter().all(|&[a, b, c]| {
                let (dx, dy, dz) = (a - x, b - y, c - z);
                (dx * dx + dy * dy + dz * dz).sqrt() <= INNER_POLE_ZONE
            });
            assert!(!near, "branch {i}: span {s} at {:?} is an inner pole", w[0]);
        }
        // The bound still meets the caller's.
        assert!(
            matches!(b.certificate.curve, CurveBound::ToIntersection(l) if l.mm() <= 5e-6),
            "branch {i}: {:?}",
            b.certificate.curve
        );
    }
}
