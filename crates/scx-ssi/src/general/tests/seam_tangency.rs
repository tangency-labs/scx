// Written for solidcorex. Apache-2.0.
//! A tube round's cylinder against a flared loft's offset wall that touches it on its seam
//! (row PF2510, `offset_tube_flare` shelled 2 on offset-fit-cert-2 slice 2's knots). The
//! wall is the flare's round offset by 2 over its face's box grown by the extension, its
//! base continued by its end pieces (`pf2510_flare_two.txt`, the format of
//! `pf2415_wall.txt`). At `(98, -80, 92)` the base's round meets the side `x = 100`
//! tangentially, its normal there `(1, 0, 0)`, so the offset point lies on the cylinder
//! (radius 6 about `x = 92, z = 92`) where the cylinder's normal is the same: a common
//! tangency, on the cylinder's seam (its angle 0 points along `+x`). The relative form is
//! indefinite there: two branches cross. The field path cannot resolve the square about it
//! and the touch end classifies it before the march (row PF1102); Newton found the tangency
//! a rounding below the seam (`u = -6e-14`), outside the cylinder's extent, and the pair was
//! refused `Unresolved`.

use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::{Cylinder, Surface};

use super::super::{End, Ends, NodeKind, Traced, intersect};
use super::node_join::wall;
use crate::SsiError;
use crate::analytic::Contact;

const WALL: &str = include_str!("pf2510_flare_two.txt");

fn frame() -> Frame {
    Frame::from_axes(
        Point3::new(92.0, 0.0, 92.0),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, -1.0, 0.0),
    )
    .unwrap_or_else(|e| panic!("frame: {e:?}"))
}

/// The pair as the shell's replace asks it: the cylinder over its face's box, the wall over
/// its face's grown by the extension.
fn pair() -> Result<Traced, SsiError> {
    let cyl = Cylinder::new(frame(), Length::from_mm(6.0), Sense::Forward)
        .unwrap_or_else(|e| panic!("cylinder: {e:?}"));
    let a = Surface::Cylinder(cyl);
    let b = wall(WALL);
    let ae = Extent2d::from_bounds(
        0.0,
        -2_777.628_128_524_449_5,
        37.699_111_843_077_52,
        2_927.628_128_524_45,
    )
    .unwrap_or_else(|| panic!("cylinder extent"));
    let be = Extent2d::from_bounds(
        2.752_512_626_584_708_4,
        -0.037_139_067_635_410_37,
        4.247_487_373_415_291,
        1.037_139_067_635_410_4,
    )
    .unwrap_or_else(|| panic!("wall extent"));
    let res = Resolution::DEFAULT;
    let within = Length::from_mm(res.approx().mm() * 0.25);
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    intersect(
        &a,
        &ae,
        &b,
        &be,
        [Accuracy::ZERO; 2],
        res,
        within,
        &mut budget,
        &stop,
    )
}

fn dist(p: [f64; 3], q: [f64; 3]) -> f64 {
    let [a, b, c] = [p[0] - q[0], p[1] - q[1], p[2] - q[2]];
    (a * a + b * b + c * c).sqrt()
}

/// Row PF2510: four crossings, each from the rim to the one crossing node at the common
/// tangency's closed form `(98, -80, 92)`, each within 1e-5 of the cylinder and of the wall
/// along its length. Main refused `Unresolved` at the node.
#[test]
fn a_crossing_node_on_a_cylinder_s_seam_is_kept_in_its_extent() {
    let t = pair().unwrap_or_else(|e| panic!("refused: {e:?}"));
    assert!(t.touches.is_empty());
    let [n] = t.nodes.as_slice() else {
        panic!("one node: {:?}", t.nodes)
    };
    assert_eq!(n.kind, NodeKind::Crossing);
    let truth = [98.0, -80.0, 92.0];
    let node = [n.point.x, n.point.y, n.point.z];
    assert!(dist(node, truth) <= 1e-5, "node {node:?}");
    assert_eq!(t.branches.len(), 4);
    let b = wall(WALL);
    let frame = frame();
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    for br in &t.branches {
        assert_eq!(br.contact(), Contact::Transversal);
        let Ends::Open { start, end } = br.ends else {
            panic!("a closed branch")
        };
        let d = br.curve.domain();
        let at = |s: f64, side| br.curve.point(s, side).unwrap_or_else(|e| panic!("{e:?}"));
        let tip = match (start, end) {
            (End::Node(0), End::Rim(_)) => at(d.min(), Approach::Above),
            (End::Rim(_), End::Node(0)) => at(d.max(), Approach::Below),
            ends => panic!("ends {ends:?}"),
        };
        assert!(dist(tip, truth) <= 1e-5, "{tip:?} off the node");
        for i in 0..=40 {
            let s = d.min() + (d.max() - d.min()) * f64::from(i) / 40.0;
            let p = at(s, Approach::Above);
            let q = Point3::new(p[0], p[1], p[2]);
            let l = frame.to_local(q);
            let off = (scx_num::fmath::hypot(l.x, l.y) - 6.0).abs();
            assert!(off <= 1e-5, "{p:?} {off} off the cylinder");
            let foot = b
                .invert(q, None, None, &mut budget, &stop)
                .unwrap_or_else(|e| panic!("{e:?}"))
                .into_foot();
            assert!(
                foot.distance <= 1e-5,
                "{p:?} {} off the wall",
                foot.distance
            );
        }
    }
}
