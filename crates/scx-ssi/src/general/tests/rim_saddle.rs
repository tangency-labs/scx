// Written for solidcorex. Apache-2.0.
//! A cylinder against a rational fillet that is tangent to it at one point on the fillet's
//! `v = 5` side, a weak saddle of their gap there, two crossing branches through it (row
//! PF2513, from 26766's outer round and fillet, tangent at their shared corner). The fillet is
//! read from `pf2513_fillet.txt` (the form [`super::node_join::wall`] reads, a rational net),
//! the boxes and accuracies are the check's ask between the two faces.
//!
//! Truth: the cylinder has radius 25 about the line through `(150, 9.549150281252631, 25)`
//! along `-x`, and the corner lies on it at `y = 9.549150281252631 + 10 sqrt 5`,
//! `z = 25 + 5 sqrt 5` (the model's corner vertex, its `x` to the vertex's recorded
//! `90.95148675`), where the fillet's normal is radial.

use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::{Cylinder, Surface};

use super::super::touch_end::{Contact, touch_end};
use super::super::{NodeKind, Traced, intersect};
use super::node_join::wall;
use crate::SsiError;

/// The cylinder's axis point (its `y` and `z`) and radius.
const AXIS: [f64; 2] = [9.549_150_281_252_631, 24.999_999_999_999_996];
const RADIUS: f64 = 25.000_000_000_000_004;

/// The corner, from the closed form (module docs).
fn corner() -> Point3 {
    let r5 = 5.0_f64.sqrt();
    Point3::new(90.951_486_75, AXIS[0] + 10.0 * r5, AXIS[1] + 5.0 * r5)
}

fn surfaces() -> (Surface, Surface, Extent2d, Extent2d) {
    let frame = Frame::from_axes(
        Point3::new(150.0, AXIS[0], AXIS[1]),
        Vec3::new(0.0, -0.0, 1.0),
        Vec3::new(-1.0, 0.000_000_000_000_000_071_054_273_576_010_02, 0.0),
    )
    .unwrap_or_else(|e| panic!("frame: {e:?}"));
    let cyl = Cylinder::new(frame, Length::from_mm(RADIUS), Sense::Forward)
        .unwrap_or_else(|e| panic!("cylinder: {e:?}"));
    let ae = Extent2d::from_bounds(
        -0.176_280_039_467_903_94,
        50.456_975_510_231_6,
        28.445_294_484_604_69,
        249.543_024_489_768_58,
    );
    let be = Extent2d::from_bounds(
        28.567_167_399_266_246,
        1.082_079_724_388_920_8e-10,
        83.471_202_098_261_03,
        4.999_999_999_891_795,
    );
    let (Some(ae), Some(be)) = (ae, be) else {
        panic!("the boxes")
    };
    (
        Surface::Cylinder(cyl),
        wall(include_str!("pf2513_fillet.txt")),
        ae,
        be,
    )
}

/// The ask as the check makes it: both faces' recorded accuracy, the default resolution and
/// the check's aim.
fn ask() -> Result<Traced, SsiError> {
    let (a, b, ae, be) = surfaces();
    let acc = Accuracy::new(Length::from_mm(6.533_171_356_929_759e-5))
        .unwrap_or_else(|| panic!("accuracy"));
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    intersect(
        &a,
        &ae,
        &b,
        &be,
        [acc; 2],
        Resolution::DEFAULT,
        Length::from_mm(4.083_232_127_832_757e-6),
        &mut budget,
        &stop,
    )
}

/// Distance from the cylinder.
fn off_cylinder(p: Point3) -> f64 {
    let (y, z) = (p.y - AXIS[0], p.z - AXIS[1]);
    ((y * y + z * z).sqrt() - RADIUS).abs()
}

/// The common tangency on the fillet's rim is proved where Newton lands it a rounding past
/// the face's box side (`v = 5` against the box's `4.999999999891795`): it is read on the
/// side, a crossing (main found none there and refused the ask `Unresolved`).
#[test]
fn a_tangency_a_rounding_past_the_box_side_is_proved_on_it() {
    let (a, b, ae, be) = surfaces();
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let found = touch_end(
        [&a, &b],
        [&ae, &be],
        corner(),
        2e-4,
        1e-5,
        &mut budget,
        &stop,
    )
    .unwrap_or_else(|e| panic!("touch_end: {e:?}"));
    let Some((t, kind)) = found else {
        panic!("no tangency proved")
    };
    assert_eq!(kind, Contact::Crossing);
    let [ua, ub] = t.uv;
    assert!(
        ae.contains_point(ua, 0.0) && be.contains_point(ub, 0.0),
        "{:?}",
        t.uv
    );
    assert!(
        (ub.y - be.max().y).abs() <= 1e-9,
        "on the side, not {}",
        ub.y
    );
    assert!(t.point.distance(corner()) <= 1e-6, "{:?}", t.point);
    // The reach: the asked size plus the tangency's distance from where it was asked.
    assert!(t.err <= 2e-4 + 1e-6, "{}", t.err);
}

/// Row PF2513: the field's node squares about the rim saddle span eight squares (the
/// rounding leaves them signless), wider than the tolerance; the node is proved a crossing
/// tangency there and placed at it, and the ask traces. The node is the corner, on the
/// cylinder and with the fillet's normal radial; the branches through it lie on both
/// surfaces within their certificates.
#[test]
fn a_weak_saddle_on_the_rim_is_traced_through_its_node() {
    let t = ask().unwrap_or_else(|e| panic!("refused: {e:?}"));
    assert!(t.touches.is_empty());
    let crossings: Vec<_> = t
        .nodes
        .iter()
        .filter(|n| n.kind == NodeKind::Crossing)
        .collect();
    let [n] = crossings.as_slice() else {
        panic!("one crossing node: {:?}", t.nodes)
    };
    assert!(n.point.distance(corner()) <= 1e-6, "{:?}", n.point);
    assert!(off_cylinder(n.point) <= 1e-9, "{}", off_cylinder(n.point));
    let (_, b, _, _) = surfaces();
    let normal = b
        .normal(n.uv[1], [Approach::Below, Approach::Below])
        .unwrap_or_else(|| panic!("normal"));
    let radial = Vec3::new(0.0, n.point.y - AXIS[0], n.point.z - AXIS[1]);
    let sine = normal.as_vec().cross(radial).length() / radial.length();
    assert!(sine <= 1e-7, "normal {normal:?} not radial ({sine})");
    // Both crossings leave the node: one to the fillet's far side, one to the cylinder's.
    let far = |q: Point3| q.distance(n.point) > 0.1;
    let mut long = 0;
    for br in &t.branches {
        let d = br.curve.domain();
        let ends = [
            br.curve.point(d.min(), Approach::Above),
            br.curve.point(d.max(), Approach::Below),
        ]
        .map(|p| Point3::from(p.unwrap_or_else(|e| panic!("end: {e:?}"))));
        let at_node = ends.iter().any(|&q| q.distance(n.point) <= 1e-9);
        assert!(at_node, "every branch ends at the node: {ends:?}");
        if ends.iter().any(|&q| far(q)) {
            long += 1;
        }
        // Points along the branch lie on the cylinder within its bound.
        let bound = br.certificate.curve.to_surfaces().mm();
        // The node squares' edges are not all proved (row PF7363): a piece lost at one is in
        // their group's box, wider than the tolerance here, and the bound stated holds the box.
        assert!(bound > Resolution::DEFAULT.approx().mm(), "{bound}");
        for k in 0..=16 {
            let s = d.min() + (d.max() - d.min()) * f64::from(k) / 16.0;
            let q = Point3::from(
                br.curve
                    .point(s, Approach::Above)
                    .unwrap_or_else(|e| panic!("point: {e:?}")),
            );
            assert!(
                off_cylinder(q) <= bound + 1e-9,
                "{} > {bound}",
                off_cylinder(q)
            );
        }
    }
    assert_eq!(
        long,
        2,
        "{:?}",
        t.branches.iter().map(|b| b.ends).collect::<Vec<_>>()
    );
}
