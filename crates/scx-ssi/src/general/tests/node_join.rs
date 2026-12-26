// Written for solidcorex. Apache-2.0.
//! A cylinder against a ruled NURBS wall that is tangent to it along a line of the wall past
//! `v = 5` and crosses it on either side before (row PF2415, from 26766's offset extension):
//! the tangent floor ends where the two crossings meet it, at one node. The wall is read from
//! `pf2415_wall.txt` (lines: `nurbs`, the u degree, the u knots after their count, the v
//! degree, the v knots after their count, `polynomial`, then the net's points, u index major;
//! a rational net has `points` in place of `polynomial` and its weights on one more line, as
//! the record's form words).

use std::sync::Arc;

use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::{Cylinder, Surface};

use scx_nurbs::Approach;

use super::super::{End, Ends, Traced, intersect};
use crate::SsiError;
use crate::analytic::Contact;

/// The wall from its text.
pub(super) fn wall(text: &str) -> Surface {
    let mut lines = text.lines().skip(1);
    let mut next = || lines.next().unwrap_or_default();
    let mut axis = || -> KnotVector {
        let degree: usize = next().trim().parse().unwrap_or(0);
        let knots: Vec<f64> = next()
            .split_whitespace()
            .skip(1)
            .filter_map(|x| x.parse().ok())
            .collect();
        KnotVector::new(degree, knots).unwrap_or_else(|e| panic!("knots: {e:?}"))
    };
    let (u, v) = (axis(), axis());
    let rational = match next().trim() {
        "polynomial" => false,
        "points" => true,
        form => panic!("form {form}"),
    };
    let mut numbers = || -> Vec<f64> {
        next()
            .split_whitespace()
            .filter_map(|x| x.parse().ok())
            .collect()
    };
    let xs = numbers();
    let pts: Vec<[f64; 3]> = xs.as_chunks::<3>().0.to_vec();
    let (rows, cols) = (u.point_count(), v.point_count());
    let net = Net::new(rows, cols, pts).unwrap_or_else(|e| panic!("net: {e:?}"));
    let weights = rational
        .then(|| Net::new(rows, cols, numbers()).unwrap_or_else(|e| panic!("weights: {e:?}")));
    let n = NurbsSurface::new(u, v, net, weights).unwrap_or_else(|e| panic!("wall: {e:?}"));
    Surface::Nurbs(Arc::new(n))
}

/// The cylinder's frame and radius.
fn cylinder() -> (Frame, f64) {
    let frame = Frame::from_axes(
        Point3::new(150.0, 9.549_150_281_252_631, 24.999_999_999_999_996),
        Vec3::new(0.0, -0.0, 1.0),
        Vec3::new(-1.0, 0.000_000_000_000_000_071_054_273_576_010_02, 0.0),
    )
    .unwrap_or_else(|e| panic!("frame: {e:?}"));
    (frame, 24.500_000_000_000_004)
}

/// The pair as 26766's section after PF2409 asks it: the cylinder of radius 24.5 about `-x`
/// over its face's box, the wall over its whole domain.
fn pair() -> Result<Traced, SsiError> {
    let (frame, r) = cylinder();
    let cyl = Cylinder::new(frame, Length::from_mm(r), Sense::Forward)
        .unwrap_or_else(|e| panic!("cylinder: {e:?}"));
    let a = Surface::Cylinder(cyl);
    let b = wall(include_str!("pf2415_wall.txt"));
    let ae = Extent2d::from_bounds(
        0.0,
        -3_433.892_876_571_41,
        153.938_040_025_899_88,
        3_733.495_061_058_283_7,
    );
    let be = Extent2d::from_bounds(
        27.234_662_360_639_99,
        -1.863_597_497_751_043_7,
        84.805_610_523_714_18,
        5.735_437_754_575_664,
    );
    let (Some(ae), Some(be)) = (ae, be) else {
        panic!("the boxes")
    };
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

/// The pin's answer (its `global_surface_intersect`, either order): two crossings from the
/// rim to one node and the tangent line from the rim to it, each crossing's rim end, the
/// tangent's rim end, and the node.
const PIN_CROSSING_ENDS: [[f64; 3]; 2] = [
    [93.590_571_700_2, 33.800_366_256_0, 21.517_396_987_1],
    [97.430_776_627_6, 20.239_688_319_1, 47.044_554_803_0],
];
const PIN_TANGENT_END: [f64; 3] = [89.588_127_680_7, 31.462_616_460_8, 35.956_733_089_7];
const PIN_NODE: [f64; 3] = [90.951_486_520_2, 31.462_617_235_8, 35.956_731_539_6];

fn dist(p: [f64; 3], q: [f64; 3]) -> f64 {
    let [a, b, c] = [p[0] - q[0], p[1] - q[1], p[2] - q[2]];
    (a * a + b * b + c * c).sqrt()
}

/// Row PF2415 (26766 after PF2409): the tangent floor past `v = 5` ends at no other floor;
/// its end and the crossing chain's vertex where the crossing touches `v = 5` lie in one
/// square the trace proved a saddle, so the floor joins the crossing there as a node. The
/// answer is the pin's: the crossing split at the node into two transversal branches, the
/// tangent branch, all three ending at the one node (main refused `Unresolved` there). Each
/// branch lies on both surfaces within the resolution and leaves the extents where the pin's
/// curves do.
#[test]
fn a_tangent_floor_ending_on_a_crossing_meets_it_at_a_node() {
    let t = pair().unwrap_or_else(|e| panic!("refused: {e:?}"));
    // The node's square is read on its field made again about it, within its exact band
    // (row PF2450): the answer is Sampled, owing the branch count at the node.
    assert_eq!(t.owed, Some(Owed::BandNode));
    assert_eq!(
        t.branches.len(),
        3,
        "{:?}",
        t.branches.iter().map(|b| b.ends).collect::<Vec<_>>()
    );
    assert_eq!(t.nodes.len(), 1);
    assert!(t.touches.is_empty());
    let Some(n) = t.nodes.first() else {
        panic!("a node")
    };
    let node = [n.point.x, n.point.y, n.point.z];
    assert!(dist(node, PIN_NODE) <= 1e-5, "node {node:?}");
    let (frame, r) = cylinder();
    let b = wall(include_str!("pf2415_wall.txt"));
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let mut crossing_ends = Vec::new();
    let mut tangents = 0;
    for br in &t.branches {
        let Ends::Open { start, end } = br.ends else {
            panic!("a closed branch")
        };
        let d = br.curve.domain();
        let at = |s: f64, side| br.curve.point(s, side).unwrap_or_else(|e| panic!("{e:?}"));
        let (p0, p1) = (at(d.min(), Approach::Above), at(d.max(), Approach::Below));
        // One end at the node, the other at the rim.
        let rim = match (start, end) {
            (End::Node(0), End::Rim(_)) => p1,
            (End::Rim(_), End::Node(0)) => p0,
            ends => panic!("ends {ends:?}"),
        };
        let tip = if rim == p1 { p0 } else { p1 };
        assert!(dist(tip, node) <= 1e-5, "{tip:?} off the node");
        match br.contact() {
            Contact::Transversal => crossing_ends.push(rim),
            Contact::Tangent => {
                tangents += 1;
                assert!(dist(rim, PIN_TANGENT_END) <= 1e-5, "tangent end {rim:?}");
            }
        }
        for i in 0..=20 {
            let s = d.min() + (d.max() - d.min()) * f64::from(i) / 20.0;
            let p = at(s, Approach::Above);
            let q = Point3::new(p[0], p[1], p[2]);
            let l = frame.to_local(q);
            let off = (scx_num::fmath::hypot(l.x, l.y) - r).abs();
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
    assert_eq!(tangents, 1);
    assert_eq!(crossing_ends.len(), 2);
    for pin in PIN_CROSSING_ENDS {
        let near = crossing_ends
            .iter()
            .map(|&p| dist(p, pin))
            .fold(f64::INFINITY, f64::min);
        assert!(
            near <= 1e-5,
            "no crossing ends at the pin's {pin:?}: {near}"
        );
    }
}

/// Row PF2451: the face-crossing check's ask of the same pair on 26766 (shell #2 after
/// PF2409): the cylinder face's box beside the node, at the check's aim, a sixteenth of its
/// allowance `1e-5`. The two crossings meet at the node (within `4.5e-7` of the shell's
/// corner where the faces' tangent edge starts), and every span off it is proved by the
/// Krawczyk test. Before, each crossing's one bound was its span beside the node, `1.43e-3`
/// and `1.37e-3` (the node's error plus the span's reach), and the check could prove
/// nothing along the tangent edge. The spans beside the node are now split on to the
/// corrector's limit, and the bound away from them is kept (`Away`).
#[test]
fn crossings_at_a_tangent_node_are_bounded_tightly_away_from_it() {
    let (frame, r) = cylinder();
    let cyl = Cylinder::new(frame, Length::from_mm(r), Sense::Forward)
        .unwrap_or_else(|e| panic!("cylinder: {e:?}"));
    let a = Surface::Cylinder(cyl);
    let b = wall(include_str!("pf2415_wall.txt"));
    let ae = Extent2d::from_bounds(
        25.427_159_077_565_065,
        50.959_282_473_086_354,
        27.960_604_229_720_612,
        249.040_717_526_913_82,
    );
    let be = Extent2d::from_bounds(
        31.395_025_770_081_43,
        1.684_433_328_108_911_6e-9,
        83.215_167_205_463_93,
        4.999_999_998_311_613,
    );
    let (Some(ae), Some(be)) = (ae, be) else {
        panic!("the boxes")
    };
    let accs = [5.694_167_152_240_886e-7, 8.981_875_193_618_805e-6]
        .map(|x| Accuracy::new(Length::from_mm(x)).unwrap_or_else(|| panic!("accuracy")));
    let allowed = 1e-5;
    let within = Length::from_mm(allowed / 16.0);
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let t = intersect(
        &a,
        &ae,
        &b,
        &be,
        accs,
        Resolution::DEFAULT,
        within,
        &mut budget,
        &stop,
    )
    .unwrap_or_else(|e| panic!("refused: {e:?}"));
    // Remade fields within their exact band are met on the way (row PF2450), but only in
    // traces that halt, whose pieces are answered otherwise (their floors): no kept cell
    // read one, so nothing is owed for them. The node lies on the wall's side and an arm of it
    // leaves there by its tangent alone: that is owed by name (rows PF7767, PF8099).
    assert_eq!(t.debts().collect::<Vec<_>>(), [Owed::NodeArmUnread]);
    assert_eq!(t.nodes.len(), 1);
    assert_eq!(t.branches.len(), 2);
    let Some(n) = t.nodes.first() else {
        panic!("a node")
    };
    for br in &t.branches {
        assert_eq!(br.contact(), Contact::Transversal);
        let whole = br.certificate.curve.to_surfaces().mm();
        let Some(away) = br.certificate.away else {
            panic!("no bound away from the node: {:?}", br.certificate)
        };
        // Within what the check needs of a claim (three times the bound) to decide at its
        // allowance, and far inside the node-side bound.
        assert!(3.0 * away.within.mm() < allowed, "{away:?}");
        assert!(whole < 1e-4 && away.within.mm() < whole, "{whole} {away:?}");
        let balls: Vec<_> = away.balls.iter().flatten().collect();
        assert_eq!(balls.len(), 1, "{away:?}");
        for &&(at, rad) in &balls {
            assert!((at - n.point).length() <= 1e-9, "{at:?}");
            assert!(rad.mm() < 1e-4, "{rad:?}");
        }
        // The node is in a ball; the far end is not.
        assert_eq!(away.outside(n.point, n.point), None);
        let d = br.curve.domain();
        let at = |s: f64| {
            let p = br
                .curve
                .point(s, Approach::Above)
                .unwrap_or_else(|e| panic!("{e:?}"));
            Point3::new(p[0], p[1], p[2])
        };
        let far = if (at(d.min()) - n.point).length() < 1e-9 {
            at(d.max())
        } else {
            at(d.min())
        };
        assert_eq!(away.outside(far, far), Some(away.within));
        // A point of the curve outside the balls lies on both surfaces within the bound.
        let mut outside = 0;
        for i in 0..=400 {
            let p = at(d.min() + (d.max() - d.min()) * f64::from(i) / 400.0);
            if away.outside(p, p).is_none() {
                continue;
            }
            outside += 1;
            let l = frame.to_local(p);
            let off = (scx_num::fmath::hypot(l.x, l.y) - r).abs();
            assert!(off <= away.within.mm(), "{p:?} {off} off the cylinder");
            let foot = b
                .invert(p, None, None, &mut budget, &stop)
                .unwrap_or_else(|e| panic!("{e:?}"))
                .into_foot();
            assert!(
                foot.distance <= away.within.mm(),
                "{p:?} {} off the wall",
                foot.distance
            );
        }
        assert!(outside >= 399, "{outside}");
    }
}

/// Row PF2498: the same section by the field path (the pair over the extents 26766's
/// replacement asks it over). Each crossing's vertices beside the node carry the trace's
/// wide bounds (`2.5e-4` within `1e-6` of it), so its one bound was `2.54e-4`. The node is
/// now proved a common tangency of crossing kind, the spans past the caller's aim beside
/// it are bounded by it, inside a ball about it, and the rest keep their own bound
/// ([`Away`](super::super::Away)): within the aim, and checked against both surfaces.
#[test]
fn field_path_crossings_are_bounded_away_from_their_proved_node() {
    let t = pair().unwrap_or_else(|e| panic!("refused: {e:?}"));
    let Some(n) = t.nodes.first() else {
        panic!("a node")
    };
    let (frame, r) = cylinder();
    let b = wall(include_str!("pf2415_wall.txt"));
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let aim = Resolution::DEFAULT.approx().mm() * 0.25;
    let mut crossings = 0;
    for br in &t.branches {
        if br.contact() != Contact::Transversal {
            assert_eq!(br.certificate.away, None);
            continue;
        }
        crossings += 1;
        let whole = br.certificate.curve.to_surfaces().mm();
        let Some(away) = br.certificate.away else {
            panic!("no bound away from the node: {:?}", br.certificate)
        };
        assert!(away.within.mm() <= aim, "{away:?}");
        assert!(
            whole < 2.5e-4 && away.within.mm() <= whole,
            "{whole} {away:?}"
        );
        let balls: Vec<_> = away.balls.iter().flatten().collect();
        assert_eq!(balls.len(), 1, "{away:?}");
        for &&(at, rad) in &balls {
            assert!((at - n.point).length() <= 1e-5, "{at:?}");
            // The pin's node is 1.9e-6 off; the proved node's reach is the resolution.
            assert!(dist([at.x, at.y, at.z], PIN_NODE) <= 1e-5, "{at:?}");
            assert!(rad.mm() < 2e-4 && rad.mm() <= whole, "{rad:?}");
        }
        assert_eq!(away.outside(n.point, n.point), None);
        // Outside the ball, the curve lies within the bound away of both surfaces.
        let d = br.curve.domain();
        let mut outside = 0;
        for i in 0..=400 {
            let s = d.min() + (d.max() - d.min()) * f64::from(i) / 400.0;
            let p = br
                .curve
                .point(s, Approach::Above)
                .unwrap_or_else(|e| panic!("{e:?}"));
            let q = Point3::new(p[0], p[1], p[2]);
            let Some(bound) = away.outside(q, q) else {
                continue;
            };
            outside += 1;
            let l = frame.to_local(q);
            let off = (scx_num::fmath::hypot(l.x, l.y) - r).abs();
            assert!(
                off <= bound.mm(),
                "{p:?} {off} off the cylinder past {bound:?}"
            );
            let foot = b
                .invert(q, None, None, &mut budget, &stop)
                .unwrap_or_else(|e| panic!("{e:?}"))
                .into_foot();
            assert!(
                foot.distance <= bound.mm(),
                "{p:?} {} off the wall",
                foot.distance
            );
        }
        assert!(outside > 300, "{outside}");
    }
    assert_eq!(crossings, 2);
}
