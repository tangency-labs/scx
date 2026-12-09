// Written for solidcorex. Apache-2.0.
//! The cylinder of a tube's round offset against the flare's offset wall continued ruled past
//! its face (row PF2444, `offset_tube_flare` shelled 6 and 2 on PF2409's extension): the ruled
//! part (`u < 3`) runs tangent to the cylinder along its seam up to the knot line `u = 3`, and
//! two crossings leave the tangency's end on the face's side (`u > 3`) so nearly side by side
//! that the field is within its exact bound between them. The walls are read from
//! `pf2444_flare_six.txt` and `pf2444_flare_two.txt` (the format of `pf2415_wall.txt`).

use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::{Cylinder, Surface};

use super::super::{Branch, End, Ends, Traced, intersect};
use super::node_join::wall;
use crate::SsiError;
use crate::analytic::Contact;

/// One case: the cylinder's radius, its extent, the wall's text and extent, and the pin's
/// answer (its `global_surface_intersect`, cylinder first): the node, the tangent's rim end
/// and the crossings' rim ends.
struct Case {
    /// The cylinder's frame: its origin and the first two axes `Frame::from_axes` takes.
    frame: [[f64; 3]; 3],
    r: f64,
    ae: [f64; 4],
    wall: &'static str,
    be: [f64; 4],
    node: [f64; 3],
    tangent_end: [f64; 3],
    crossing_ends: [[f64; 3]; 2],
}

/// The cylinder about the line `z = 92, x = 92` along `-y`, its seam at `x = 92 + r`.
const NEAR: [[f64; 3]; 3] = [[92.0, 0.0, 92.0], [1.0, 0.0, 0.0], [0.0, -1.0, 0.0]];

const SIX: Case = Case {
    frame: NEAR,
    r: 2.0,
    ae: [
        0.0,
        -2_741.936_675_497_234,
        12.566_370_614_359_172,
        2_891.936_675_497_234_3,
    ],
    wall: include_str!("pf2444_flare_six.txt"),
    be: [
        2.257_537_879_754_133,
        -0.111_417_202_906_231_08,
        4.742_462_120_245_867,
        1.111_417_202_906_231,
    ],
    node: [94.0, -80.0, 92.0],
    tangent_end: [94.0, -101.0, 92.0],
    crossing_ends: [
        [90.122_993_877_0, -74.429_139_854_7, 91.309_458_173_3],
        [93.448_826_256_4, -73.964_089_830_1, 90.621_267_800_2],
    ],
};

const TWO: Case = Case {
    frame: NEAR,
    r: 6.0,
    ae: [
        0.0,
        -2_777.628_128_524_449_5,
        37.699_111_843_077_52,
        2_927.628_128_524_45,
    ],
    wall: include_str!("pf2444_flare_two.txt"),
    be: [
        2.752_512_626_584_711,
        -0.037_139_067_635_410_36,
        4.247_487_373_415_289,
        1.037_139_067_635_410_4,
    ],
    node: [98.0, -80.0, 92.0],
    tangent_end: [98.0, -87.0, 92.0],
    crossing_ends: [
        [89.2, -78.651_663_968_6, 97.306_599_664_6],
        [97.978_043_431_1, -77.470_482_421_2, 91.487_167_926_5],
    ],
};

/// The 2 thick shell's far pair (its edge 22): the tube's other round, r 6 about the line
/// `z = 8, x = 8` along `-y`, against the flare's other wall, its knot line `u = 8` with the
/// ruled part past it. The pin's answer adds a crossing from its seam node at
/// (2, -80.385, 8) to the rim; `crossing_ends` are the two rim ends.
const TWO_FAR: Case = Case {
    frame: [[8.0, 0.0, 8.0], [-1.0, 0.0, 0.0], [0.0, -1.0, 0.0]],
    r: 6.0,
    ae: [
        0.0,
        -2_777.628_128_524_449_5,
        37.699_111_843_077_52,
        2_927.628_128_524_45,
    ],
    wall: include_str!("pf2444_flare_two_far.txt"),
    be: [
        6.752_512_626_584_711,
        -0.037_139_067_635_410_36,
        8.247_487_373_415_29,
        1.037_139_067_635_410_4,
    ],
    node: [8.000_003_710_2, -79.999_986_992_6, 2.0],
    tangent_end: [8.0, -87.0, 2.0],
    crossing_ends: [
        [8.512_832_073_5, -77.470_482_421_2, 2.021_956_568_9],
        [2.693_400_335_4, -78.651_663_968_6, 10.8],
    ],
};

fn frame(c: &Case) -> Frame {
    let [o, x, y] = c.frame;
    Frame::from_axes(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(x[0], x[1], x[2]),
        Vec3::new(y[0], y[1], y[2]),
    )
    .unwrap_or_else(|e| panic!("frame: {e:?}"))
}

fn extent(e: [f64; 4]) -> Extent2d {
    Extent2d::from_bounds(e[0], e[1], e[2], e[3]).unwrap_or_else(|| panic!("extent {e:?}"))
}

/// The pair as the shell's replace asks it: the cylinder over its face's box, the wall over
/// its face's grown by the extension.
fn pair(c: &Case) -> Result<Traced, SsiError> {
    let cyl = Cylinder::new(frame(c), Length::from_mm(c.r), Sense::Forward)
        .unwrap_or_else(|e| panic!("cylinder: {e:?}"));
    let a = Surface::Cylinder(cyl);
    let b = wall(c.wall);
    let res = Resolution::DEFAULT;
    let within = Length::from_mm(res.approx().mm() * 0.25);
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    intersect(
        &a,
        &extent(c.ae),
        &b,
        &extent(c.be),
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

/// The pin's answer: two crossings and the tangent, each from the rim to the one node on the
/// knot line; each branch on both surfaces within the resolution.
fn answers_as_the_pin(c: &Case) {
    let t = pair(c).unwrap_or_else(|e| panic!("refused: {e:?}"));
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
    assert!(dist(node, c.node) <= 1e-5, "node {node:?}");
    let mut crossing_ends = Vec::new();
    let mut tangents = 0;
    for br in &t.branches {
        let Ends::Open { start, end } = br.ends else {
            panic!("a closed branch")
        };
        let d = br.curve.domain();
        let at = |s: f64, side| br.curve.point(s, side).unwrap_or_else(|e| panic!("{e:?}"));
        let (p0, p1) = (at(d.min(), Approach::Above), at(d.max(), Approach::Below));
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
                assert!(dist(rim, c.tangent_end) <= 1e-5, "tangent end {rim:?}");
            }
        }
        on_both(c, br, rim == p1);
    }
    assert_eq!(tangents, 1);
    assert_eq!(crossing_ends.len(), 2);
    for pin in c.crossing_ends {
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

/// Samples of branch `br`, denser by its node end (its end, or its start where `from_start`
/// is false), each within 1e-5 of the cylinder and of the wall.
fn on_both(c: &Case, br: &Branch, from_start: bool) {
    let frame = frame(c);
    let b = wall(c.wall);
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let d = br.curve.domain();
    let at = |s: f64, side| br.curve.point(s, side).unwrap_or_else(|e| panic!("{e:?}"));
    // Denser by the node, where the crossings run along the fork's floor.
    for i in 0..=40 {
        let w = f64::from(i) / 40.0;
        let s = d.min() + (d.max() - d.min()) * w * w;
        let s = if from_start {
            s
        } else {
            d.max() - (s - d.min())
        };
        let p = at(s, Approach::Above);
        let q = Point3::new(p[0], p[1], p[2]);
        let l = frame.to_local(q);
        let off = (scx_num::fmath::hypot(l.x, l.y) - c.r).abs();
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

/// Row PF2444, shelled 6 (the round's cylinder r 2): the trace of the wall's first piece past
/// the knot line answers it as a floor from `u = 3` to `u = 3.001953125`, which meets the
/// ruled part's tangent floor on the knot line and whose far end meets no floor; the
/// crossings, traced from the next piece, end loose on that far line within the floor's
/// square. The field is strictly convex across the knot line there, so the floors' common end
/// on it is the one critical point of the field along it: the node. The crossings run along
/// the floor to it, over the field's zero on each one's side of each of the floor's vertices
/// (Crossing, Crossing, Tangent, the pin's): within 1.1e-6 mm of the pin's exact crossing
/// curves. The floor itself lies up to 1.1e-2 mm off them. Main refused `Unresolved`.
#[test]
fn a_crossing_pair_forking_on_a_knot_line_meets_the_tangent_at_one_node_six_thick() {
    answers_as_the_pin(&SIX);
}

/// Row PF2444, shelled 2 (r 6): the first piece past the knot line stalls within the exact
/// bound on the knot line (two crossings 4.5e-6 apart on it); its valley squares along the
/// knot line are split on instead of being left to the trace as crossings, and its floor
/// forks as in the 6 thick case. The crossings lie within 2.2e-6 mm of the pin's crossing
/// curves (the floor lies up to 2.2e-2 mm off them, and 5.4e-6 off the cylinder, past the
/// replacement's 5e-6). Main refused `Unresolved`.
#[test]
fn a_crossing_pair_forking_on_a_knot_line_meets_the_tangent_at_one_node_two_thick() {
    answers_as_the_pin(&TWO);
}

/// Row PF2444 slice 2, shelled 2, the far pair (edge 22, [`TWO_FAR`]): the crossings stall
/// within the exact bound 1.1e-6 short of the knot line `u = 8` in `u`, inside the face's
/// cell, not on it. The knot side asked is the cell's nearest one that is no rim; the floors
/// fork there as in the near pair, and the node is proved the same way. The pin's answer:
/// the tangent from (8, -87, 2) and two crossings at the node, and a crossing from the
/// cylinder's seam node to the rim. The truth's node is (8, -80, 2) (the tangent generator
/// `x = 8, z = 2` meets the knot line `y = -80`); the pin's lies 1.4e-5 from it.
/// Main refused `Unresolved`.
#[test]
fn a_crossing_pair_stalling_beside_a_knot_line_meets_the_tangent_at_one_node() {
    let c = &TWO_FAR;
    let t = pair(c).unwrap_or_else(|e| panic!("refused: {e:?}"));
    assert_eq!(t.branches.len(), 4);
    assert_eq!(t.nodes.len(), 2);
    assert!(t.touches.is_empty());
    // The knot node: its closed form, and the pin's within its own deviation.
    let truth = [8.0, -80.0, 2.0];
    let k = t
        .nodes
        .iter()
        .position(|n| dist([n.point.x, n.point.y, n.point.z], truth) <= 1e-5)
        .unwrap_or_else(|| panic!("no node at {truth:?}: {:?}", t.nodes));
    assert!(dist(truth, c.node) <= 2e-5);
    let mut tangents = 0;
    let mut rims = Vec::new();
    let mut at_knot = 0;
    for br in &t.branches {
        let Ends::Open { start, end } = br.ends else {
            panic!("a closed branch")
        };
        let d = br.curve.domain();
        let at = |s: f64, side| br.curve.point(s, side).unwrap_or_else(|e| panic!("{e:?}"));
        let (p0, p1) = (at(d.min(), Approach::Above), at(d.max(), Approach::Below));
        for (e, p) in [(start, p0), (end, p1)] {
            match e {
                End::Node(n) if n == k => {
                    at_knot += 1;
                    assert!(dist(p, truth) <= 1e-5, "{p:?} off the node");
                }
                End::Rim(_) => rims.push((br.contact(), p)),
                End::Node(_) => {}
            }
        }
        if br.contact() == Contact::Tangent {
            tangents += 1;
        }
        on_both(c, br, matches!(end, End::Node(n) if n == k));
    }
    assert_eq!(tangents, 1);
    assert_eq!(at_knot, 3);
    for (contact, want) in [
        (Contact::Tangent, c.tangent_end),
        (Contact::Transversal, c.crossing_ends[0]),
        (Contact::Transversal, c.crossing_ends[1]),
    ] {
        assert!(
            rims.iter()
                .any(|&(k, p)| k == contact && dist(p, want) <= 1e-5),
            "no {contact:?} rim end at {want:?}: {rims:?}"
        );
    }
}
