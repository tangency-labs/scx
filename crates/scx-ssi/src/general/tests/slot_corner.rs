// Written for solidcorex. Apache-2.0.
//! The offset walls of a slot-to-circle loft at its corner ruling (row PF2542, `shell_slot_loft`
//! shelled 1 inward on PF2409's extension): the slot's line and arc walls are tangent along the
//! bottom of the ruling, so their offsets touch there, and the section of the offsets continued
//! below the open bottom runs through that touch. The walls and the extents the shell's replace
//! asks are read from `pf2542_slot.txt` (an `extent` line, then the format of `pf2415_wall.txt`,
//! for each wall).

use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_surface::Surface;

use super::super::{Traced, intersect};
use super::node_join::wall;
use crate::SsiError;

/// The two walls and their extents.
fn walls() -> [(Surface, Extent2d); 2] {
    let text = include_str!("pf2542_slot.txt");
    let mut parts = text.split("extent ").filter(|p| !p.trim().is_empty());
    let mut one = || {
        let p = parts.next().unwrap_or_else(|| panic!("a wall"));
        let (head, rest) = p
            .split_once('\n')
            .unwrap_or_else(|| panic!("a wall's text"));
        let e: Vec<f64> = head
            .split_whitespace()
            .filter_map(|x| x.parse().ok())
            .collect();
        let [u0, v0, u1, v1] = e[..] else {
            panic!("extent {head}")
        };
        let ex = Extent2d::from_bounds(u0, v0, u1, v1).unwrap_or_else(|| panic!("extent {e:?}"));
        (wall(rest), ex)
    };
    [one(), one()]
}

/// The pair as the shell's replace asks it.
fn pair() -> Result<Traced, SsiError> {
    let [(a, ae), (b, be)] = walls();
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

/// The pin's node: the walls' bottom corners, where both offsets touch (the base walls'
/// tangent corner moved along their one normal).
const NODE: [f64; 3] = [-20.000_002, -9.047_885, -0.305_741];

/// The pin (ba1011fe0d, `global_surface_intersect`, both orders) answers seven curves, four
/// of them ending at the node: the corner curve up to the top (`Crossing`), a lens crossing up
/// to the arc wall's extent, the bottom rim along the line wall (`NearTangent`) and the corner
/// ruling's line below the bottom (`NearTangent`).
#[test]
#[ignore = "PF2542: the touch at both nets' knot corner is unresolved"]
fn the_offset_walls_meet_through_their_touch_below_the_bottom() {
    let t = pair().unwrap_or_else(|e| panic!("refused: {e:?}"));
    let at_node = t
        .branches
        .iter()
        .filter(|b| {
            let d = b.curve.domain();
            [
                (d.min(), scx_nurbs::Approach::Above),
                (d.max(), scx_nurbs::Approach::Below),
            ]
            .iter()
            .filter_map(|&(s, side)| b.curve.point(s, side).ok())
            .any(|p| {
                let [x, y, z] = [p[0] - NODE[0], p[1] - NODE[1], p[2] - NODE[2]];
                (x * x + y * y + z * z).sqrt() <= 1e-5
            })
        })
        .count();
    assert_eq!(at_node, 4, "{} branches", t.branches.len());
}
