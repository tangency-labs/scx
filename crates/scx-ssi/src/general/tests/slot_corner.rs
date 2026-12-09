// Written for solidcorex. Apache-2.0.
//! The offset walls of a slot-to-circle loft at its corner ruling (row PF2542, `shell_slot_loft`
//! shelled 1 inward on PF2409's extension): the slot's line and arc walls are tangent along the
//! bottom of the ruling, so their offsets touch there, and the section of the offsets continued
//! below the open bottom runs through that touch. The walls and the extents the shell's replace
//! asks are read from `pf2542_slot.txt` (an `extent` line, then the format of `pf2415_wall.txt`,
//! for each wall).

use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::fmath::{cos, sin};
use scx_num::units::{Accuracy, Length, Resolution};
use scx_surface::Surface;

use scx_num::vector3d::Point3;

use super::super::touch_end::{Contact, TouchEnd, arms, covered, touch_end};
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
#[ignore = "PF2550: certify finds no vertex on the corner curve's last span into the bottom node, which turns back inside the coincidence"]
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

/// The top of the corner ruling, where the offsets touch again (the circle's end).
const TOP: [f64; 3] = [-6.428_88, -3.214_44, 19.416_75];

/// The survey's second refusal beside the node, `0.036` along the corner ruling below the
/// bottom (the pin's `NearTangent` arm there): its middle and size.
const RULING: ([f64; 3], f64) = (
    [
        -20.019_260_178_658_072,
        -9.057_296_550_423_928,
        -0.335_048_905_948_543_3,
    ],
    9.570_235_100_397_895e-6,
);

fn point([x, y, z]: [f64; 3]) -> Point3 {
    Point3::new(x, y, z)
}

/// The touch the judge makes at the square of middle `at` and size `size`.
fn touch(at: Point3, size: f64) -> Option<(TouchEnd, Contact)> {
    let [(a, ae), (b, be)] = walls();
    let res = Resolution::DEFAULT.zone().mm();
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    touch_end([&a, &b], [&ae, &be], at, size, res, &mut budget, &stop)
        .unwrap_or_else(|e| panic!("{e:?}"))
}

/// Both touches are the walls' knot corner pairs, decided from the knots (Newton from the
/// feet lands on a tangency of the extension pieces, `1.7e-5` apart), and both are proved
/// crossings from the quadrants' one-sided forms (row PF2542).
#[test]
fn the_touches_are_the_knot_corners_and_cross() {
    use scx_num::vector2d::Point2;
    for (at, v) in [(NODE, 0.0), (TOP, 1.0)] {
        let (end, contact) = touch(point(at), 1e-5).unwrap_or_else(|| panic!("no touch at {at:?}"));
        assert_eq!(end.uv, [Point2::new(0.0, v), Point2::new(4.0, v)], "{at:?}");
        assert_eq!(contact, Contact::Crossing, "{at:?}");
        assert!((end.point - point(at)).length() < 1e-5, "{:?}", end.point);
    }
}

/// The node covers the survey's refusal `0.036` down the ruling, past the touch's reach cap
/// (`sqrt(res * size) = 0.014`): along the ruling the nets stay within the resolution of each
/// other (their relative form's null direction), proved from the one-sided jets. The same
/// distance across the ruling toward the arc face, where the nets part faster (the arc
/// wall's curvature against the line wall's), is not covered: the bound there is above the
/// resolution, and a refusal there stands.
#[test]
fn the_corner_covers_its_ruling_but_not_across_it() {
    let [(a, _), (b, _)] = walls();
    let res = Resolution::DEFAULT.zone().mm();
    let (end, _) = touch(point(NODE), 1e-5).unwrap_or_else(|| panic!("no touch"));
    let (at, size) = (point(RULING.0), RULING.1);
    assert!(covered([&a, &b], &end, at, size, res));
    let along = at - end.point;
    let n = a
        .normal(end.uv[0], [scx_nurbs::Approach::Above; 2])
        .unwrap_or_else(|| panic!("a normal"));
    let across = n.as_vec().cross(along);
    // Toward the arc face the nets part as the arc's curvature against the line wall's
    // (relative form about 0.1 there): the bound is past the resolution at this distance, no
    // cover. Toward the walls' extensions both are nearly flat across the ruling and stay
    // within the resolution: covered.
    assert!(!covered([&a, &b], &end, end.point - across, size, res));
    assert!(covered([&a, &b], &end, end.point + across, size, res));
}

/// The heights of `s` and the other wall over the plane of normal `n` at `q`: where the line
/// through `q` along `n` meets `s`, from its corner `c` (Newton on the one-sided jets of the
/// quadrant the iterate lies in), as the distance along `n`.
fn height(s: &Surface, c: scx_num::vector2d::Point2, q: Point3, n: scx_num::vector3d::Vec3) -> f64 {
    use scx_num::vector2d::Point2;
    use scx_nurbs::Approach;
    let side = |x: f64, at: f64| {
        if x >= at {
            Approach::Above
        } else {
            Approach::Below
        }
    };
    let (mut uv, mut t) = (c, 0.0);
    for _ in 0..40 {
        let j = s.jet::<1>(uv, [side(uv.x, c.x), side(uv.y, c.y)]);
        let (Some(su), Some(sv)) = (j.get(1, 0), j.get(0, 1)) else {
            panic!("a jet at {uv:?}")
        };
        let r = j.point().to_point() - (q + n * t);
        // su du + sv dv - n dt = -r, by Cramer's rule.
        let m = [[su.x, sv.x, -n.x], [su.y, sv.y, -n.y], [su.z, sv.z, -n.z]];
        let det = |m: [[f64; 3]; 3]| {
            m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
                - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
                + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])
        };
        let d = det(m);
        let rhs = [-r.x, -r.y, -r.z];
        let col = |k: usize| {
            let mut mm = m;
            for (row, x) in mm.iter_mut().zip(rhs) {
                row[k] = x;
            }
            det(mm) / d
        };
        let (du, dv, dt) = (col(0), col(1), col(2));
        uv = Point2::new(uv.x + du, uv.y + dv);
        t += dt;
        if du.abs() + dv.abs() < 1e-15 {
            break;
        }
    }
    t
}

/// The top touch's arms (row PF2546) are the four directions the walls cross along out of
/// it: on the ring of radius `1e-2` about the corner the walls' height difference changes
/// sign across each arm, read from the walls themselves (`3` degrees either side).
#[test]
fn the_top_touch_has_four_arms_the_walls_cross_along() {
    let [(a, _), (b, _)] = walls();
    let (end, _) = touch(point(TOP), 1e-5).unwrap_or_else(|| panic!("no touch"));
    let got = arms([&a, &b], &end);
    assert_eq!(got.len(), 4, "{got:?}");
    let n = a
        .normal(end.uv[0], [scx_nurbs::Approach::Above; 2])
        .unwrap_or_else(|| panic!("a normal"))
        .as_vec();
    let (r, w) = (1e-2, 3.0_f64.to_radians());
    for arm in &got {
        let d = arm.d;
        let across = n.cross(d);
        let f = |s: f64| {
            let q = end.point + (d * cos(w) + across * (s * sin(w))) * r;
            height(&a, end.uv[0], q, n) - height(&b, end.uv[1], q, n)
        };
        let (lo, hi) = (f(-1.0), f(1.0));
        assert!(lo * hi < 0.0, "arm {d:?}: {lo:e} {hi:e}");
    }
}

/// The march's stall (row PF2546) was a leftover seed `6e-5` from the top touch, inside the
/// square about it where the corner proves the walls within the resolution of each other:
/// that square is the touch's own, and no branch leaves from a seed in it.
#[test]
fn the_top_touch_covers_the_stalled_seed() {
    let [(a, _), (b, _)] = walls();
    let res = Resolution::DEFAULT.zone().mm();
    let (end, _) = touch(point(TOP), 1e-5).unwrap_or_else(|| panic!("no touch"));
    assert!(covered([&a, &b], &end, end.point, 6e-5, res));
}
