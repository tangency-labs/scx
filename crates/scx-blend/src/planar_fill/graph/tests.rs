// Written for solidcorex. Apache-2.0.
//! The graph fill on the box corner of the pin's `fork_smlib104_setback_corner` (`x, y, z >=
//! 0`, face `f` where coordinate `f` is 0, round `a` along axis `a`).

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use scx_make::PatchError;
use scx_num::budget::{Budget, Stop};
use scx_num::vector3d::{Point3, Vec3};

use super::graph_fill;
use crate::fill::FillError;
use crate::planar_fill::{FacePlane, FillSide, HomNet, PlanarFillRefusal, Work};

fn unit(i: usize) -> Vec3 {
    let mut d = [0.0; 3];
    d[i] = 1.0;
    Vec3::new(d[0], d[1], d[2])
}

/// The shorter arc about `c` from `p` to `q`, homogeneous.
fn arc(c: Point3, p: Point3, q: Point3) -> Vec<[f64; 4]> {
    let (a, b) = (p - c, q - c);
    let cos = a.dot(b) / (a.length() * b.length());
    let w = (0.5 * (1.0 + cos)).sqrt();
    let m = c + (a + b) * (1.0 / (1.0 + cos));
    vec![
        [p.x, p.y, p.z, 1.0],
        [w * m.x, w * m.y, w * m.z, w],
        [q.x, q.y, q.z, 1.0],
    ]
}

/// The box corner's sides: round `a` of radius `radii[a]` set back `setbacks[a]`, from face
/// `a + 1` to face `a + 2`; `sign` -1 for the concave corner (the faces' normals turned).
fn corner(radii: [f64; 3], setbacks: [f64; 3], sign: f64) -> Vec<FillSide> {
    (0..3)
        .map(|a| {
            let (b, c) = ((a + 1) % 3, (a + 2) % 3);
            let (r, s) = (radii[a], setbacks[a]);
            let o = Point3::ORIGIN;
            let centre = o + unit(a) * s + (unit(b) + unit(c)) * r;
            FillSide {
                section: arc(
                    centre,
                    o + unit(a) * s + unit(c) * r,
                    o + unit(a) * s + unit(b) * r,
                ),
                toward: -unit(a),
                face: FacePlane {
                    point: o,
                    normal: -unit(b) * sign,
                },
            }
        })
        .collect()
}

fn fill(sides: &[FillSide]) -> Result<super::GraphFill, FillError> {
    fill_within(sides, u64::MAX).0
}

/// The fill within `limit`, and the work it charged.
fn fill_within(sides: &[FillSide], limit: u64) -> (Result<super::GraphFill, FillError>, u64) {
    let mut budget = Budget::new(limit);
    let stop = Stop::new();
    let out = graph_fill(
        sides,
        1.0e-9,
        None,
        &mut Work {
            budget: &mut budget,
            stop: &stop,
        },
    );
    (out, budget.charged())
}

fn point(net: &HomNet, u: f64, v: f64) -> Point3 {
    net.first(u, v).unwrap().0
}

fn normal(net: &HomNet, u: f64, v: f64) -> Vec3 {
    let (_, du, dv) = net.first(u, v).unwrap();
    let n = du.cross(dv);
    n * (1.0 / n.length())
}

/// The sine of the angle between two lines.
fn off(a: Vec3, b: Vec3) -> f64 {
    a.cross(b).length() / (a.length() * b.length())
}

/// The fill of `sides` meets them as the module says: each setback patch starts on its round's
/// section tangent to the round, its sides lie on their faces tangent to them, and it meets
/// the interior tangent; the interior parts meet each other tangent (sampled).
#[track_caller]
fn meets_its_sides(sides: &[FillSide], f: &super::GraphFill, radii: [f64; 3], setbacks: [f64; 3]) {
    let n = sides.len();
    assert_eq!(f.nets.len(), 2 * n);
    // one degree at every size, so the fill moves evenly with the setback (row PF8801)
    assert_eq!(f.degree, super::DEGREE);
    for (m, net) in f.nets.iter().take(n).enumerate() {
        let (b, c) = ((m + 1) % 3, (m + 2) % 3);
        let centre = Point3::ORIGIN + unit(m) * setbacks[m] + (unit(b) + unit(c)) * radii[m];
        for i in 0..=16 {
            let t = f64::from(i) / 16.0;
            // on the section, tangent to the round's cylinder
            let p = point(net, 0.0, t);
            let radial = p - centre;
            assert!((radial.length() - radii[m]).abs() <= 1.0e-9, "{m} {t}");
            assert!(radial.dot(unit(m)).abs() <= 1.0e-9);
            assert!(off(normal(net, 0.0, t), radial) <= 1.0e-9, "{m} {t}");
            // on the faces, tangent to them
            for (v, side) in [(0.0, &sides[m]), (1.0, &sides[(m + 1) % n])] {
                let p = point(net, t, v);
                assert!(side.face.distance(p).abs() <= 1.0e-9, "{m} {t} {v}");
                assert!(
                    off(normal(net, t, v), side.face.normal) <= 1.0e-9,
                    "{m} {t} {v}"
                );
            }
            // to the interior: setback patch m's u = 1 is interior part m's v = 1 to its
            // middle and part m + 1's u = 1 from it
            let (part, (u, v)) = if t <= 0.5 {
                (&f.nets[n + m], (1.0, 1.0 - 2.0 * t))
            } else {
                (&f.nets[n + (m + 1) % n], (2.0 * t - 1.0, 1.0))
            };
            let (p, q) = (point(net, 1.0, t), point(part, u, v));
            assert!((p - q).length() <= 1.0e-9, "{m} {t}: {p:?} {q:?}");
            assert!(
                off(normal(net, 1.0, t), normal(part, u, v)) <= 1.0e-9,
                "{m} {t}"
            );
            // interior part m's v = 0 is part m + 1's u = 0, from the centre
            let (a, b) = (&f.nets[n + m], &f.nets[n + (m + 1) % n]);
            assert!(
                (point(a, t, 0.0) - point(b, 0.0, t)).length() <= 1.0e-9,
                "{m} {t}"
            );
            if t > 0.0 {
                assert!(
                    off(normal(a, t, 0.0), normal(b, 0.0, t)) <= 1.0e-9,
                    "{m} {t}"
                );
            }
        }
    }
}

const CORNERS: [([f64; 3], [f64; 3]); 3] = [
    ([5.0; 3], [8.0; 3]),
    ([3.0; 3], [6.0; 3]),
    ([2.0, 3.0, 4.0], [5.0, 6.0, 7.0]),
];

#[test]
fn a_convex_box_corner_is_filled_g1_to_its_rounds_and_faces() {
    for (r, s) in CORNERS {
        let sides = corner(r, s, 1.0);
        let f = fill(&sides).unwrap();
        eprintln!("{r:?} {s:?}: degree {}", f.degree);
        meets_its_sides(&sides, &f, r, s);
        // bent away from the material: the interior's middle inside the octant
        let mid = point(&f.nets[3], 0.0, 0.0);
        assert!(mid.x > 0.0 && mid.y > 0.0 && mid.z > 0.0, "{mid:?}");
    }
}

#[test]
fn a_concave_box_corner_is_filled_g1_too() {
    for (r, s) in CORNERS {
        let sides = corner(r, s, -1.0);
        let f = fill(&sides).unwrap();
        eprintln!("concave {r:?} {s:?}: degree {}", f.degree);
        meets_its_sides(&sides, &f, r, s);
    }
}

/// A budget that runs out in the set-up or in the programme is `Exhausted`, not a corner without a
/// certified fill. The six nets' certificate takes one unit each after it.
#[test]
fn a_fill_out_of_budget_in_its_programme_is_exhausted() {
    let sides = corner([5.0; 3], [8.0; 3], 1.0);
    let (free, cost) = fill_within(&sides, u64::MAX);
    let programme = cost - 7;
    let swept = (0..40).map(|k| cost * k / 40);
    assert!(programme > 500, "{programme}");
    for limit in swept.chain([1, 2, programme, cost - 1]) {
        let out = fill_within(&sides, limit).0;
        assert!(
            matches!(&out, Err(FillError::Patch(PatchError::Exhausted(x))) if x.limit == limit),
            "{limit} of {cost}: {out:?}"
        );
    }
    let (made, used) = fill_within(&sides, cost);
    assert_eq!((made.unwrap().nets, used), (free.unwrap().nets, cost));
}

#[test]
fn the_fill_repeats_bit_for_bit() {
    let sides = corner([2.0, 3.0, 4.0], [5.0, 6.0, 7.0], 1.0);
    let (a, b) = (fill(&sides).unwrap(), fill(&sides).unwrap());
    assert_eq!(a.nets, b.nets);
    assert_eq!(a.degree, b.degree);
}

/// A setback no longer than the other round's radius leaves the rails' crossing on the face
/// at or behind a rail's end: the pin's `RailsCrossBehind`.
#[test]
fn rails_crossing_behind_their_ends_are_refused() {
    let f = fill(&corner([3.0; 3], [3.0; 3], 1.0));
    assert!(
        matches!(
            f,
            Err(FillError::Planar(PlanarFillRefusal::RailsCrossBehind))
        ),
        "{f:?}"
    );
}

/// Two rounds whose faces are one plane leave no common point (and fewer than three sides
/// are a defect).
#[test]
fn faces_without_a_common_point_are_refused() {
    let mut sides = corner([3.0; 3], [6.0; 3], 1.0);
    sides[2].face = sides[1].face;
    sides[2].face.point = Point3::new(0.0, 1.0, 0.0);
    let f = fill(&sides);
    assert!(
        matches!(f, Err(FillError::Planar(PlanarFillRefusal::NoCommonPoint))),
        "{f:?}"
    );
    assert!(fill(&sides[..2]).is_err());
}

/// A box corner of rounds `r` along x and y whose edge along z stays sharp up to `s[2]` from the
/// corner (row `PF8521`): a round of radius 0. The fill bends one way (certified as it is
/// built), ends in the edge's point, exactly and with its first row on the edge, and leaves the
/// face planes nowhere but there and along its springs.
#[test]
fn a_sharp_edge_between_two_rounds_is_a_round_of_radius_0() {
    for (r, s) in [
        ([1.0, 1.0], [1.5, 1.5, 1.5]),
        ([1.0, 1.0], [2.0, 2.0, 1.5]),
        ([1.0, 1.25], [1.5, 1.875, 1.875]),
        ([1.0, 1.5], [2.0, 3.0, 3.0]),
    ] {
        let mut sides = corner([r[0], r[1], 0.0], s, 1.0);
        sides[2].section = vec![[0.0, 0.0, s[2], 1.0]];
        let f = fill(&sides).unwrap();
        let end = &f.nets[2];
        for j in 0..=end.q {
            assert_eq!(end.pts[j], [0.0, 0.0, s[2], 1.0], "{r:?}");
            let [x, y, z, _] = end.pts[end.q + 1 + j];
            assert!(x == 0.0 && y == 0.0 && z < s[2], "{r:?}");
        }
        for net in &f.nets {
            for (i, j) in (1..8).flat_map(|i| (1..8).map(move |j| (i, j))) {
                let p = point(net, f64::from(i) / 8.0, f64::from(j) / 8.0);
                assert!(p.x > 0.0 && p.y > 0.0 && p.z > 0.0, "{r:?}: {p:?}");
            }
        }
    }
}
