// Written for solidcorex. Apache-2.0.
//! What goes on from a face that ends exactly at a knot of its surface follows the face, not the
//! piece of the surface cut away past the knot (issue #1479): the held loft, the network and the
//! fill, against faces whose two pieces are known polynomials.
//!
//! A surface held G2 to a face of curvature `k` that leaves it level and ends on a line `L` away
//! at the same height has the section `k L^2 t^2 (1 - t) / 2`, highest at `t = 2/3`.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use std::sync::Arc;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_make::{Bound, EndOrder, PatchError, PatchSide, face};
use scx_num::budget::Stop;
use scx_num::extent1d::Extent1d;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_planar::{Region, Segment};
use scx_repair::{Continuity, patch_loop};
use scx_surface::Surface;
use scx_surfacing::bridge::{BoundaryCurve, BridgeError, CurveSource, boundary_surface};

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

/// A knot vector of degree 3 with its end knots four times.
fn cubic(inner: &[f64], end: f64) -> KnotVector {
    let knots = [&[0.0; 4], inner, &[end; 4]].concat();
    KnotVector::new(3, knots).unwrap()
}

/// How a sheet lies: its two parameters swapped, and mirrored in `x` about 10, so that what
/// stood below the knot `x = 10` stands above it.
#[derive(Debug, Clone, Copy)]
struct Lie {
    swap: bool,
    mirror: bool,
}

const LIES: [Lie; 4] = [
    Lie {
        swap: false,
        mirror: false,
    },
    Lie {
        swap: false,
        mirror: true,
    },
    Lie {
        swap: true,
        mirror: false,
    },
    Lie {
        swap: true,
        mirror: true,
    },
];

impl Lie {
    /// The first way's parameter `x / 10` and the second's `y / 10`, as the surface's.
    fn uv(self, [a, b]: [f64; 2]) -> [f64; 2] {
        let a = if self.mirror { 2.0 - a } else { a };
        if self.swap { [b, a] } else { [a, b] }
    }

    fn x(self, x: f64) -> f64 {
        if self.mirror { 20.0 - x } else { x }
    }
}

/// The sheet over `x, y` from 0 to 20 with the parameters `x / 10, y / 10`, each with the knot 1
/// `times` times, whose height is the sum of `along[i]` and `beside[j]` at its poles.
fn sheet(times: usize, along: &[f64], beside: &[f64], lie: Lie) -> Surface {
    let knots = cubic(&vec![1.0; times], 2.0);
    let flat = knots.knots();
    // a pole's place is the mean of its three knots, for a coordinate linear in the parameter
    let place = |i: usize| 10.0 * (flat[i + 1] + flat[i + 2] + flat[i + 3]) / 3.0;
    let n = times + 4;
    assert!(along.len() == n && beside.len() == n);
    let mut points = Vec::new();
    for i in 0..n {
        for j in 0..n {
            let (a, b) = if lie.swap { (j, i) } else { (i, j) };
            let a = if lie.mirror { n - 1 - a } else { a };
            points.push([lie.x(place(a)), place(b), along[a] + beside[b]]);
        }
    }
    let net = Net::new(n, n, points).unwrap();
    Surface::Nurbs(Arc::new(
        NurbsSurface::new(knots.clone(), knots, net, None).unwrap(),
    ))
}

/// The face of `s` inside `outer` and outside `hole`, corners in `x / 10, y / 10`.
fn trimmed(s: &Surface, lie: Lie, outer: &[[f64; 2]], hole: &[[f64; 2]]) -> Brep {
    let lines = |c: &[[f64; 2]]| -> Vec<Segment> {
        let mut at: Vec<Point2> = c.iter().map(|q| Point2::from_array(lie.uv(*q))).collect();
        if lie.swap != lie.mirror {
            at.reverse();
        }
        (0..at.len())
            .map(|i| Segment::line(at[i], at[(i + 1) % at.len()]))
            .collect()
    };
    let holes = if hole.is_empty() {
        Vec::new()
    } else {
        vec![lines(hole)]
    };
    let r = Region::new(lines(outer), holes, Document::default().resolution()).unwrap();
    with_cx(|cx| face(s, &Bound::Region(r), cx)).unwrap().body
}

/// The edge of `body` whose middle is `at`.
fn edge_at(body: &Brep, at: Point3) -> EdgeId {
    let off = |e: &EdgeShape| match e {
        EdgeShape::Curve { curve, interval } => curve
            .point(f64::midpoint(interval.min(), interval.max()))
            .distance(at),
        EdgeShape::Collapsed => f64::INFINITY,
    };
    let e = body
        .edges()
        .min_by(|a, b| off(a.shape()).total_cmp(&off(b.shape())))
        .unwrap();
    assert!(off(e.shape()) < 1e-6, "no edge at {at:?}");
    e.id()
}

fn held(body: &Brep, at: Point3, order: EndOrder) -> BoundaryCurve {
    BoundaryCurve {
        source: CurveSource::Edge {
            body: body.clone(),
            edge: edge_at(body, at),
        },
        order,
        strength: None,
    }
}

fn line(a: Point3, b: Point3) -> BoundaryCurve {
    let c = scx_curve::Line::new(a, b - a).unwrap();
    let over = Extent1d::new(0.0, 1.0).unwrap();
    BoundaryCurve {
        source: CurveSource::Side(PatchSide::new(scx_curve::Curve::Line(c), over)),
        order: EndOrder::G0,
        strength: None,
    }
}

/// The points of the made face on an even grid, 41 each way.
fn grid(body: &Brep, id: FaceId) -> Vec<Point3> {
    let Surface::Nurbs(s) = body.face(id).unwrap().surface() else {
        panic!("a NURBS face")
    };
    let d = s.domain();
    let on = |a: f64, b: f64, i: usize| a + (b - a) * i as f64 / 40.0;
    let mut out = Vec::new();
    for i in 0..=40 {
        for j in 0..=40 {
            let uv = [on(d.min().x, d.max().x, i), on(d.min().y, d.max().y, j)];
            out.push(Point3::from_array(
                s.point(uv, [Approach::Above; 2]).unwrap(),
            ));
        }
    }
    out
}

/// The surface through `u`, across `w`, found clean, on [`grid`].
fn made(u: &[BoundaryCurve], w: &[BoundaryCurve]) -> Result<Vec<Point3>, BridgeError> {
    let m = with_cx(|cx| boundary_surface(u, w, cx))?;
    let clean = with_cx(|cx| scx_check::check(&m.body, cx, scx_check::Scope::Full)).unwrap();
    assert!(clean.list.is_empty(), "{clean:?}");
    Ok(grid(&m.body, m.faces.face))
}

/// The most `z` of the points is off `want` of their distance past the edge `x = 10`.
fn off(points: &[Point3], lie: Lie, want: impl Fn(f64) -> f64) -> f64 {
    points
        .iter()
        .map(|q| (q.z - want(lie.x(q.x) - 10.0)).abs())
        .fold(0.0, f64::max)
}

const FLAT: [f64; 6] = [0.0; 6];

/// Issue #1479's pair: the kept part is `z = 0.5 (1 - x/10)^2`, of curvature 0.01 at the edge, and
/// the part cut away of 0.3 or of the same 0.01. Both give the loft of 0.01.
#[test]
fn a_loft_takes_the_kept_part_s_curvature() {
    let kept = [0.5, 0.5 / 3.0, 0.0, 0.0];
    for (what, past) in [("bent", [5.0, 5.0]), ("same", [0.5 / 3.0, 0.5])] {
        let along = [&kept[..], &past].concat();
        for lie in LIES {
            let s = sheet(2, &along, &FLAT, lie);
            let b = trimmed(
                &s,
                lie,
                &[[0.0, 0.0], [1.0, 0.0], [1.0, 2.0], [0.0, 2.0]],
                &[],
            );
            let mut ends = [p(lie.x(30.0), 0.0, 0.0), p(lie.x(30.0), 20.0, 0.0)];
            for _ in 0..2 {
                let edge = held(&b, p(10.0, 10.0, 0.0), EndOrder::G2);
                let got = made(&[edge.clone(), line(ends[0], ends[1])], &[]).unwrap();
                let section = |x: f64| 0.01 * x * x * (1.0 - x / 20.0) / 2.0;
                let most = off(&got, lie, section);
                assert!(most < 1e-6, "{what} {lie:?}: {most}");
                // the edge as the last curve
                let got = made(&[line(ends[0], ends[1]), edge], &[]).unwrap();
                let most = off(&got, lie, section);
                assert!(most < 1e-6, "{what} {lie:?}, last: {most}");
                ends.reverse();
            }
        }
    }
}

/// Issue #1479's own sheet, a spline extruded by 20 and trimmed at its double knot: the loft to a
/// line rises to 0.2963, not to the 8.8887 of the part cut away.
#[test]
fn the_extruded_spline_of_the_issue_lofts_by_its_kept_part() {
    let points = [
        [0.0, 0.5],
        [3.3333, 0.16667],
        [6.6667, 0.0],
        [13.3333, 0.0],
        [16.6667, 5.0],
        [20.0, 5.0],
    ];
    let u = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0, 2.0]).unwrap();
    let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let points = points
        .iter()
        .flat_map(|[x, z]| [[*x, 0.0, *z], [*x, 20.0, *z]])
        .collect();
    let net = Net::new(6, 2, points).unwrap();
    let s = Surface::Nurbs(Arc::new(NurbsSurface::new(u, v, net, None).unwrap()));
    let kept = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];
    let lines = (0..4)
        .map(|i| {
            Segment::line(
                Point2::from_array(kept[i]),
                Point2::from_array(kept[(i + 1) % 4]),
            )
        })
        .collect();
    let r = Region::new(lines, Vec::new(), Document::default().resolution()).unwrap();
    let b = with_cx(|cx| face(&s, &Bound::Region(r), cx)).unwrap().body;
    let edge = held(&b, p(10.0, 10.0, 0.0), EndOrder::G2);
    let far = line(p(30.0, 0.0, 0.0), p(30.0, 20.0, 0.0));
    let got = made(&[edge, far], &[]).unwrap();
    let top = got.iter().map(|q| q.z).fold(0.0, f64::max);
    assert!((top - 0.2963).abs() < 1e-3, "{top}");
}

/// From a flat face the loft and the network with straight curves across are flat, whatever the
/// part cut away does: bent past a double knot, or running up from a crease at a triple one.
#[test]
fn a_flat_face_is_left_flat() {
    let bent = [0.0, 0.0, 0.0, 0.0, 5.0, 5.0];
    let creased = [0.0, 0.0, 0.0, 0.0, 3.0, 5.0, 5.0];
    for (times, along) in [(2, &bent[..]), (3, &creased[..])] {
        let beside = vec![0.0; times + 4];
        for lie in LIES {
            let s = sheet(times, along, &beside, lie);
            let b = trimmed(
                &s,
                lie,
                &[[0.0, 0.0], [1.0, 0.0], [1.0, 2.0], [0.0, 2.0]],
                &[],
            );
            for order in [EndOrder::G1, EndOrder::G2] {
                let edge = held(&b, p(10.0, 10.0, 0.0), order);
                let far = line(p(lie.x(30.0), 0.0, 0.0), p(lie.x(30.0), 20.0, 0.0));
                let over = |y: f64| line(p(10.0, y, 0.0), p(lie.x(30.0), y, 0.0));
                for w in [vec![], vec![over(0.0), over(20.0)]] {
                    let got = made(&[edge.clone(), far.clone()], &w);
                    let got = got.unwrap_or_else(|e| panic!("{times} {lie:?} {order:?}: {e:?}"));
                    let most = off(&got, lie, |_| 0.0);
                    let across = w.len();
                    assert!(most < 1e-9, "{times} {lie:?} {order:?} {across}: {most}");
                }
            }
        }
    }
}

/// The bent side of the same knot, kept, is still followed: its curvature is 0.3.
#[test]
fn the_part_past_the_knot_keeps_its_curvature() {
    let along = [0.0, 0.0, 0.0, 0.0, 5.0, 5.0];
    for lie in LIES {
        let s = sheet(2, &along, &FLAT, lie);
        let b = trimmed(
            &s,
            lie,
            &[[1.0, 0.0], [2.0, 0.0], [2.0, 2.0], [1.0, 2.0]],
            &[],
        );
        let edge = held(&b, p(10.0, 10.0, 0.0), EndOrder::G2);
        let far = line(p(lie.x(-10.0), 0.0, 0.0), p(lie.x(-10.0), 20.0, 0.0));
        let got = made(&[edge, far], &[]).unwrap();
        let most = off(&got, lie, |x| 0.3 * x * x * (1.0 + x / 20.0) / 2.0);
        assert!(most < 1e-5, "{lie:?}: {most}");
    }
}

/// An edge aslant that only ends on the knot has its face on one side of it, at that end too.
#[test]
fn an_edge_that_ends_at_the_knot_reads_its_face() {
    let bent = [0.0, 0.0, 0.0, 0.0, 5.0, 5.0];
    for lie in LIES {
        let s = sheet(2, &bent, &FLAT, lie);
        // the lower right edge runs up to the knot x = 10 at y = 5
        let b = trimmed(&s, lie, &[[0.0, 0.0], [1.0, 0.5], [0.0, 1.5]], &[]);
        for order in [EndOrder::G1, EndOrder::G2] {
            let edge = held(&b, p(lie.x(5.0), 2.5, 0.0), order);
            let far = line(p(lie.x(5.0), -20.0, 0.0), p(lie.x(15.0), -15.0, 0.0));
            let got = made(&[edge, far], &[]);
            let got = got.unwrap_or_else(|e| panic!("{lie:?} {order:?}: {e:?}"));
            let most = off(&got, lie, |_| 0.0);
            assert!(most < 1e-9, "{lie:?} {order:?}: {most}");
        }
    }
}

/// An edge along the knot `y = 10` that crosses the knot `x = 10`: the face lies on both sides of
/// the second and on one of the first. What is cut away past the first does not count, and both
/// pieces along the edge do.
#[test]
fn an_edge_that_crosses_a_knot_reads_both_its_pieces() {
    // bent past x = 10, and in y curved by 0.01 up to y = 10
    let along = [0.0, 0.0, 0.0, 0.0, 0.5, 1.5];
    let kept = [0.5, 0.5 / 3.0, 0.0, 0.0];
    for lie in LIES {
        let got = [[5.0, 5.0], [0.5 / 3.0, 0.5]].map(|past| {
            let s = sheet(2, &along, &[&kept[..], &past].concat(), lie);
            let b = trimmed(
                &s,
                lie,
                &[[0.0, 0.0], [2.0, 0.0], [2.0, 1.0], [0.0, 1.0]],
                &[],
            );
            let middle = s.point(Point2::from_array(lie.uv([1.0, 1.0])));
            let edge = held(&b, middle, EndOrder::G2);
            let far = line(p(lie.x(0.0), 30.0, 0.0), p(lie.x(20.0), 30.0, 0.0));
            made(&[edge, far], &[]).unwrap()
        });
        // over the flat piece the section is the closed form
        let mut flat = 0;
        for q in got[0].iter().filter(|q| lie.x(q.x) < 9.0) {
            let y = q.y - 10.0;
            let z = 0.01 * y * y * (1.0 - y / 20.0) / 2.0;
            assert!((q.z - z).abs() < 1e-3, "{lie:?} {q:?}: {z}");
            flat += 1;
        }
        assert!(flat > 100, "{flat}");
        let apart = |(a, b): (&Point3, &Point3)| a.distance(*b);
        let most = got[0].iter().zip(&got[1]).map(apart).fold(0.0, f64::max);
        assert!(most < 1e-9, "{lie:?}: {most}");
    }
}

/// A sheet with a square hole along four knots of its surface, filled G1 to G3: what the surface
/// did in the hole, gone, changes nothing. The ring is `z = 0.005 x^2`; in the hole the surface is
/// the same or carries a bump, which at double knots changes the curvature on the hole's edges and
/// at triple ones the tangent plane too.
#[test]
fn a_fill_takes_the_ring_s_shape_and_not_the_lost_part_s() {
    for times in [2, 3] {
        // one more knot, in the hole, so that poles of its own shape it
        let inner = [&vec![1.0; times][..], &[1.5], &vec![2.0; times]].concat();
        let knots = cubic(&inner, 3.0);
        let flat = knots.knots();
        let n = knots.point_count();
        let three = |i: usize| [flat[i + 1], flat[i + 2], flat[i + 3]];
        // the poles that no piece of the ring reads
        let own = |i: usize| {
            if times == 2 {
                i == 4
            } else {
                (4..=6).contains(&i)
            }
        };
        let sheet = |bump: f64| {
            let mut points = Vec::new();
            for i in 0..n {
                for j in 0..n {
                    let ([a, b, c], [d, e, f]) = (three(i), three(j));
                    let square = 100.0 * (a * b + b * c + c * a) / 3.0;
                    let up = if own(i) && own(j) { bump } else { 0.0 };
                    let (x, y) = ((a + b + c) / 0.3, (d + e + f) / 0.3);
                    points.push([x, y, 0.005 * square + up]);
                }
            }
            let net = Net::new(n, n, points).unwrap();
            let s = NurbsSurface::new(knots.clone(), knots.clone(), net, None).unwrap();
            Surface::Nurbs(Arc::new(s))
        };
        for order in [Continuity::G1, Continuity::G2, Continuity::G3] {
            let fills = [0.0, 4.0].map(|bump| {
                let lie = LIES[0];
                let b = trimmed(
                    &sheet(bump),
                    lie,
                    &[[0.0, 0.0], [3.0, 0.0], [3.0, 3.0], [0.0, 3.0]],
                    &[[1.0, 1.0], [1.0, 2.0], [2.0, 2.0], [2.0, 1.0]],
                );
                let edges = [(10.0, 15.0), (15.0, 10.0), (20.0, 15.0), (15.0, 20.0)]
                    .map(|(x, y)| edge_at(&b, p(x, y, 0.005 * x * x)));
                let got = with_cx(|cx| patch_loop(&b, &edges, order, &[], 0.0, cx));
                let got = got.unwrap_or_else(|e| panic!("{times} {order:?} {bump}: {e:?}"));
                let hole = &got.holes[0];
                let points: Vec<Point3> = hole
                    .faces
                    .iter()
                    .flat_map(|f| grid(&got.done.body, *f))
                    .collect();
                (points, hole.joins.len())
            });
            let [(same, joins), (bumped, bumped_joins)] = fills;
            assert_eq!((same.len(), joins), (bumped.len(), bumped_joins));
            let ring = |q: &Point3| (q.z - 0.005 * q.x * q.x).abs();
            let most = bumped.iter().map(ring).fold(0.0, f64::max);
            let apart = |(a, b): (&Point3, &Point3)| a.distance(*b);
            let moved = same.iter().zip(&bumped).map(apart).fold(0.0, f64::max);
            assert!(moved < 1e-9, "{times} {order:?}: {moved}");
            // the fill is not held to the ring's parabola between its rims, only near it
            assert!(most < 0.1, "{times} {order:?}: {most}");
        }
    }
}

/// A curve across that runs on straight from a face that bends there is refused, naming the
/// curve: the held bend is the face's, not that of the flat part past its end.
#[test]
fn a_curve_across_that_bends_unlike_the_face_is_still_refused() {
    let kept = [0.5, 0.5 / 3.0, 0.0, 0.0, 5.0, 5.0];
    let lie = LIES[0];
    let s = sheet(2, &kept, &FLAT, lie);
    let b = trimmed(
        &s,
        lie,
        &[[0.0, 0.0], [1.0, 0.0], [1.0, 2.0], [0.0, 2.0]],
        &[],
    );
    let edge = held(&b, p(10.0, 10.0, 0.0), EndOrder::G2);
    let far = line(p(30.0, 0.0, 0.0), p(30.0, 20.0, 0.0));
    let over = |y: f64| line(p(10.0, y, 0.0), p(30.0, y, 0.0));
    let no = made(&[edge, far], &[over(0.0), over(20.0)]).unwrap_err();
    let BridgeError::Patch(PatchError::Refused(cause)) = no else {
        panic!("{no:?}")
    };
    assert!(
        matches!(cause, scx_make::PatchRefusal::CrossCurvature { .. }),
        "{cause:?}"
    );
}

/// A flat triangle of a net that goes on as a wall, under a slanting edge that ends on the knot, held by
/// a loft and a network: flat whether the wall past the knot is one parameter long or a million.
#[test]
fn the_length_of_the_lost_strip_changes_nothing() {
    for far in [1.0, 1_048_576.0] {
        for swap in [false, true] {
            let u = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0 + far, 1.0 + far]).unwrap();
            let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            let at = |i: usize, j: usize| {
                let [x, z] = [[0.0, 0.0], [2048.0, 0.0], [2048.0, 1.0]][i];
                [x, 2048.0 * j as f64, z]
            };
            let s = if swap {
                let points = (0..2).flat_map(|j| (0..3).map(move |i| at(i, j))).collect();
                NurbsSurface::new(v, u, Net::new(2, 3, points).unwrap(), None)
            } else {
                let points = (0..3).flat_map(|i| (0..2).map(move |j| at(i, j))).collect();
                NurbsSurface::new(u, v, Net::new(3, 2, points).unwrap(), None)
            };
            let s = Surface::Nurbs(Arc::new(s.unwrap()));
            let kept = if swap {
                [[1.0, 1.0], [0.0, 1.0], [0.0, 0.0]]
            } else {
                [[1.0, 1.0], [0.0, 0.0], [1.0, 0.0]]
            }
            .map(Point2::from_array);
            let lines = (0..3)
                .map(|i| Segment::line(kept[i], kept[(i + 1) % 3]))
                .collect();
            let r = Region::new(lines, Vec::new(), Document::default().resolution()).unwrap();
            let b = with_cx(|cx| face(&s, &Bound::Region(r), cx)).unwrap().body;
            let far_line = line(p(-500.0, 500.0, 0.0), p(1548.0, 2548.0, 0.0));
            let w = [
                line(p(0.0, 0.0, 0.0), p(-500.0, 500.0, 0.0)),
                line(p(2048.0, 2048.0, 0.0), p(1548.0, 2548.0, 0.0)),
            ];
            for order in [EndOrder::G1, EndOrder::G2] {
                let edge = held(&b, p(1024.0, 1024.0, 0.0), order);
                for w in [&[][..], &w] {
                    let got = made(&[edge.clone(), far_line.clone()], w);
                    let got = got.unwrap_or_else(|e| panic!("{far} {swap} {order:?}: {e:?}"));
                    let most = got.iter().map(|q| q.z.abs()).fold(0.0, f64::max);
                    assert!(most < 1e-9, "{far} {swap} {order:?} {}: {most}", w.len());
                }
            }
        }
    }
}
