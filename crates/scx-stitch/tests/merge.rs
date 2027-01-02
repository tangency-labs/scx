// Written for solidcorex. Apache-2.0.
//! [`merge_faces`] and [`join_lines`] on solids built face by face, so that each piece of a wall has the surface the
//! test gives it; and [`join_touching`] on such solids side by side in one body.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

mod common;

use std::collections::BTreeMap;
use std::sync::Arc;

use common::vol;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeId, EdgeShape, Entity, FaceId, FaceRecord, RegionId,
    ShellRecord, UseGeom, VertexId, VertexRecord, Why,
};
use scx_check::{Contacts, contract};
use scx_curve::{Circle, Circle2, Curve, Curve2, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Owed, Proofs};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_stitch::{
    MergeLeft, Merged, NotOneLine, NotOneSurface, StitchError, join_lines, join_touching,
    merge_faces,
};
use scx_surface::{Cone, Cylinder, Extrusion, Offset, Plane, Procedural, Sphere, Surface, Torus};
use scx_testkit::bodies::made;

/// A face by its corners, anticlockwise from outside, and its surface: the plane through its first two corners and its
/// last where none is given.
type Ring<'a> = (&'a [usize], Option<Surface>);

struct Built {
    body: Brep,
    faces: Vec<FaceId>,
    vertices: Vec<VertexId>,
    edges: BTreeMap<(usize, usize), EdgeId>,
}

/// The solid over `points` with the faces `rings`. An edge runs from its lower corner to its higher, straight or on the
/// curve `bent` gives for the two.
fn solid(
    points: &[[f64; 3]],
    rings: &[Ring<'_>],
    bent: impl Fn(usize, usize) -> Option<(Curve, [f64; 2])>,
) -> Built {
    let doc = Document::default();
    let mut d = Draft::new();
    let outside = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let region = d.add_region(true).unwrap();
    let inside = d.add_shell(ShellRecord::new(region)).unwrap();
    let p: Vec<Point3> = points.iter().map(|&p| Point3::from_array(p)).collect();
    let vertices: Vec<VertexId> = p
        .iter()
        .map(|&p| d.add_vertex(VertexRecord::new(p)).unwrap())
        .collect();
    let mut edges: BTreeMap<(usize, usize), EdgeId> = BTreeMap::new();
    let mut faces = Vec::new();
    for (ring, surface) in rings {
        let mut uses = Vec::new();
        for (&a, &b) in ring.iter().zip(ring.iter().cycle().skip(1)) {
            let (lo, hi) = (a.min(b), a.max(b));
            let edge = *edges.entry((lo, hi)).or_insert_with(|| {
                let straight = || {
                    let line = Line::new(p[lo], p[hi] - p[lo]).unwrap();
                    (Curve::Line(line), [0.0, 1.0])
                };
                let (curve, [from, to]) = bent(lo, hi).unwrap_or_else(straight);
                let interval = Extent1d::new(from, to).unwrap();
                let shape = EdgeShape::Curve { curve, interval };
                d.add_edge(EdgeGeom::new(shape, [vertices[lo], vertices[hi]]))
                    .unwrap()
            });
            let sense = if a < b {
                Sense::Forward
            } else {
                Sense::Reversed
            };
            uses.push((edge, sense));
        }
        let surface = surface.clone().unwrap_or_else(|| {
            let o = p[ring[0]];
            let (x, y) = (p[ring[1]] - o, p[ring[ring.len() - 1]] - o);
            Surface::Plane(Plane::new(Frame::new(o, x.cross(y), x).unwrap()))
        });
        let loops = d.exact_loops(&surface, &[uses], &doc).unwrap();
        let face = FaceRecord::new(surface, [outside, inside], loops);
        faces.push(d.add_face(face).unwrap());
    }
    Built {
        body: d.finish(&doc).map_err(|u| u.cause).unwrap().0,
        faces,
        vertices,
        edges,
    }
}

/// The plane z = 1 with its frame's origin at `x` and its X turned by `turn` from the x axis.
fn turned(x: f64, turn: f64) -> Surface {
    let along = Vec3::new(fmath::cos(turn), fmath::sin(turn), 0.0);
    let at = Frame::new(Point3::new(x, 0.0, 1.0), Vec3::Z, along).unwrap();
    Surface::Plane(Plane::new(at))
}

/// The plane z = 1 + `z` + `slope` x with its frame's origin at `x`.
fn leaning(z: f64, slope: f64, x: f64) -> Surface {
    let origin = Point3::new(x, 0.0, 1.0 + z + slope * x);
    let at = Frame::new(origin, Vec3::new(-slope, 0.0, 1.0), Vec3::X).unwrap();
    Surface::Plane(Plane::new(at))
}

fn level(x: f64) -> Surface {
    turned(x, 0.0)
}

/// A block 1 deep and 1 high, its top in pieces of a unit along x: the first faces, one on each of `tops`, or on the
/// plane through its own corners. The top's corners at x = k are `rise[k]` above z = 1.
fn bar<const N: usize>(tops: [Option<Surface>; N], rise: &[f64]) -> Built {
    let mut points: Vec<[f64; 3]> = Vec::new();
    for k in 0..=N {
        let z = 1.0 + rise.get(k).copied().unwrap_or(0.0);
        points.extend([[k as f64, 0.0, z], [k as f64, 1.0, z]]);
    }
    let (end, low) = (2 * N, 2 * N + 2);
    let long = N as f64;
    points.extend([[0.0, 0.0, 0.0], [long, 0.0, 0.0]]);
    points.extend([[long, 1.0, 0.0], [0.0, 1.0, 0.0]]);
    let pieces: Vec<[usize; 4]> = (0..N)
        .map(|k| [2 * k, 2 * k + 2, 2 * k + 3, 2 * k + 1])
        .collect();
    let front: Vec<usize> = [low, low + 1]
        .into_iter()
        .chain((0..=N).rev().map(|k| 2 * k))
        .collect();
    let back: Vec<usize> = [low + 2, low + 3]
        .into_iter()
        .chain((0..=N).map(|k| 2 * k + 1))
        .collect();
    let mut rings: Vec<Ring<'_>> = pieces.iter().zip(tops).map(|(c, s)| (&c[..], s)).collect();
    let ends = [[low + 3, low, 0, 1], [low + 1, low + 2, end + 1, end]];
    let bottom = [low, low + 3, low + 2, low + 1];
    rings.extend([(&front[..], None), (&back[..], None)]);
    rings.extend(ends.iter().map(|c| (&c[..], None)));
    rings.push((&bottom, None));
    solid(&points, &rings, |_, _| None)
}

/// [`bar`] of three pieces, the top's end at x = 3 raised by `rise`, which the third piece takes up.
fn block(tops: [Option<Surface>; 3], rise: f64) -> Built {
    bar(tops, &[0.0, 0.0, 0.0, rise])
}

fn run<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    run_under(Settings::new(), f)
}

fn run_under<T>(settings: Settings, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let (doc, stop, mut scratch) = (Document::default(), Stop::new(), Scratch::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn merged(b: &Built, faces: &[FaceId]) -> Merged {
    run(|cx| merge_faces(&b.body, faces, cx)).unwrap()
}

/// `m` has so many faces and edges, and `volume`.
fn assert_counts(m: &Merged, [faces, edges]: [usize; 2], volume: f64, what: &str) {
    let b = &m.done.body;
    assert_eq!([b.faces().len(), b.edges().len()], [faces, edges], "{what}");
    let v = vol(b);
    assert!((v - volume).abs() <= 1e-9 * volume, "{what}: {v}");
}

/// Half the zone: as far as a merge may move a face or an edge.
fn approx() -> f64 {
    Document::default().resolution().approx().mm()
}

/// Which plane the pieces take depends on where the planes' frames lie. A piece on the very plane of its neighbour goes
/// with that one.
#[test]
fn pieces_of_one_plane_are_one_face_wherever_their_frames_lie() {
    for places in [
        [0.0, 0.0, 0.0],
        [0.0, 0.0, 1.0],
        [0.0, 0.0, -1.0],
        [1.0, 0.0, 0.0],
        [-1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, -1.0, 0.0],
        [0.0, -1.0, -2.0],
    ] {
        let b = block(places.map(|x| Some(level(x))), 0.0);
        let what = format!("{places:?}");
        let m = merged(&b, &b.faces);
        assert_counts(&m, [6, 12], 3.0, &what);
        assert!(m.report.left.is_empty(), "{what}: {:?}", m.report.left);
        assert_eq!(m.report.faces.len(), 2, "{what}");
        // the frames turned as well
        let turn = [0.7, 0.0, -2.0];
        let b = block([0, 1, 2].map(|i| Some(turned(places[i], turn[i]))), 0.0);
        assert_counts(&merged(&b, &b.faces), [6, 12], 3.0, &what);
        let b = block(places.map(|x| Some(level(x))), 0.0);
        // the walls not asked for, so that the top's rim stays in pieces
        let m = merged(&b, &b.faces[..3]);
        assert_counts(&m, [6, 16], 3.0, &what);
    }
}

/// The net of the degrees and knots `u` and `v` through the rows `points`, a row for each point along u.
fn spline<const N: usize>(
    u: (usize, &[f64]),
    v: (usize, &[f64]),
    points: &[[[f64; 3]; N]],
) -> Surface {
    let knots = |(degree, knots): (usize, &[f64])| KnotVector::new(degree, knots.to_vec()).unwrap();
    let points = Net::new(points.len(), N, points.concat()).unwrap();
    Surface::Nurbs(Arc::new(
        NurbsSurface::new(knots(u), knots(v), points, None).unwrap(),
    ))
}

/// The flat net over x in `span` and y in 0..1 at z = 1.
fn net([from, to]: [f64; 2]) -> Surface {
    let points = [from, to].map(|x| [[x, 0.0, 1.0], [x, 1.0, 1.0]]);
    spline(
        (1, &[from, from, to, to]),
        (1, &[0.0, 0.0, 1.0, 1.0]),
        &points,
    )
}

/// The same `up` above z = 1 and over 0..1 both ways, its first corner `turn` corners on from the one at the
/// least x and y. Its normal points up all the same.
fn ruled([from, to]: [f64; 2], up: f64, turn: usize) -> Surface {
    let round = [[from, 0.0], [to, 0.0], [to, 1.0], [from, 1.0]];
    let [a, b, c, d] = [0, 1, 2, 3].map(|k| {
        let [x, y] = round[(turn + k) % 4];
        [x, y, 1.0 + up]
    });
    let unit = [0.0, 0.0, 1.0, 1.0];
    spline((1, &unit), (1, &unit), &[[a, d], [b, c]])
}

/// The net over x in 0..3 and y in 0..1 that is flat at z = 1 outside x in 1..2. There it rises by `bulge` at
/// x = 4/3, falls by as much at x = 5/3, and is on z = 1 in the middle and along the sides.
fn wavy(bulge: f64) -> Surface {
    let u = [0.0, 0.0, 0.0, 1.0, 1.25, 1.5, 1.75, 2.0, 3.0, 3.0, 3.0];
    let along = [0.0, 0.5, 1.125, 1.375, 1.625, 1.875, 2.5, 3.0];
    // a raised point gives a third of its height
    let up = [0.0, 0.0, 0.0, 3.0, -3.0, 0.0, 0.0, 0.0].map(|k| k * bulge);
    let row =
        |i: usize| [(0.0, 0.0), (0.5, up[i]), (1.0, 0.0)].map(|(y, z)| [along[i], y, 1.0 + z]);
    let points: Vec<[[f64; 3]; 3]> = (0..along.len()).map(row).collect();
    spline((2, &u), (2, &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0]), &points)
}

/// A net ends, so the first piece's is grown over the pieces that go onto it. Every piece that was on it takes the
/// grown one.
#[test]
fn pieces_of_nets_that_run_on_from_each_other_are_one_face() {
    let [long, short] = [net([0.0, 2.0]), net([2.0, 3.0])];
    let [first, rest] = [net([0.0, 1.0]), net([1.0, 3.0])];
    let whole = net([0.0, 3.0]);
    for (tops, moved) in [
        ([&long, &long, &short], vec![2]),
        ([&first, &rest, &rest], vec![1, 2]),
        ([&whole, &whole, &whole], vec![]),
    ] {
        let b = block(tops.map(|s| Some(s.clone())), 0.0);
        let m = merged(&b, &b.faces);
        let what = format!("{moved:?} moved: {:?}", m.report.left);
        assert_eq!(m.done.body.faces().len(), 6, "{what}");
        assert!((vol(&m.done.body) - 3.0).abs() < 1e-9, "{what}");
        let covered: Vec<FaceId> = m.report.covered.iter().map(|c| c.face).collect();
        let want: Vec<FaceId> = moved.iter().map(|&i: &usize| b.faces[i]).collect();
        assert_eq!(covered, want);
    }
}

/// The whole body is checked in full.
fn assert_clean(b: &Brep, what: &str) {
    run(|cx| contract(b, cx, Contacts::Refused)).unwrap_or_else(|e| panic!("{what}: {e:?}"));
}

/// The faces `m` moved onto another's surface by the drop grid, in order of their ids.
fn covered(m: &Merged) -> Vec<FaceId> {
    let mut faces: Vec<FaceId> = m.report.covered.iter().map(|c| c.face).collect();
    faces.sort_unstable();
    faces
}

/// A piece of the top on a flat net is one with the pieces on planes beside it, wherever it is among them and
/// however its net runs. The plane is the top's.
#[test]
fn a_flat_net_beside_a_plane_is_one_face_with_it() {
    for nets in [&[0][..], &[1], &[2], &[0, 1], &[0, 2], &[1, 2]] {
        for turn in 0..4 {
            let tops = [0, 1, 2].map(|i| {
                let x = i as f64;
                let on = nets.contains(&i);
                // the planes' frames are not one either
                Some(if on {
                    ruled([x, x + 1.0], 0.0, turn)
                } else {
                    level(-x)
                })
            });
            let b = block(tops, 0.0);
            let m = merged(&b, &b.faces);
            let what = format!("nets {nets:?} turned {turn}: {:?}", m.report.left);
            assert_counts(&m, [6, 12], 3.0, &what);
            assert_clean(&m.done.body, &what);
            assert!(m.report.left.is_empty(), "{what}");
            let moved: Vec<FaceId> = nets.iter().map(|&i| b.faces[i]).collect();
            assert_eq!(covered(&m), moved, "{what}");
            for c in &m.report.covered {
                assert!(c.max.mm() < 1e-12, "{what}: {c:?}");
                assert_eq!(c.basis.owed(), Some(Owed::SurfaceCover), "{what}");
            }
            let flat = |f: scx_brep::Face<'_>| matches!(f.surface(), Surface::Plane(_));
            assert!(m.done.body.faces().all(flat), "{what}");
        }
    }
}

/// A net that stands off the plane by less than the resolution between its sides goes onto it, and the report says
/// how far off it is at most: no less than its farthest point, which no sample hits. One that stands off by more
/// stays, and is named as apart.
#[test]
fn a_wavy_net_beside_planes_is_merged_within_the_resolution_and_named_past_it() {
    let top = |bulge: f64| block([Some(level(0.0)), Some(wavy(bulge)), Some(level(0.0))], 0.0);
    let bulge = 0.7 * approx();
    let b = top(bulge);
    let m = merged(&b, &b.faces);
    let what = format!("{:?}", m.report);
    assert_counts(&m, [6, 12], 3.0, &what);
    assert_clean(&m.done.body, &what);
    assert!(m.report.left.is_empty(), "{what}");
    let [c] = m.report.covered[..] else {
        panic!("{what}");
    };
    assert_eq!(c.face, b.faces[1]);
    assert!((bulge..=approx()).contains(&c.max.mm()), "{what}");
    assert_eq!(c.basis.owed(), Some(Owed::SurfaceCover));

    let b = top(10.0 * approx());
    let m = merged(&b, &b.faces);
    let what = format!("{:?}", m.report);
    assert_counts(&m, [8, 18], 3.0, &what);
    assert!(m.report.covered.is_empty(), "{what}");
    assert_eq!(apart(&m), [b.edges[&(2, 3)], b.edges[&(4, 5)]], "{what}");
    let far = |l: &MergeLeft| match l {
        MergeLeft::Surfaces {
            why: NotOneSurface::Apart(d),
            ..
        } => d.mm() > approx(),
        _ => false,
    };
    assert!(m.report.left.iter().all(far), "{what}");
}

/// The net over x in 0..3 and y in 0..1 that is flat at z = `level` but for one point over x in 1.05..1.2, which
/// stands `rise` higher with the weight `weight`. With equal weights the net is highest at x = 1.125, by half of
/// three quarters of `rise`. Its sides are flat, and with `inner` it is flat up to y = 0 and y = 1 with its slope.
fn spike(level: f64, rise: f64, weight: f64, inner: bool) -> Surface {
    let u = [0.0, 0.0, 0.0, 1.0, 1.05, 1.1, 1.15, 1.2, 2.0, 3.0, 3.0, 3.0];
    let v: &[f64] = if inner {
        &[0.0, 0.0, 0.0, 0.25, 0.75, 1.0, 1.0, 1.0]
    } else {
        &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0]
    };
    let (rows, columns) = (u.len() - 3, v.len() - 3);
    let raised = (4, columns / 2);
    let (mut points, mut weights) = (Vec::new(), Vec::new());
    for i in 0..rows {
        for j in 0..columns {
            let here = (i, j) == raised;
            let z = if here { level + rise } else { level };
            points.push([
                f64::midpoint(u[i + 1], u[i + 2]),
                f64::midpoint(v[j + 1], v[j + 2]),
                z,
            ]);
            weights.push(if here { weight } else { 1.0 });
        }
    }
    let weights = (weight != 1.0).then(|| Net::new(rows, columns, weights).unwrap());
    let knots = |k: &[f64]| KnotVector::new(2, k.to_vec()).unwrap();
    let points = Net::new(rows, columns, points).unwrap();
    let net = NurbsSurface::new(knots(&u), knots(v), points, weights).unwrap();
    Surface::Nurbs(Arc::new(net))
}

/// The body of [`spike`]'s offset by `up` in place of the top's middle piece, on a level that brings it to z = 1.
fn with_offset_spike(rise: f64, up: f64) -> Built {
    let mut b = block([0.0; 3].map(|x| Some(level(x))), 0.0);
    let over = Extent2d::from_bounds(0.0, 0.0, 3.0, 1.0).unwrap();
    let (by, aim) = (Length::from_mm(up), approx() / 10.0);
    let (budget, stop) = (&mut Budget::unlimited(), Stop::new());
    let low = spike(1.0 - up, rise, 1.0, true);
    let moved = Offset::new(low, by, over, aim, budget, &stop).unwrap();
    let moved = Surface::Procedural(Arc::new(Procedural::new(moved).unwrap()));
    let doc = Document::default();
    let mut d = b.body.edit();
    d.edit_face(b.faces[1], |rec| rec.surface = moved);
    d.write_pcurves_fitting(b.faces[1], &doc, Proofs::Prove, budget, &stop)
        .unwrap();
    b.body = d.finish(&doc).map_err(|u| u.cause).unwrap().0;
    b
}

/// A net of short spans may rise between the samples and come back to the plane. Past the resolution it stays, with
/// what it adds to the volume, whatever the order of the faces; and the planes on its two sides do not become one by
/// way of it. So does a rational net, and a procedural surface.
#[test]
fn a_net_that_rises_between_the_samples_stays_beside_planes() {
    let top = |rise, weight| {
        let middle = spike(1.0, rise, weight, false);
        block([Some(level(0.0)), Some(middle), Some(level(-1.0))], 0.0)
    };
    for rise in [1e-4, 1e-3, 1e-2] {
        for (kind, b) in [
            ("net", top(rise, 1.0)),
            ("rational net", top(rise, 2.0)),
            ("offset", with_offset_spike(rise, 0.25)),
        ] {
            let whole = vol(&b.body);
            assert!(whole - 3.0 > rise / 200.0, "{kind} {rise}: {whole}");
            if kind == "net" {
                assert!((whole - 3.0 - rise / 60.0).abs() < 1e-9, "{rise}: {whole}");
            }
            let back: Vec<FaceId> = b.faces.iter().rev().copied().collect();
            for (off, faces) in [(false, &b.faces), (false, &back), (true, &b.faces)] {
                let settings = Settings::new().with_geometry_promotion_disabled(off);
                let m = run_under(settings, |cx| merge_faces(&b.body, faces, cx)).unwrap();
                let what = format!("{kind} {rise}, off: {off}: {:?}", m.report);
                assert_counts(&m, [8, 18], whole, &what);
                assert_clean(&m.done.body, &what);
                assert!(m.report.covered.is_empty(), "{what}");
                let named = [b.edges[&(2, 3)], b.edges[&(4, 5)]];
                assert_eq!(apart(&m), if off { &[][..] } else { &named }, "{what}");
            }
        }
    }
}

/// The same three surfaces within the resolution are one face with the planes, and the report's distance is no less
/// than the height of the rise, which the samples do not see.
#[test]
fn a_rise_between_the_samples_within_the_resolution_is_merged_and_bounded() {
    let rise = approx();
    let net = |weight| block([None, Some(spike(1.0, rise, weight, false)), None], 0.0);
    // the highest point: the blending functions' product is 3/8 there, and 1/2 on the net of more spans across
    for (kind, b, high) in [
        ("net", net(1.0), 0.375),
        ("rational net", net(2.0), 0.75 / 1.375),
        ("offset", with_offset_spike(rise, 0.25), 0.5),
    ] {
        let m = merged(&b, &b.faces);
        let what = format!("{kind}: {:?}", m.report);
        assert_counts(&m, [6, 12], 3.0, &what);
        assert_clean(&m.done.body, &what);
        assert_eq!(covered(&m), [b.faces[1]], "{what}");
        let far = m.report.covered[0].max.mm();
        assert!((high * rise..=approx()).contains(&far), "{what}");
    }
}

/// The net over y in 0..1 whose last span in u, 2^-17 wide, ends a little short of x = 2. Along y = 1/2 it rises there
/// by `rise` t^2 (1 - t)^2, t from 0 at that span's start to 1 at x = 2, so its continuation is back at z = 1 there,
/// with its slope. `mirrored` is the same about x = 3/2, its first span the short one. With the net, where it is highest.
fn short_of_its_end(rise: f64, mirrored: bool) -> (Surface, Point2) {
    let (long, r) = (1.0 / 131_072.0, 1.0 / 16.0);
    let start = 2.0 - long;
    let end = start + r * long;
    let mut u = [[0.0; 5].as_slice(), &[start; 3], &[end; 5]].concat();
    let up = [
        r * r / 6.0,
        r * r * (1.0 - r) / 2.0,
        r * r * (1.0 - r) * (1.0 - r),
    ];
    let up: Vec<f64> = [0.0; 5].into_iter().chain(up).collect();
    let row = |i: usize| {
        let x = u[i + 1..i + 5].iter().sum::<f64>() / 4.0;
        [(0.0, 0.0), (0.5, 2.0 * rise * up[i]), (1.0, 0.0)].map(|(y, z)| [x, y, 1.0 + z])
    };
    let mut points: Vec<[[f64; 3]; 3]> = (0..up.len()).map(row).collect();
    let mut top = start + long / 2.0;
    if mirrored {
        u = u.iter().rev().map(|k| 3.0 - k).collect();
        points.reverse();
        for p in points.iter_mut().flatten() {
            p[0] = 3.0 - p[0];
        }
        top = 3.0 - top;
    }
    let v = [0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
    (spline((4, &u), (2, &v), &points), Point2::new(top, 0.5))
}

/// A face may run on past the open end of its net. What rises on that stretch counts as the rest of the face does, and
/// so for the distance the report gives: the net stays, where a flat one is merged.
#[test]
fn a_net_that_rises_past_its_open_end_stays_beside_a_plane() {
    let flat = || {
        block(
            [Some(level(0.0)), Some(net([1.0, 2.0])), Some(level(0.0))],
            0.0,
        )
    };
    for (rise, mirrored) in [1.0 / 2048.0, 1.0 / 8192.0, 0.0]
        .into_iter()
        .flat_map(|rise| [(rise, false), (rise, true)])
    {
        let (surface, top) = short_of_its_end(rise, mirrored);
        let high = surface.point(top).z - 1.0;
        assert!((high - rise / 16.0).abs() < 1e-10, "{rise}: {high}");
        assert!(rise == 0.0 || high > approx(), "{rise}: {high}");
        let mut b = flat();
        // the trim stays as it was: u is x on both nets
        let mut d = b.body.edit();
        d.edit_face(b.faces[1], |rec| rec.surface = surface);
        b.body = d
            .finish(&Document::default())
            .map_err(|u| u.cause)
            .unwrap()
            .0;
        assert_clean(&b.body, "before the merge");
        let whole = vol(&b.body);
        // the neighbour at the net's long end: past the short one the net would have to be grown
        let (beside, edge) = if mirrored { (2, (4, 5)) } else { (0, (2, 3)) };
        for picks in [[beside, 1], [1, beside]] {
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let faces = picks.map(|k| b.faces[k]);
                let settings = Settings::new().with_proofs(proofs);
                let m = run_under(settings, |cx| merge_faces(&b.body, &faces, cx)).unwrap();
                let what = format!("{rise}, {mirrored}, {picks:?}, {proofs:?}: {:?}", m.report);
                assert_clean(&m.done.body, &what);
                if rise == 0.0 {
                    assert_eq!(m.done.body.faces().len(), 7, "{what}");
                    assert_eq!(covered(&m), [b.faces[1]], "{what}");
                    assert!(m.report.covered[0].max.mm() <= approx(), "{what}");
                } else {
                    assert_counts(&m, [8, 18], whole, &what);
                    assert!(m.report.covered.is_empty(), "{what}");
                    assert_eq!(apart(&m), [b.edges[&edge]], "{what}");
                }
            }
        }
    }
}

/// Reading a net as the plane beside it is geometry promotion. With that off the net stays, and goes on merging
/// with the net beside it.
#[test]
fn a_flat_net_stays_beside_a_plane_with_geometry_promotion_off() {
    let tops = [
        ruled([0.0, 1.0], 0.0, 0),
        ruled([1.0, 2.0], 0.0, 0),
        level(0.0),
    ];
    let b = block(tops.map(Some), 0.0);
    let settings = Settings::new().with_geometry_promotion_disabled(true);
    let m = run_under(settings, |cx| merge_faces(&b.body, &b.faces, cx)).unwrap();
    assert_eq!(m.done.body.faces().len(), 7);
    assert!((vol(&m.done.body) - 3.0).abs() < 1e-9);
    assert!(m.done.body.edge(b.edges[&(4, 5)]).is_some());
    assert!(apart(&m).is_empty(), "{:?}", m.report.left);
    assert_eq!(covered(&m), [b.faces[1]]);
}

/// A piece whose surface faces into the block bounds the two sides the other way round from its neighbours. It is
/// no candidate, on a net as on a plane.
#[test]
fn a_piece_turned_over_stays_on_a_net_as_on_a_plane() {
    let down = Frame::new(Point3::new(1.0, 0.0, 1.0), -Vec3::Z, Vec3::X).unwrap();
    let unit = [0.0, 0.0, 1.0, 1.0];
    let points = [0.0, 1.0].map(|y| [[1.0, y, 1.0], [2.0, y, 1.0]]);
    let doc = Document::default();
    for over in [
        Surface::Plane(Plane::new(down)),
        spline((1, &unit), (1, &unit), &points),
    ] {
        let b = block([0.0; 3].map(|x| Some(level(x))), 0.0);
        let mut d = b.body.edit();
        d.edit_face(b.faces[1], |rec| {
            rec.surface = over.clone();
            rec.sides.reverse();
            for l in &mut rec.loops {
                l.uses.reverse();
                for u in &mut l.uses {
                    u.sense = u.sense.reversed();
                }
            }
        });
        d.write_pcurves(b.faces[1], &doc).unwrap();
        let body = d.finish(&doc).map_err(|u| u.cause).unwrap().0;
        let m = run(|cx| merge_faces(&body, &b.faces, cx)).unwrap();
        assert_counts(&m, [8, 18], 3.0, "turned over");
        assert!(m.report.left.is_empty(), "{:?}", m.report.left);
    }
}

/// A flat net that runs round a square and meets itself has a seam, which would be a slit in the plane. It stays,
/// and the planes round it are one face.
#[test]
fn a_flat_net_with_a_seam_stays_beside_planes() {
    // the corners in the order of the net's u, the one on the seam with the highest number: its edges run with u
    let round = [[1.0, -1.0], [1.0, 1.0], [-1.0, 1.0], [-1.0, -1.0]];
    let square = |half: f64, z: f64| round.map(|[x, y]| [half * x, half * y, z]);
    let points = [(1.0, 1.0), (0.75, 1.0), (1.2, 1.0), (1.2, 0.0)].map(|(half, z)| square(half, z));
    let points = points.concat();
    let rows: Vec<[[f64; 3]; 3]> = [3, 0, 1, 2, 3]
        .map(|k| [1.0, 0.875, 0.75].map(|half| square(half, 1.0)[k]))
        .to_vec();
    let ring = spline(
        (1, &[0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0]),
        (2, &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0]),
        &rows,
    );
    let sides = [[3, 0], [0, 1], [1, 2], [2, 3]];
    let tops = sides.map(|[a, b]| [8 + a, 8 + b, b, a]);
    let walls = sides.map(|[a, b]| [12 + a, 12 + b, 8 + b, 8 + a]);
    let mut rings: Vec<Ring<'_>> = vec![
        (&[3, 0, 1, 2, 3, 7, 6, 5, 4, 7], Some(ring)),
        (&[7, 4, 5, 6], None),
        (&[12, 15, 14, 13], None),
    ];
    rings.extend(tops.iter().chain(&walls).map(|c| (&c[..], None)));
    let b = solid(&points, &rings, |lo, hi| {
        // the edge back to the seam has the net's own parameter, as its end is at 0 and at 4
        let [p, q] = [lo, hi].map(|k| Point3::from_array(points[k]));
        let line = || Line::new(p - (q - p) * 3.0, q - p).unwrap();
        [(2, 3), (6, 7)]
            .contains(&(lo, hi))
            .then(|| (Curve::Line(line()), [3.0, 4.0]))
    });
    let m = merged(&b, &b.faces);
    let what = format!("{:?}", m.report);
    // the net, the square in it, the plane round it, four walls and the bottom
    assert_eq!(m.done.body.faces().len(), 8, "{what}");
    let why = NotOneSurface::SeamOrPole(b.edges[&(3, 7)]);
    for rim in [(0, 3), (0, 1), (1, 2), (2, 3)] {
        let edge = b.edges[&rim];
        let left = MergeLeft::Surfaces { edge, why };
        assert!(m.report.left.contains(&left), "{rim:?}: {what}");
    }
}

/// The quarter of the cylinder of radius 1 about z over a height of 3, its round wall in three pieces of a unit: faces
/// 0 to 2, their cylinders' frames at the heights `places` and turned by `turn`.
fn column(places: [f64; 3], turn: [f64; 3]) -> Built {
    let one = Length::from_mm(1.0);
    let walls = [0, 1, 2].map(|i| {
        let wall = Cylinder::new(upright(places[i], turn[i]), one, Sense::Forward).unwrap();
        Surface::Cylinder(wall)
    });
    quarter(walls, [0.0, 1.0, 2.0, 3.0].map(|z| [1.0, z]), None)
}

/// The frame on the z axis at the height `z`, its X turned by `turn` from the x axis.
fn upright(z: f64, turn: f64) -> Frame {
    let along = Vec3::new(fmath::cos(turn), fmath::sin(turn), 0.0);
    Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, along).unwrap()
}

/// The quarter about z between the x and the y axis, its round wall in three pieces on `walls`: faces 0 to 2, between
/// rims of the radii and heights `rims`. From rim to rim the wall is straight, or runs on circles of radius 1 whose
/// centres are `tube` off the axis at z = 0.
fn quarter(walls: [Surface; 3], rims: [[f64; 2]; 4], tube: Option<f64>) -> Built {
    let [a, b, c] = walls.map(Some);
    let mut points: Vec<[f64; 3]> = Vec::new();
    for [r, z] in rims {
        points.extend([[r, 0.0, z], [0.0, r, z]]);
    }
    points.extend([[0.0, 0.0, rims[0][1]], [0.0, 0.0, rims[3][1]]]);
    let rings: [Ring<'_>; 7] = [
        (&[0, 1, 3, 2], a),
        (&[2, 3, 5, 4], b),
        (&[4, 5, 7, 6], c),
        (&[8, 0, 2, 4, 6, 9], None),
        (&[8, 9, 7, 5, 3, 1], None),
        (&[8, 1, 0], None),
        (&[9, 6, 7], None),
    ];
    let circle = |at: Frame, r: f64, span: [f64; 2]| {
        let circle = Circle::new(at, Length::from_mm(r), Sense::Forward).unwrap();
        Some((Curve::Circle(circle), span))
    };
    solid(&points, &rings, |lo, hi| {
        if hi < 8 && hi == lo + 1 && lo % 2 == 0 {
            let [r, z] = rims[lo / 2];
            return circle(upright(z, 0.0), r, [0.0, core::f64::consts::FRAC_PI_2]);
        }
        let off = tube.filter(|_| hi < 8 && hi == lo + 2)?;
        let out = if lo % 2 == 0 { Vec3::X } else { Vec3::Y };
        let at = Frame::new(Point3::ORIGIN + out * off, out.cross(Vec3::Z), out).unwrap();
        let [from, to] = [lo, hi].map(|k| rims[k / 2]);
        let angle = |[r, z]: [f64; 2]| fmath::atan2(z, r - off);
        circle(at, 1.0, [angle(from), angle(to)])
    })
}

#[test]
fn pieces_of_one_cylinder_are_one_face_wherever_their_frames_lie() {
    let volume = 3.0 * core::f64::consts::FRAC_PI_4;
    for places in [
        [0.0, 0.0, 0.0],
        [5.0, 0.0, 0.0],
        [0.0, 5.0, 0.0],
        [0.0, 0.0, 5.0],
        [0.0, 5.0, 7.0],
    ] {
        // the seam off the wall, along its side and down its middle
        for turn in [0.0, 0.7] {
            let b = column(places, [turn, 0.0, -2.0]);
            let m = merged(&b, &b.faces);
            assert_counts(&m, [5, 9], volume, &format!("{places:?} turned by {turn}"));
            assert!(m.report.left.is_empty(), "{:?}", m.report.left);
        }
        let b = column(places, [0.0; 3]);
        let what = format!("{places:?}");
        let m = merged(&b, &b.faces);
        assert_counts(&m, [5, 9], volume, &what);
        assert!(m.report.left.is_empty(), "{what}: {:?}", m.report.left);
        // each piece whose cylinder is another than the first's was moved onto that one
        let moved: Vec<FaceId> = m.report.covered.iter().map(|c| c.face).collect();
        let other = (0..3).filter(|&i| places[i] != places[0]);
        assert_eq!(
            moved,
            other.map(|i| b.faces[i]).collect::<Vec<_>>(),
            "{what}"
        );
        assert!(m.report.covered.iter().all(|c| c.onto == b.faces[0]));
    }
}

/// A quarter as [`quarter`] makes it, on one surface of each kind about z: its frame's X turned by `turn`.
fn cylinder_quarter(turn: f64) -> Built {
    column([0.0; 3], [turn; 3])
}

fn cone_quarter(turn: f64) -> Built {
    let (radius, lean) = (Length::from_mm(4.0), -core::f64::consts::FRAC_PI_4);
    let wall = Cone::new(upright(0.0, turn), radius, lean, Sense::Forward).unwrap();
    let rims = [0.0, 1.0, 2.0, 3.0].map(|z| [4.0 - z, z]);
    quarter([(); 3].map(|()| Surface::Cone(wall)), rims, None)
}

/// The rims on a tube of radius 1 whose centre is `off` from the axis, all over its outer equator.
fn on_tube(off: f64) -> [[f64; 2]; 4] {
    [0.1, 0.3, 0.5, 0.7].map(|t| [off + fmath::cos(t), fmath::sin(t)])
}

fn sphere_quarter(turn: f64) -> Built {
    let one = Length::from_mm(1.0);
    let wall = Sphere::new(upright(0.0, turn), one, Sense::Forward).unwrap();
    quarter(
        [(); 3].map(|()| Surface::Sphere(wall)),
        on_tube(0.0),
        Some(0.0),
    )
}

fn torus_quarter(turn: f64) -> Built {
    let [major, minor] = [3.0, 1.0].map(Length::from_mm);
    let wall = Torus::new(upright(0.0, turn), major, minor, Sense::Forward).unwrap();
    quarter(
        [(); 3].map(|()| Surface::Torus(wall)),
        on_tube(3.0),
        Some(3.0),
    )
}

/// The body of `b` with its face `piece` on the exact net of its surface, over all of the wall and a little more.
fn with_net(b: &Built, piece: usize) -> Brep {
    let boxes = b.faces[..3]
        .iter()
        .map(|&f| b.body.face(f).unwrap().uv_box().unwrap());
    let over = boxes.reduce(Extent2d::union).unwrap();
    let wall = b.body.face(b.faces[piece]).unwrap().surface();
    let net = wall
        .to_nurbs(&over.expanded_relative(0.05).unwrap())
        .unwrap();
    let mut d = b.body.edit();
    d.edit_face(b.faces[piece], |rec| {
        rec.surface = Surface::Nurbs(Arc::new(net));
    });
    d.finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

/// The quarter `of` with each piece of its wall in turn on a net, its surface's seam beside the wall, along its side
/// and down its middle, and merged with geometry promotion on or off. On, the wall is one face on the surface of the
/// other two. Off, the net's piece stays, nothing is said of it, and two others side by side are one all the same.
fn assert_net_beside(of: impl Fn(f64) -> Built, promotes: bool) {
    let settings = Settings::new().with_geometry_promotion_disabled(!promotes);
    for turn in [-0.6, 0.0, 0.7] {
        let b = of(turn);
        let wall = b.body.face(b.faces[0]).unwrap().surface();
        let volume = vol(&b.body);
        // with no net at all
        let stored = run_under(settings, |cx| merge_faces(&b.body, &b.faces, cx)).unwrap();
        assert_counts(&stored, [5, 9], volume, "stored");
        for piece in 0..3 {
            let body = with_net(&b, piece);
            let m = run_under(settings, |cx| merge_faces(&body, &b.faces, cx)).unwrap();
            let what = format!("turned by {turn}, net {piece}: {:?}", m.report);
            let (counts, moved, nets) = match (promotes, piece) {
                (true, _) => ([5, 9], vec![b.faces[piece]], 0),
                (false, 1) => ([7, 15], vec![], 1),
                (false, _) => ([6, 12], vec![], 1),
            };
            assert_counts(&m, counts, volume, &what);
            assert_clean(&m.done.body, &what);
            assert!(m.report.left.is_empty(), "{what}");
            assert_eq!(covered(&m), moved, "{what}");
            let on = |is: &dyn Fn(&Surface) -> bool| {
                m.done.body.faces().filter(|f| is(f.surface())).count()
            };
            assert_eq!(on(&|s| matches!(s, Surface::Nurbs(_))), nets, "{what}");
            assert_eq!(on(&|s| s == wall), counts[0] - 4 - nets, "{what}");
        }
    }
}

#[test]
fn a_net_beside_a_cylinder_is_one_face_with_it() {
    assert_net_beside(cylinder_quarter, true);
}

#[test]
fn a_net_beside_a_cone_is_one_face_with_it() {
    assert_net_beside(cone_quarter, true);
}

#[test]
fn a_net_beside_a_sphere_is_one_face_with_it() {
    assert_net_beside(sphere_quarter, true);
}

#[test]
fn a_net_beside_a_torus_is_one_face_with_it() {
    assert_net_beside(torus_quarter, true);
}

#[test]
fn a_net_stays_beside_a_cylinder_with_geometry_promotion_off() {
    assert_net_beside(cylinder_quarter, false);
}

#[test]
fn a_net_stays_beside_a_cone_with_geometry_promotion_off() {
    assert_net_beside(cone_quarter, false);
}

#[test]
fn a_net_stays_beside_a_sphere_with_geometry_promotion_off() {
    assert_net_beside(sphere_quarter, false);
}

#[test]
fn a_net_stays_beside_a_torus_with_geometry_promotion_off() {
    assert_net_beside(torus_quarter, false);
}

/// `body` with its face `f` on the extrusion along z of `along` over `range`, for z in `up`.
fn with_extrusion(body: &Brep, f: FaceId, along: &Curve, range: [f64; 2], up: [f64; 2]) -> Brep {
    let [range, up] = [range, up].map(|[a, b]| Extent1d::new(a, b).unwrap());
    let drawn = Extrusion::new(along, range, Vec3::Z, up).unwrap();
    let surface = Surface::Procedural(Arc::new(Procedural::new(drawn).unwrap()));
    let doc = Document::default();
    let mut d = body.edit();
    d.edit_face(f, |rec| rec.surface = surface);
    d.write_pcurves_fitting(
        f,
        &doc,
        Proofs::Prove,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    d.finish(&doc).map_err(|u| u.cause).unwrap().0
}

/// A procedural surface is no more read as an analytic one than a net is: with geometry promotion off an extruded arc
/// stays beside the cylinder it lies on, and an extruded line beside the plane. A net and an extrusion go on merging
/// with each other, and do not come onto the plane by way of it. With promotion on, each wall is one face.
#[test]
fn an_extrusion_stays_beside_an_analytic_surface_with_geometry_promotion_off() {
    let arc = Circle::new(upright(0.0, 0.0), Length::from_mm(1.0), Sense::Forward).unwrap();
    let arc = Curve::Circle(arc);
    let b = cylinder_quarter(-0.6);
    let wall = |body: &Brep| with_extrusion(body, b.faces[1], &arc, [-0.1, 1.7], [-0.1, 3.1]);
    // a line along x drawn up is the plane y = 0, its normal out of the block
    let flat = solid_wall();
    let line = Curve::Line(Line::new(Point3::ORIGIN, Vec3::X).unwrap());
    let drawn = with_extrusion(&flat.body, flat.faces[1], &line, [-0.1, 3.1], [-0.1, 1.1]);
    let unit = [0.0, 0.0, 1.0, 1.0];
    let points = [-0.1, 3.1].map(|x| [[x, 0.0, -0.1], [x, 0.0, 1.1]]);
    let net = spline((1, &unit), (1, &unit), &points);
    let mut d = drawn.edit();
    d.edit_face(flat.faces[0], |rec| rec.surface = net);
    d.write_pcurves(flat.faces[0], &Document::default())
        .unwrap();
    let both = d.finish(&Document::default()).map_err(|u| u.cause);
    let both = both.unwrap().0;
    let round = 3.0 * core::f64::consts::FRAC_PI_4;
    for (body, faces, volume, on, off) in [
        (&wall(&b.body), &b.faces, round, 5, 7),
        (&drawn, &flat.faces, 3.0, 6, 8),
        (&both, &flat.faces, 3.0, 6, 7),
    ] {
        for (disabled, count) in [(false, on), (true, off)] {
            let settings = Settings::new().with_geometry_promotion_disabled(disabled);
            let m = run_under(settings, |cx| merge_faces(body, faces, cx)).unwrap();
            let what = format!("off: {disabled}, {:?}", m.report);
            assert_eq!(m.done.body.faces().len(), count, "{what}");
            assert!((vol(&m.done.body) - volume).abs() < 1e-9, "{what}");
            assert!(apart(&m).is_empty(), "{what}");
            assert_clean(&m.done.body, &what);
        }
    }
}

/// A block of 3 x 1 x 1 whose wall at y = 0 is in three pieces along x: the first faces.
fn solid_wall() -> Built {
    let mut points: Vec<[f64; 3]> = Vec::new();
    for x in [0.0, 1.0, 2.0, 3.0] {
        points.extend([[x, 0.0, 0.0], [x, 0.0, 1.0]]);
    }
    points.extend([
        [0.0, 1.0, 0.0],
        [0.0, 1.0, 1.0],
        [3.0, 1.0, 0.0],
        [3.0, 1.0, 1.0],
    ]);
    let rings: [Ring<'_>; 7] = [
        (&[0, 2, 3, 1], None),
        (&[2, 4, 5, 3], None),
        (&[4, 6, 7, 5], None),
        (&[10, 8, 9, 11], None),
        (&[8, 0, 1, 9], None),
        (&[6, 10, 11, 7], None),
        (&[1, 3, 5, 7, 11, 9], None),
    ];
    let floor: Ring<'_> = (&[8, 10, 6, 4, 2, 0], None);
    let all: Vec<Ring<'_>> = rings.into_iter().chain([floor]).collect();
    solid(&points, &all, |_, _| None)
}

/// A piece that leans by less than the resolution is one with the top, one that leans by more is left and named, and so
/// is one that the group's plane has moved too far from.
#[test]
fn a_piece_that_leans_is_merged_within_the_resolution_and_named_past_it() {
    let volume = |rise: f64| 3.0 + rise / 2.0;
    let flat = || Some(level(0.0));
    let b = block([flat(), flat(), None], 0.8 * approx());
    let m = merged(&b, &b.faces);
    assert_eq!(m.done.body.faces().len(), 6);
    assert!(m.report.left.is_empty(), "{:?}", m.report.left);
    assert!((vol(&m.done.body) - 3.0).abs() < 3.0 * approx());

    let rise = 10.0 * approx();
    let b = block([flat(), flat(), None], rise);
    let m = merged(&b, &b.faces);
    assert_counts(&m, [7, 15], volume(rise), "leaning by ten times as much");
    let [MergeLeft::Surfaces { edge, why }] = m.report.left[..] else {
        panic!("{:?}", m.report.left);
    };
    assert_eq!(edge, b.edges[&(4, 5)]);
    let NotOneSurface::Apart(far) = why else {
        panic!("{why:?}");
    };
    // a bound, no less than the distance
    assert!((1.0..1.5).contains(&(far.mm() / rise)), "{}", far.mm());

    // the leaning piece's plane has the lowest frame and is the group's: the first piece, two units off, is not on it
    let far = || Some(level(9.0));
    let b = block([far(), far(), None], 0.8 * approx());
    let m = merged(&b, &b.faces);
    assert_eq!(m.done.body.faces().len(), 7);
    let [MergeLeft::Surfaces { edge, why }] = m.report.left[..] else {
        panic!("{:?}", m.report.left);
    };
    assert_eq!(edge, b.edges[&(2, 3)]);
    assert!(matches!(why, NotOneSurface::Apart(_)), "{why:?}");
    // and so with a plane of its own, in which each piece is on its neighbour's and the first not on the last's
    let b = block([Some(level(9.0)), Some(level(8.0)), None], 0.8 * approx());
    let m = merged(&b, &b.faces);
    assert_eq!(m.done.body.faces().len(), 7);
    let [MergeLeft::Surfaces { edge, .. }] = m.report.left[..] else {
        panic!("{:?}", m.report.left);
    };
    assert_eq!(edge, b.edges[&(2, 3)]);
}

/// The edges `m` names between faces it left apart, in order.
fn apart(m: &Merged) -> Vec<EdgeId> {
    let edge = |l: &MergeLeft| match l {
        MergeLeft::Surfaces { edge, .. } => Some(*edge),
        _ => None,
    };
    let mut edges: Vec<EdgeId> = m.report.left.iter().filter_map(edge).collect();
    edges.sort_unstable();
    edges
}

/// The pieces that are not on the surface of their group are merged with each other all the same. Each edge that is
/// left between two pieces is named, and no other.
#[test]
fn the_pieces_a_group_leaves_are_merged_among_themselves() {
    let lean = 0.8 * approx();
    let at = |x: f64| Some(level(x));
    let cases: Vec<(&str, Built, &[usize])> = vec![
        // the first piece leans, and its plane has the least frame: only the second is on it
        (
            "leaning at the start",
            bar([None, at(9.0), at(9.0), at(10.0)], &[-lean]),
            &[2],
        ),
        (
            "leaning at the end",
            bar(
                [at(9.0), at(9.0), at(9.0), None],
                &[0.0, 0.0, 0.0, 0.0, lean],
            ),
            &[2],
        ),
        (
            "each on a frame of its own",
            bar([None, at(9.0), at(10.0), at(11.0)], &[-lean]),
            &[2],
        ),
        // the third net is on the plane, the two before it are not
        (
            "nets that step down to a plane",
            bar(
                [
                    Some(ruled([0.0, 1.0], 1.2 * approx(), 0)),
                    Some(ruled([1.0, 2.0], 1.2 * approx(), 0)),
                    Some(ruled([2.0, 3.0], 0.6 * approx(), 0)),
                    at(0.0),
                ],
                &[1.2, 1.2, 0.9, 0.3, 0.0].map(|k| k * approx()),
            ),
            &[2],
        ),
    ];
    // a piece that is on the group's surface stays with its neighbours if they are not
    let a = approx();
    let cases = cases.into_iter().chain([
        (
            "two on one plane, only the far one near the group's",
            bar(
                [
                    Some(leaning(-2.17 * a, 0.62 * a, 0.0)),
                    Some(leaning(-1.33 * a, 0.62 * a, 5.0)),
                    at(9.0),
                    at(9.0),
                ],
                &[-2.17 * a, -1.13 * a],
            ),
            &[2][..],
        ),
        (
            "one between two that stay",
            bar(
                [
                    Some(leaning(-0.9 * a, 0.0, 0.0)),
                    at(9.0),
                    at(9.0),
                    Some(leaning(0.5 * a, 0.0, 10.0)),
                    at(9.0),
                    Some(leaning(0.5 * a, 0.0, 10.0)),
                ],
                &[],
            ),
            &[3],
        ),
    ]);
    for (what, b, seams) in cases {
        let m = merged(&b, &b.faces);
        let tops = 1 + seams.len();
        assert_eq!(
            m.done.body.faces().len(),
            5 + tops,
            "{what}: {:?}",
            m.report.left
        );
        let want: Vec<EdgeId> = seams
            .iter()
            .map(|&k| b.edges[&(2 * k, 2 * k + 1)])
            .collect();
        assert_eq!(apart(&m), want, "{what}: {:?}", m.report.left);
        assert!(
            want.iter().all(|&e| m.done.body.edge(e).is_some()),
            "{what}"
        );
    }
}

/// Each piece leans on from the one before by less than the resolution, but the last lies far off the first's plane.
/// Each face of the top takes a piece and its neighbour.
#[test]
fn a_chain_of_small_steps_is_not_one_face() {
    let lean = 0.4 * approx();
    let rise: Vec<f64> = (0..=12).map(|k| lean * f64::from(k * k)).collect();
    let b = bar([const { None }; 12], &rise);
    let m = merged(&b, &b.faces);
    let body = &m.done.body;
    assert_eq!(body.faces().len() - 5, 6);
    assert_eq!(apart(&m).len(), 5);
    assert!(apart(&m).iter().all(|&e| body.edge(e).is_some()));
}

/// A face that is not asked for stays, with every edge it has.
#[test]
fn a_face_that_is_not_asked_for_is_not_merged() {
    for second in [0.0, -1.0] {
        let b = block([0.0, second, second].map(|x| Some(level(x))), 0.0);
        for asked in [&[0][..], &[2], &[0, 2], &[0, 3, 4, 5, 6, 7], &[]] {
            let faces: Vec<FaceId> = asked.iter().map(|&i| b.faces[i]).collect();
            let m = merged(&b, &faces);
            assert!(m.done.changes.is_empty(), "{asked:?}");
            assert!(m.done.body.same_content(&b.body), "{asked:?}");
        }
        let m = merged(&b, &b.faces[..2]);
        assert_counts(&m, [7, 17], 3.0, "two of the three");
        assert!(m.done.body.face(b.faces[2]).is_some());
    }
}

/// The unit cube with the corner 8 on its edge from corner 0 to 1, a third along and `off` beside it in the bottom.
fn split_cube(off: f64) -> Built {
    let mut points: Vec<[f64; 3]> = Vec::new();
    for z in [0.0, 1.0] {
        points.extend([[0.0, 0.0, z], [1.0, 0.0, z], [1.0, 1.0, z], [0.0, 1.0, z]]);
    }
    points.push([1.0 / 3.0, off, 0.0]);
    let y = Frame::new(Point3::ORIGIN, -Vec3::Y, Vec3::X).unwrap();
    let rings: [Ring<'_>; 6] = [
        (&[0, 3, 2, 1, 8], None),
        (&[4, 5, 6, 7], None),
        (&[0, 8, 1, 5, 4], Some(Surface::Plane(Plane::new(y)))),
        (&[1, 2, 6, 5], None),
        (&[2, 3, 7, 6], None),
        (&[3, 0, 4, 7], None),
    ];
    solid(&points, &rings, |_, _| None)
}

/// Two lines that run on from each other through a corner nothing else ends at are one edge, though the two were made
/// to run against each other. One whose far end is off the first's line by more than the resolution
/// allows, here three times the bend, keeps its corner.
#[test]
fn an_edge_in_two_is_joined_where_it_runs_straight() {
    for off in [0.0, 0.3 * approx(), -0.3 * approx()] {
        let b = split_cube(off);
        for m in [
            run(|cx| join_lines(&b.body, cx)).unwrap(),
            merged(&b, &b.faces),
        ] {
            assert_eq!(m.done.body.edges().len(), 12, "{off:e} off");
            assert_eq!(m.report.edges.len(), 1);
            assert!(m.report.left.is_empty(), "{:?}", m.report.left);
            assert!((vol(&m.done.body) - 1.0).abs() < approx());
        }
    }
    let off = 0.4 * approx();
    let b = split_cube(off);
    let m = run(|cx| join_lines(&b.body, cx)).unwrap();
    assert!(m.done.changes.is_empty() && m.done.body.same_content(&b.body));
    let [MergeLeft::Lines { vertex, why }] = m.report.left[..] else {
        panic!("{:?}", m.report.left);
    };
    assert_eq!(vertex, b.vertices[8]);
    let NotOneLine::Apart(far) = why else {
        panic!("{why:?}");
    };
    // the far end off the first piece's line, which leans by `off` in a third
    assert!((far.mm() / (3.0 * off) - 1.0).abs() < 1e-3, "{}", far.mm());
}

/// Two arcs of one circle that meet at a corner nothing else ends at are one.
#[test]
fn an_arc_in_two_is_joined() {
    let half = fmath::cos(core::f64::consts::FRAC_PI_4);
    let points = [
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 1.0],
        [half, half, 1.0],
        [0.0, 1.0, 1.0],
        [0.0, 0.0, 1.0],
    ];
    let one = Length::from_mm(1.0);
    let about = |z: f64| Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
    let wall = Cylinder::new(about(0.0), one, Sense::Forward).unwrap();
    let rings: [Ring<'_>; 5] = [
        (&[0, 1, 5, 4, 3], Some(Surface::Cylinder(wall))),
        (&[2, 1, 0], None),
        (&[6, 3, 4, 5], None),
        (&[2, 0, 3, 6], None),
        (&[1, 2, 6, 5], None),
    ];
    let [quarter, eighth] = [core::f64::consts::FRAC_PI_2, core::f64::consts::FRAC_PI_4];
    let b = solid(&points, &rings, |lo, hi| {
        let (z, span) = match (lo, hi) {
            (0, 1) => (0.0, [0.0, quarter]),
            (3, 4) => (1.0, [0.0, eighth]),
            (4, 5) => (1.0, [eighth, quarter]),
            _ => return None,
        };
        let circle = Circle::new(about(z), one, Sense::Forward).unwrap();
        Some((Curve::Circle(circle), span))
    });
    assert_eq!(b.body.edges().len(), 10);
    let m = run(|cx| join_lines(&b.body, cx)).unwrap();
    assert_counts(&m, [5, 9], core::f64::consts::FRAC_PI_4, "an arc in two");
}

/// The quarter about z of radius 10 and height 20, both its arcs in `n` equal pieces: piece `k` of an arc runs from
/// corner `k` to `k + 1`, on the circle whose start is turned by `start(k)`. The round wall is one face, or a face for
/// each piece with `walls`, on the cylinder whose seam is at the angle `seam`. Its loop is given from its corner `from`
/// on, which the order of the edges goes by.
fn quarter_in_arcs(
    n: usize,
    start: impl Fn(usize) -> f64,
    walls: bool,
    seam: f64,
    from: usize,
) -> Built {
    let (radius, top) = (Length::from_mm(10.0), n + 1);
    let at = |k: usize| core::f64::consts::FRAC_PI_2 * k as f64 / n as f64;
    let mut points: Vec<[f64; 3]> = Vec::new();
    for z in [0.0, 20.0] {
        points.extend((0..=n).map(|k| [10.0 * fmath::cos(at(k)), 10.0 * fmath::sin(at(k)), z]));
    }
    points.extend([[0.0, 0.0, 0.0], [0.0, 0.0, 20.0]]);
    let (low, high) = (2 * top, 2 * top + 1);
    let round = Cylinder::new(upright(0.0, seam), radius, Sense::Forward).unwrap();
    let round = Surface::Cylinder(round);
    let mut wall: Vec<Vec<usize>> = if walls {
        let piece = |k: usize| vec![k, k + 1, top + k + 1, top + k];
        (0..n).map(piece).collect()
    } else {
        vec![(0..=n).chain((top..=top + n).rev()).collect()]
    };
    for ring in &mut wall {
        let by = from % ring.len();
        ring.rotate_left(by);
    }
    let bottom: Vec<usize> = [low].into_iter().chain((0..=n).rev()).collect();
    let lid: Vec<usize> = [high].into_iter().chain(top..=top + n).collect();
    let sides = [[low, 0, top, high], [n, low, high, top + n]];
    let mut rings: Vec<Ring<'_>> = wall.iter().map(|w| (&w[..], Some(round.clone()))).collect();
    rings.extend([(&bottom[..], None), (&lid[..], None)]);
    rings.extend(sides.iter().map(|s| (&s[..], None)));
    solid(&points, &rings, |lo, hi| {
        if hi != lo + 1 || hi >= low || hi == top {
            return None;
        }
        let (k, z) = (lo % top, if lo < top { 0.0 } else { 20.0 });
        let circle = Circle::new(upright(z, start(k)), radius, Sense::Forward).unwrap();
        Some((
            Curve::Circle(circle),
            [at(k) - start(k), at(k + 1) - start(k)],
        ))
    })
}

/// Both rims of [`quarter_in_arcs`] are one arc each after `m`, and nothing is left.
fn assert_rims_whole(m: &Merged, what: &str) {
    assert!(m.report.left.is_empty(), "{what}: {:?}", m.report.left);
    assert_counts(m, [5, 9], 500.0 * core::f64::consts::PI, what);
    assert_clean(&m.done.body, what);
    let quarter = core::f64::consts::FRAC_PI_2;
    let whole = m.done.body.edges().filter(|e| {
        matches!(e.shape(), EdgeShape::Curve { curve: Curve::Circle(_), interval }
            if interval.min() == 0.0 && (interval.max() - quarter).abs() < 1e-12)
    });
    assert_eq!(whole.count(), 2, "{what}");
}

/// All the arcs of one circle that run on from each other are one edge, however many there are and in whatever order
/// their edges are. The wall's seam is beside the wall, along its side, within an arc and right through a joint. Over it
/// the images of two arcs on the wall can start a last digit apart: that is rounding, and they are one.
#[test]
fn all_the_arcs_in_a_row_are_one() {
    for n in 2..=5 {
        for part in [-0.4, 0.0, 0.5 / n as f64, 1.0 / n as f64] {
            for from in 0..2 * (n + 1) {
                let seam = part * core::f64::consts::FRAC_PI_2;
                let b = quarter_in_arcs(n, |_| 0.0, false, seam, from);
                let what = format!("{n} arcs, seam at {seam}, from {from}");
                assert_eq!(b.body.edges().len(), 9 + 2 * (n - 1), "{what}");
                for m in [
                    merged(&b, &b.faces),
                    run(|cx| join_lines(&b.body, cx)).unwrap(),
                ] {
                    assert_rims_whole(&m, &what);
                    assert_eq!(m.report.edges.len(), 2 * (n - 1), "{what}");
                }
            }
        }
    }
}

/// The same where each arc bounds a piece of the wall of its own, and the pieces are merged first: also over a seam
/// that runs between two of them.
#[test]
fn the_arcs_of_pieces_of_a_wall_are_one_with_it() {
    for half in [-1.0, 0.0, 1.0, 2.0, 3.0, 4.0] {
        for from in 0..4 {
            let seam = half * core::f64::consts::FRAC_PI_6 / 2.0;
            let b = quarter_in_arcs(3, |_| 0.0, true, seam, from);
            let what = format!("seam at {seam}, from {from}");
            // the rims' corners have a third edge as long as the pieces are apart
            let m = run(|cx| join_lines(&b.body, cx)).unwrap();
            assert_counts(&m, [7, 15], 500.0 * core::f64::consts::PI, &what);
            assert_rims_whole(&merged(&b, &b.faces), &what);
        }
    }
}

/// An arc on another circle's record in the middle of a row ends the run on either side of it.
#[test]
fn arcs_on_another_record_stay_between_the_runs() {
    for from in 0..16 {
        let b = quarter_in_arcs(7, |k| if k == 3 { 0.3 } else { 0.0 }, false, -0.6, from);
        let m = merged(&b, &b.faces);
        let volume = 500.0 * core::f64::consts::PI;
        assert_counts(&m, [5, 13], volume, &format!("from {from}"));
        assert!(m.report.left.is_empty(), "{:?}", m.report.left);
    }
}

/// An arc whose image on the bottom is not the others' (its circle there lies a hair beside theirs) is joined to neither
/// of its neighbours. Each of the two corners is named with the reason, and the arcs past them are one all the same.
#[test]
fn a_corner_that_cannot_be_joined_is_named_and_the_rest_of_the_row_is_one() {
    for from in 0..12 {
        let b = quarter_in_arcs(5, |_| 0.0, false, -0.6, from);
        let (bottom, odd) = (b.faces[1], b.edges[&(1, 2)]);
        let mut d = b.body.edit();
        d.edit_face(bottom, |rec| {
            let mut uses = rec.loops.iter_mut().flat_map(|l| l.uses.iter_mut());
            let u = uses.find(|u| u.edge == odd).unwrap();
            let UseGeom::Pcurve { curve, .. } = &mut u.geom else {
                panic!("{u:?}");
            };
            let Curve2::Circle(c) = curve else {
                panic!("{curve:?}");
            };
            let o = c.frame().origin();
            let beside = c.frame().moved_to(Point2::new(o.x + 1e-9, o.y)).unwrap();
            *curve = Curve2::Circle(Circle2::new(beside, c.radius(), c.sense()).unwrap());
        });
        let body = d.finish(&Document::default()).map_err(|u| u.cause);
        let m = run(|cx| merge_faces(&body.unwrap().0, &b.faces, cx)).unwrap();
        assert_eq!(m.done.body.edges().len(), 11, "from {from}");
        let kept = [1, 2].map(|k| MergeLeft::Kept {
            at: Entity::Vertex(b.vertices[k]),
            why: Why::Uses,
        });
        assert_eq!(m.report.left, kept, "from {from}");
    }
}

/// Cuts `edge` into `n` equal pieces, from its start on or, with `back`, from its end: the order of the new edges and
/// corners is the other way round.
fn cut(d: &mut Draft, edge: EdgeId, n: usize, back: bool) {
    let shape = d.edge(edge).unwrap().geometry().shape.clone();
    let EdgeShape::Curve { interval, .. } = shape else {
        panic!("{shape:?}");
    };
    let at: Vec<f64> = (1..n)
        .map(|k| interval.evaluate(k as f64 / n as f64))
        .collect();
    if back {
        for &t in at.iter().rev() {
            d.split_edge(edge, t).unwrap();
        }
    } else {
        d.split_edge_at(edge, &at).unwrap();
    }
}

/// Both rims of a round bar cut in three, its wall on the cylinder whose seam is at the angle `seam`, its loop written
/// from its use `from` on: each rim is one closed edge, wherever the seam is and wherever the loop starts.
#[test]
fn a_full_circle_in_three_is_one_edge_wherever_the_seam_is() {
    let doc = Document::default();
    let [r, h] = [10.0, 20.0].map(Length::from_mm);
    let made = made::cylinder(&upright(0.0, 0.0), r, h, &doc).unwrap();
    let round = made.body;
    let third = core::f64::consts::TAU / 3.0;
    let faces: Vec<FaceId> = round.faces().map(scx_brep::Face::id).collect();
    // at the wall's own ruling, at and beside each of the joints, and within each arc
    for part in [-0.3, 0.0, 0.25, 0.5, 1.0, 1.3, 1.5, 2.0, 2.5, 2.9] {
        for from in 0..8 {
            let what = format!("seam at {part} arcs, from {from}");
            let mut d = round.edit();
            for e in round.edges().filter(|e| e.ends()[0] == e.ends()[1]) {
                cut(&mut d, e.id(), 3, false);
            }
            let wall = Cylinder::new(upright(0.0, part * third), r, Sense::Forward).unwrap();
            d.edit_face(made.faces.wall, |rec| {
                rec.surface = Surface::Cylinder(wall);
                assert_eq!(rec.loops[0].uses.len(), 8);
                rec.loops[0].uses.rotate_left(from);
            });
            d.write_pcurves(made.faces.wall, &doc).unwrap();
            let body = d.finish(&doc).map_err(|u| u.cause).unwrap().0;
            assert_eq!(body.edges().len(), 7, "{what}");
            let m = run(|cx| merge_faces(&body, &faces, cx)).unwrap();
            assert!(m.report.left.is_empty(), "{what}: {:?}", m.report.left);
            assert_counts(&m, [3, 3], 2000.0 * core::f64::consts::PI, &what);
            assert_clean(&m.done.body, &what);
        }
    }
}

/// A full circle in arcs is one closed edge. At a rim the wall's seam ends at a corner, which stays; a circle that
/// nothing ends at keeps one of its corners, for an edge has to start at one.
#[test]
fn a_full_circle_in_arcs_is_one_closed_edge() {
    let doc = Document::default();
    let [r, h] = [10.0, 20.0].map(Length::from_mm);
    let round = made::cylinder(&upright(0.0, 0.4), r, h, &doc).unwrap().body;
    let closed = |b: &Brep| {
        let turn = core::f64::consts::TAU;
        b.edges()
            .filter(|e| {
                e.ends()[0] == e.ends()[1]
                    && matches!(e.shape(), EdgeShape::Curve { interval, .. }
                        if (interval.max() - interval.min() - turn).abs() < 1e-12)
            })
            .count()
    };
    let faces: Vec<FaceId> = round.faces().map(scx_brep::Face::id).collect();
    for n in 2..=6 {
        for back in [false, true] {
            let what = format!("{n} arcs, from the end: {back}");
            let mut d = round.edit();
            for e in round.edges().filter(|e| e.ends()[0] == e.ends()[1]) {
                cut(&mut d, e.id(), n, back);
            }
            let body = d.finish(&doc).map_err(|u| u.cause).unwrap().0;
            assert_eq!(body.edges().len(), 1 + 2 * n, "{what}");
            let m = run(|cx| merge_faces(&body, &faces, cx)).unwrap();
            assert_counts(&m, [3, 3], 2000.0 * core::f64::consts::PI, &what);
            assert_eq!((m.done.body.vertices().len(), closed(&m.done.body)), (2, 2));
            assert!(m.report.left.is_empty(), "{what}: {:?}", m.report.left);
            assert_clean(&m.done.body, &what);
        }
    }
    // a disc of its own in the top of a block, which is not asked for
    let b = bar([None], &[]);
    let middle = Frame::new(Point3::new(0.5, 0.5, 1.0), Vec3::Z, Vec3::X).unwrap();
    let circle = Circle::new(middle, Length::from_mm(0.25), Sense::Forward).unwrap();
    for n in 2..=6 {
        for back in [false, true] {
            let what = format!("a disc in {n} arcs, from the end: {back}");
            let mut d = b.body.edit();
            let corner = Point3::new(0.75, 0.5, 1.0);
            let corner = d.add_vertex(VertexRecord::new(corner)).unwrap();
            let shape = EdgeShape::Curve {
                curve: Curve::Circle(circle),
                interval: Extent1d::new(0.0, core::f64::consts::TAU).unwrap(),
            };
            let rim = d.add_edge(EdgeGeom::new(shape, [corner; 2])).unwrap();
            let top = b.body.face(b.faces[0]).unwrap().record().clone();
            let [hole, disc] = [Sense::Reversed, Sense::Forward].map(|s| {
                d.exact_loops(&top.surface, &[vec![(rim, s)]], &doc)
                    .unwrap()
            });
            d.edit_face(b.faces[0], |rec| rec.loops.extend(hole));
            d.add_face(FaceRecord::new(top.surface.clone(), top.sides, disc))
                .unwrap();
            cut(&mut d, rim, n, back);
            let body = d.finish(&doc).map_err(|u| u.cause).unwrap().0;
            assert_eq!(body.edges().len(), 12 + n, "{what}");
            let m = run(|cx| merge_faces(&body, &b.faces, cx)).unwrap();
            // the rim is an edge of a face not asked for
            assert_eq!(m.done.body.edges().len(), 12 + n, "{what}");
            let m = run(|cx| join_lines(&body, cx)).unwrap();
            assert_counts(&m, [7, 13], 1.0, &what);
            assert_eq!((m.done.body.vertices().len(), closed(&m.done.body)), (9, 1));
            assert!(m.report.left.is_empty(), "{what}: {:?}", m.report.left);
            assert_clean(&m.done.body, &what);
        }
    }
}

/// The block from `lo` to `hi`.
fn cuboid(lo: [f64; 3], hi: [f64; 3]) -> Brep {
    let points: Vec<[f64; 3]> = (0..8_usize)
        .map(|i| [0, 1, 2].map(|k| if i >> k & 1 == 0 { lo[k] } else { hi[k] }))
        .collect();
    let rings: [Ring<'_>; 6] = [
        (&[0, 2, 3, 1], None),
        (&[4, 5, 7, 6], None),
        (&[0, 1, 5, 4], None),
        (&[2, 6, 7, 3], None),
        (&[0, 4, 6, 2], None),
        (&[1, 3, 7, 5], None),
    ];
    solid(&points, &rings, |_, _| None).body
}

/// Two blocks 960 km up that touch along a line, each with its own copy of it, and a third whose
/// corner stands 108 last digits, 1.287e-5, over the line's upper end: more than the resolution, so
/// the two copies are one edge and the third block keeps its corner where it is.
#[test]
fn a_third_block_near_a_joined_line_keeps_its_own_corner() {
    let z = 960_000_000.0;
    let (top, over) = (z + 1.0, z + 1.0 + 108.0 / 8_388_608.0);
    let parts = [
        cuboid([-1.0, -1.0, z], [0.0, 0.0, top]),
        cuboid([0.0, 0.0, z], [1.0, 1.0, top]),
        cuboid([-2.0, 0.0, over], [0.0, 2.0, over + 2.0]),
    ];
    let mut d = Draft::new();
    for p in &parts {
        d.append(p).unwrap();
    }
    let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
    let body = d.finish(&doc).map_err(|u| u.cause).unwrap().0;
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let touching = join_touching(&body, &mut cx).unwrap().unwrap();
    assert_eq!(touching.joined.len(), 1);
    let joined = &touching.done.body;
    let line = joined.edge(touching.joined[0].0).unwrap();
    assert_eq!(line.fins().len(), 4);
    assert_eq!(
        (joined.edges().count(), joined.vertices().count()),
        (35, 22)
    );
    let corner = |at: f64| {
        let p = Point3::new(0.0, 0.0, at);
        joined.vertices().filter(|v| v.point() == p).count()
    };
    assert_eq!([z, top, over].map(corner), [1, 1, 1]);
    assert!(touching.done.report.raised.is_empty());
}

/// Two blocks that touch along a line, each copy of it a cubic that leaves the line to its own side by half of
/// `apart` at a third of its height. The first runs along its cubic at another pace, so that equal parameters are
/// far apart, and at the middle the two are nearer: only a search tells how far apart they are.
fn touching(apart: f64) -> Brep {
    let bowed = |by: f64, pace: f64| {
        // as far off either of the planes that meet in the line
        let off = 2.25 * by * core::f64::consts::FRAC_1_SQRT_2;
        let knots = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
        let poles = vec![
            [0.0, 0.0, 0.0],
            [off, off, 1.0 / 3.0],
            [0.0, 0.0, 2.0 / 3.0],
            [0.0, 0.0, 1.0],
        ];
        let weights = vec![1.0, pace, pace * pace, pace * pace * pace];
        let cubic = NurbsCurve::new(knots, poles, Some(weights)).unwrap();
        (Curve::Nurbs(Arc::new(cubic)), [0.0, 1.0])
    };
    let mut d = Draft::new();
    for (lo, by, pace) in [(-1.0, -0.5 * apart, 1.5), (0.0, 0.5 * apart, 1.0)] {
        let at = |i: usize, k: usize| if i >> k & 1 == 0 { lo } else { lo + 1.0 };
        let points: Vec<[f64; 3]> = (0..8_usize)
            .map(|i| [at(i, 0), at(i, 1), if i >> 2 == 0 { 0.0 } else { 1.0 }])
            .collect();
        let rings: [Ring<'_>; 6] = [
            (&[0, 2, 3, 1], None),
            (&[4, 5, 7, 6], None),
            (&[0, 1, 5, 4], None),
            (&[2, 6, 7, 3], None),
            (&[0, 4, 6, 2], None),
            (&[1, 3, 7, 5], None),
        ];
        // the upright at the origin: the first block's last, the second's first
        let line = if lo < 0.0 { (3, 7) } else { (0, 4) };
        let part = solid(&points, &rings, |a, b| {
            ((a, b) == line).then(|| bowed(by, pace))
        });
        d.append(&part.body).unwrap();
    }
    d.finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

/// Two copies of a line a thousandth nearer each other than the resolution are one edge, and a thousandth
/// farther they stay two; so do two a ten-thousandth nearer, which the search cannot tell from it. On any fewer units than that takes the budget has run out, and on a
/// set stop the join was stopped: the body is not handed back unjoined as if nothing touched.
#[test]
fn copies_are_told_apart_by_their_distance_and_not_by_the_budget() {
    for (share, one) in [(0.999, true), (0.9999, false), (1.001, false)] {
        let body = touching(share * 1e-5);
        let ask = |limit: u64, stop: &Stop| {
            let (doc, settings) = (Document::default(), Settings::new().with_budget(limit));
            let mut scratch = Scratch::default();
            let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
            join_touching(&body, &mut cx).map(|t| t.is_some_and(|t| t.joined.len() == 1))
        };
        // whether `limit` is enough, its answer the whole one's, or else the budget's end
        let enough = |limit: u64| match ask(limit, &Stop::new()) {
            Ok(joined) => {
                assert_eq!(joined, one, "{share}: {limit}");
                true
            }
            Err(StitchError::Exhausted { .. }) => false,
            Err(e) => panic!("{share}, {limit}: {e:?}"),
        };
        assert!(enough(u64::MAX));
        let mut most = 1;
        while !enough(most) {
            most *= 2;
        }
        let mut short = most / 2;
        while most - short > 1 {
            let mid = short + (most - short) / 2;
            if enough(mid) {
                most = mid;
            } else {
                short = mid;
            }
        }
        // a pair told apart without a search takes 69 units here
        assert!(most > 100, "{share}: {most}");
        for k in 0..64 {
            assert!(!enough(k * most / 64), "{share}: {k} of 64 of {most}");
            assert!(!enough(most - 1 - k), "{share}: {k} short of {most}");
        }
        let stop = Stop::new();
        stop.set();
        let stopped = ask(u64::MAX, &stop);
        assert!(
            matches!(stopped, Err(StitchError::Cancelled)),
            "{stopped:?}"
        );
    }
}
