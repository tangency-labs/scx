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
    Brep, Document, Draft, EdgeGeom, EdgeId, EdgeShape, FaceId, FaceRecord, RegionId, ShellRecord,
    VertexId, VertexRecord,
};
use scx_curve::{Circle, Curve, Line};
use scx_num::budget::Stop;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_stitch::{
    MergeLeft, Merged, NotOneLine, NotOneSurface, StitchError, join_lines, join_touching,
    merge_faces,
};
use scx_surface::{Cylinder, Plane, Surface};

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
    let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
    let mut scratch = Scratch::new();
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

/// The flat net over x in `span` and y in 0..1 at z = 1.
fn net([from, to]: [f64; 2]) -> Surface {
    let knots = |lo, hi| KnotVector::new(1, vec![lo, lo, hi, hi]).unwrap();
    let points = [from, to].map(|x| [[x, 0.0, 1.0], [x, 1.0, 1.0]]);
    let points = Net::new(2, 2, points.concat()).unwrap();
    let net = NurbsSurface::new(knots(from, to), knots(0.0, 1.0), points, None);
    Surface::Nurbs(Arc::new(net.unwrap()))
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

/// The quarter of the cylinder of radius 1 about z over a height of 3, its round wall in three pieces of a unit: faces
/// 0 to 2, their cylinders' frames at the heights `places` and turned by `turn`.
fn column(places: [f64; 3], turn: [f64; 3]) -> Built {
    let about = |z: f64| Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
    let one = Length::from_mm(1.0);
    let [a, b, c] = [0, 1, 2].map(|i| {
        let along = Vec3::new(fmath::cos(turn[i]), fmath::sin(turn[i]), 0.0);
        let at = Frame::new(Point3::new(0.0, 0.0, places[i]), Vec3::Z, along).unwrap();
        let wall = Cylinder::new(at, one, Sense::Forward).unwrap();
        Some(Surface::Cylinder(wall))
    });
    let mut points: Vec<[f64; 3]> = Vec::new();
    for z in [0.0, 1.0, 2.0, 3.0] {
        points.extend([[1.0, 0.0, z], [0.0, 1.0, z]]);
    }
    points.extend([[0.0, 0.0, 0.0], [0.0, 0.0, 3.0]]);
    let rings: [Ring<'_>; 7] = [
        (&[0, 1, 3, 2], a),
        (&[2, 3, 5, 4], b),
        (&[4, 5, 7, 6], c),
        (&[8, 0, 2, 4, 6, 9], None),
        (&[8, 9, 7, 5, 3, 1], None),
        (&[8, 1, 0], None),
        (&[9, 6, 7], None),
    ];
    let heights = points.clone();
    solid(&points, &rings, |lo, hi| {
        let arc = hi == lo + 1 && lo % 2 == 0 && hi < 8;
        let circle = || Circle::new(about(heights[lo][2]), one, Sense::Forward).unwrap();
        arc.then(|| (Curve::Circle(circle()), [0.0, core::f64::consts::FRAC_PI_2]))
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
    let on = |span: [f64; 2]| Some(net(span));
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
        // a net is not moved onto a plane
        (
            "nets beside a plane",
            bar(
                [
                    on([0.0, 1.0]),
                    on([1.0, 2.0]),
                    on([2.0, 4.0]),
                    on([2.0, 4.0]),
                    at(0.0),
                ],
                &[],
            ),
            &[4],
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
