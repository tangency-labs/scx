// Written for solidcorex. Apache-2.0.
//! A ridge through a floor along the cut of a closed net (PF6762). A net's stated period closes it
//! to a tolerance, so where the cut runs along the ridge the first row may lie under the floor and
//! the last above it. The rows that clear the floor then seemed to leave a common point only
//! beside a rim, but a cut is no rim: the crossing was called clean there and found with the cut
//! moved to another corner.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::sync::Arc;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeId, EdgeShape, EdgeUse, FaceRecord, LoopRecord, RegionId,
    ShellRecord, UseGeom, VertexId, VertexRecord,
};
use scx_check::{Finding, faces_cross};
use scx_curve::{Curve, Curve2, Line, Line2};
use scx_num::budget::Stop;
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_surface::{Plane, Surface};

fn edge(d: &mut Draft, curve: Curve, on: [f64; 2], ends: [VertexId; 2]) -> EdgeId {
    let interval = Extent1d::new(on[0], on[1]).unwrap();
    d.add_edge(EdgeGeom::new(EdgeShape::Curve { curve, interval }, ends))
        .unwrap()
}

fn line(d: &mut Draft, a: VertexId, b: VertexId) -> EdgeId {
    let (p, q) = (d.vertex(a).unwrap().point(), d.vertex(b).unwrap().point());
    let along = Curve::Line(Line::new(p, q - p).unwrap());
    edge(d, along, [0.0, 1.0], [a, b])
}

/// The tube's section, its ridge first. The far corners set the tolerance a stated period closes
/// to, `1e-8 (1 + 100)`; the slopes beside the ridge stay a unit long.
const SECTION: [[f64; 2]; N] = [
    [0.0, 0.0],
    [1.0, 1.0],
    [100.0, 100.0],
    [-100.0, 100.0],
    [-1.0, 1.0],
];
const N: usize = 5;

/// The floor `z = 0` and over it two slopes of a tube along y, from `y = -1` to 1,
/// meeting in a ridge at `x = 0`: its first row at `z = first`, the row a turn on at `last` where
/// the net is cut along the ridge, `first` alone where it is cut at the next corner (`moved`).
/// `swap` turns the net's directions over.
fn ridge([first, last]: [f64; 2], moved: bool, swap: bool) -> Brep {
    ridge_from([first, last], moved, swap, -2.)
}

/// Move the plane's lower edge next to the end of the ridge.
fn ridge_from([first, last]: [f64; 2], moved: bool, swap: bool, bottom: f64) -> Brep {
    let doc = Document::default();
    let mut d = Draft::new();
    let [under, over] = [0; 2].map(|_| d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap());

    let corners = [[-3.0, bottom], [3.0, bottom], [3.0, 2.0], [-3.0, 2.0]];
    let v = corners.map(|[x, y]| {
        d.add_vertex(VertexRecord::new(Point3::new(x, y, 0.0)))
            .unwrap()
    });
    let ring = (0..4)
        .map(|i| (line(&mut d, v[i], v[(i + 1) % 4]), Sense::Forward))
        .collect();
    let floor = Plane::new(Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap());
    let floor = Surface::Plane(floor);
    let loops = d.exact_loops(&floor, &[ring], &doc).unwrap();
    d.add_face(FaceRecord::new(floor, [under, under], loops))
        .unwrap();

    let cut = usize::from(moved);
    let section = |i: usize| {
        let [x, z] = SECTION[(i + cut) % N];
        let z = if x == 0.0 { first } else { z };
        [x, if i == N && !moved { last } else { z }]
    };
    // `turns` of the section as a net, straight between its corners.
    let net = |turns: usize| {
        let rows: Vec<[f64; 2]> = (0..=N * turns)
            .map(|i| section(if i <= N { i } else { i - N }))
            .collect();
        let mut knots = vec![0.0];
        knots.extend((0..=N * turns).map(|i| i as f64));
        knots.push((N * turns) as f64);
        let round = KnotVector::new(1, knots).unwrap();
        let along = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let n = rows.len();
        if swap {
            let points = [-1.0, 1.0]
                .iter()
                .flat_map(|&y| rows.iter().map(move |&[x, z]| [x, y, z]))
                .collect();
            NurbsSurface::new(along, round, Net::new(2, n, points).unwrap(), None).unwrap()
        } else {
            let points = rows
                .iter()
                .flat_map(|&[x, z]| [[x, -1.0, z], [x, 1.0, z]])
                .collect();
            NurbsSurface::new(round, along, Net::new(n, 2, points).unwrap(), None).unwrap()
        }
    };
    let (round, along) = if swap {
        (ParamAxis::V, ParamAxis::U)
    } else {
        (ParamAxis::U, ParamAxis::V)
    };
    // The face: half a slope either side of the ridge, over the cut where it is there.
    let at = (N - cut) as f64;
    let (t0, t1) = (at - 0.5, at + 0.5);
    let two = net(2);
    let [c0, c1] = [0.0, 1.0].map(|y| Curve::Nurbs(Arc::new(two.iso(along, y).unwrap())));
    let v = [c0.point(t0), c0.point(t1), c1.point(t1), c1.point(t0)]
        .map(|p| d.add_vertex(VertexRecord::new(p)).unwrap());
    let edges = [
        edge(&mut d, c0, [t0, t1], [v[0], v[1]]),
        line(&mut d, v[1], v[2]),
        edge(&mut d, c1, [t0, t1], [v[3], v[2]]),
        line(&mut d, v[3], v[0]),
    ];
    let used = |k: usize, sense: Sense, from: [f64; 2], way: [f64; 2], on: [f64; 2]| {
        let [from, way] = [from, way].map(|[t, y]| if swap { [y, t] } else { [t, y] });
        let trim = Line2::new(Point2::new(from[0], from[1]), Vec2::new(way[0], way[1])).unwrap();
        let geom = UseGeom::Pcurve {
            curve: Curve2::Line(trim),
            interval: Extent1d::new(on[0], on[1]).unwrap(),
        };
        // The swapped net's normal points the other way, so its loop runs the other way round.
        EdgeUse::new(edges[k], if swap { sense.reversed() } else { sense }, geom)
    };
    let mut uses = vec![
        used(0, Sense::Forward, [0.0, 0.0], [1.0, 0.0], [t0, t1]),
        used(1, Sense::Forward, [t1, 0.0], [0.0, 1.0], [0.0, 1.0]),
        used(2, Sense::Reversed, [0.0, 1.0], [1.0, 0.0], [t0, t1]),
        used(3, Sense::Forward, [t0, 1.0], [0.0, -1.0], [0.0, 1.0]),
    ];
    if swap {
        uses.reverse();
    }
    let slopes = Surface::Nurbs(Arc::new(net(1).with_stated_period(round).unwrap()));
    d.add_face(FaceRecord::new(
        slopes,
        [over, over],
        vec![LoopRecord::new(uses)],
    ))
    .unwrap();
    d.finish(&doc).map_err(|u| u.cause).unwrap().0
}

fn crossings(b: &Brep) -> usize {
    let doc = Document::with_resolution(b.resolution());
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::default(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let f = faces_cross(b, &mut cx).unwrap();
    assert!(f.undecided.is_empty(), "{:?}", f.undecided);
    assert!(
        f.list
            .iter()
            .all(|x| matches!(x, Finding::FacesCross { .. })),
        "{:?}",
        f.list
    );
    f.list.len()
}

/// The rows whose count of crossings is not `want`, over either cut and either way round.
fn others(rows: &[[f64; 2]], want: usize) -> Vec<String> {
    let mut out = Vec::new();
    for &at in rows {
        for swap in [false, true] {
            for moved in [true, false] {
                let got = crossings(&ridge(at, moved, swap));
                if got != want {
                    out.push(format!("{at:?} moved {moved} swap {swap}: {got}"));
                }
            }
        }
    }
    out
}

#[test]
fn a_ridge_through_a_floor_crosses_it_wherever_its_net_is_cut() {
    let rows = [
        [-1e-13, 1e-6],
        [-1e-12, 1e-6],
        [-3e-12, 1e-6],
        [-1e-9, 1e-6],
        [-1e-9, -1e-9],
        [-1e-3, -1e-3],
    ];
    let wrong = others(&rows, 1);
    assert!(wrong.is_empty(), "{wrong:#?}");
}

#[test]
fn a_ridge_above_the_floor_is_clean_wherever_its_net_is_cut() {
    let rows = [[1e-12, 1e-6], [1e-6, 1e-12], [1e-3, 1e-3]];
    let wrong = others(&rows, 0);
    assert!(wrong.is_empty(), "{wrong:#?}");
}

#[test]
fn a_ridge_meeting_only_the_plane_rim_still_crosses_if_the_plane_extends() {
    for swap in [false, true] {
        for moved in [false, true] {
            let at = |bottom| ridge_from([-1e-3; 2], moved, swap, bottom);
            assert_eq!(crossings(&at(1.)), 0);
            assert_eq!(crossings(&at(1. - 1e-4)), 1);
        }
    }
}
