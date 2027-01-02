// Written for solidcorex. Apache-2.0.
//! Faces whose own boundary crosses itself or runs along itself (PF776), as sheets of one
//! plane or cylinder face with the truth by construction.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::expect_used
)]

use std::f64::consts::TAU;
use std::sync::Arc;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeId, EdgeShape, FaceRecord, RegionId, ShellRecord,
    VertexId, VertexRecord,
};
use scx_check::{
    CheckError, Finding, Findings, Scope, Undecided, Why, check, loops_cross, loops_cross_beside,
};
use scx_curve::{Circle, Curve, Hyperbola, Line, Parabola};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Recorded};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_surface::{Cylinder, Plane, Surface, Torus};

fn recorded(mm: f64) -> Option<Arc<Recorded>> {
    Some(Arc::new(Recorded {
        acc: Accuracy::new(Length::from_mm(mm)).unwrap(),
        basis: Basis::Measured,
    }))
}

/// A sheet of one face, built edge by edge.
pub(crate) struct Sheet {
    d: Draft,
    v: Vec<VertexId>,
    /// Every edge gets this recorded accuracy.
    acc: Option<f64>,
}

type Use = (EdgeId, Sense);

impl Sheet {
    fn new(points: &[[f64; 3]]) -> Self {
        let mut d = Draft::new();
        let v = points
            .iter()
            .map(|&[x, y, z]| {
                d.add_vertex(VertexRecord::new(Point3::new(x, y, z)))
                    .unwrap()
            })
            .collect();
        Self { d, v, acc: None }
    }

    fn edge(&mut self, curve: Curve, lo: f64, hi: f64, a: usize, b: usize) -> EdgeId {
        let interval = Extent1d::new(lo, hi).unwrap();
        let mut e = EdgeGeom::new(EdgeShape::Curve { curve, interval }, [self.v[a], self.v[b]]);
        e.accuracy = self.acc.and_then(recorded);
        self.d.add_edge(e).unwrap()
    }

    fn line(&mut self, a: usize, b: usize) -> Use {
        let p = |i: usize| self.d.vertex(self.v[i]).unwrap().point();
        let (p, q) = (p(a), p(b));
        let c = Curve::Line(Line::new(p, q - p).unwrap());
        (self.edge(c, 0.0, 1.0, a, b), Sense::Forward)
    }

    /// The arc of radius `r` about `c` in the plane z = `c[2]`, from angle `lo` up to `hi`.
    fn arc(&mut self, c: [f64; 3], r: f64, lo: f64, hi: f64, a: usize, b: usize) -> Use {
        let f = Frame::new(Point3::new(c[0], c[1], c[2]), Vec3::Z, Vec3::X).unwrap();
        let c = Curve::Circle(Circle::new(f, Length::from_mm(r), Sense::Forward).unwrap());
        (self.edge(c, lo, hi, a, b), Sense::Forward)
    }

    fn on(mut self, surface: &Surface, loops: &[Vec<Use>]) -> Brep {
        let doc = Document::default();
        let shell = self
            .d
            .add_shell(ShellRecord::new(RegionId::OUTSIDE))
            .unwrap();
        let loops = self.d.exact_loops(surface, loops, &doc).unwrap();
        self.d
            .add_face(FaceRecord::new(surface.clone(), [shell, shell], loops))
            .unwrap();
        self.d.finish(&doc).map_err(|u| u.cause).unwrap().0
    }

    fn ring(&mut self, r: &[usize]) -> Vec<Use> {
        (0..r.len())
            .map(|i| self.line(r[i], r[(i + 1) % r.len()]))
            .collect()
    }

    /// The closed polygons through the vertices given by index.
    pub(crate) fn polygons(mut self, rings: &[&[usize]]) -> Brep {
        let loops: Vec<Vec<Use>> = rings.iter().map(|r| self.ring(r)).collect();
        self.on(&plane(), &loops)
    }
}

pub(crate) fn plane() -> Surface {
    Surface::Plane(Plane::new(Frame::WORLD))
}

pub(crate) fn flat(points: &[[f64; 2]]) -> Sheet {
    Sheet::new(&points.iter().map(|&[x, y]| [x, y, 0.0]).collect::<Vec<_>>())
}

fn with<R>(b: &Brep, f: impl FnOnce(&Brep, &mut Cx<'_>) -> R) -> R {
    let doc = Document::with_resolution(b.resolution());
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::default(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(b, &mut cx)
}

fn found(b: &Brep) -> Findings {
    with(b, |b, cx| loops_cross(b, cx).unwrap())
}

fn clean(b: &Brep) {
    let f = found(b);
    assert!(
        f.list.is_empty() && f.undecided.is_empty(),
        "{:?} {:?}",
        f.list,
        f.undecided
    );
}

/// The crossings as (witness, depth lower bound), nothing undecided and nothing else found.
fn crossings(b: &Brep) -> Vec<(Point3, f64)> {
    let f = found(b);
    assert!(f.undecided.is_empty(), "{:?}", f.undecided);
    f.list
        .iter()
        .map(|x| match x {
            Finding::LoopsCross {
                witness,
                depth,
                allowed,
                ..
            } => {
                assert!(depth.lower() > allowed.mm(), "{x:?}");
                (*witness, depth.lower())
            }
            _ => panic!("{x:?}"),
        })
        .collect()
}

#[test]
fn a_bow_tie_crosses_once_and_the_contract_does_not_see_it() {
    let b = flat(&[[0.0, 0.0], [10.0, 10.0], [10.0, 0.0], [0.0, 6.0]]).polygons(&[&[0, 1, 2, 3]]);
    let all = crossings(&b);
    assert_eq!(all.len(), 1, "{all:?}");
    // y = x and y = 6 - 0.6 x meet at x = 3.75.
    assert!(all[0].0.distance(Point3::new(3.75, 3.75, 0.0)) < 1e-9);
    assert!(all[0].1 > 0.5);

    let loops = |s: Scope| {
        with(&b, |b, cx| {
            let f = check(b, cx, s).unwrap();
            f.list
                .iter()
                .filter(|x| matches!(x, Finding::LoopsCross { .. }))
                .count()
        })
    };
    assert_eq!((loops(Scope::Full), loops(Scope::Import)), (1, 0));
}

#[test]
fn clean_boundaries_are_clean() {
    let square = [[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]];
    clean(&flat(&square).polygons(&[&[0, 1, 2, 3]]));
    // A hole, and a narrow spike of one degree between two edges of one vertex.
    let mut p = square.to_vec();
    p.extend([[2.0, 2.0], [2.0, 4.0], [4.0, 2.0]]);
    clean(&flat(&p).polygons(&[&[0, 1, 2, 3], &[4, 5, 6]]));
    clean(&flat(&[[0.0, 0.0], [100.0, 0.0], [100.0, 0.01]]).polygons(&[&[0, 1, 2]]));
}

#[test]
fn a_stop_ends_it_cancelled() {
    let b = flat(&[[0.0, 0.0], [10.0, 0.0], [10.0, 10.0]]).polygons(&[&[0, 1, 2]]);
    let (doc, settings) = (Document::default(), Settings::new());
    let (mut scratch, stop) = (Scratch::default(), Stop::new());
    stop.set();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    assert_eq!(loops_cross(&b, &mut cx), Err(CheckError::Cancelled));
}

#[test]
fn a_hole_that_pokes_through_the_outline_crosses_it_twice() {
    let b = flat(&[
        [0.0, 0.0],
        [10.0, 0.0],
        [10.0, 10.0],
        [0.0, 10.0],
        [8.0, 4.0],
        [8.0, 6.0],
        [12.0, 5.0],
    ])
    .polygons(&[&[0, 1, 2, 3], &[4, 5, 6]]);
    let mut y: Vec<f64> = crossings(&b).iter().map(|(p, _)| p.y).collect();
    y.sort_by(f64::total_cmp);
    assert_eq!(y.len(), 2);
    assert!(
        (y[0] - 4.5).abs() < 1e-9 && (y[1] - 5.5).abs() < 1e-9,
        "{y:?}"
    );
}

/// A square whose right side a triangle's tip pokes `delta` past; every edge recorded 1e-3.
fn poke(delta: f64) -> Brep {
    let mut s = flat(&[
        [0.0, 0.0],
        [10.0, 0.0],
        [10.0, 10.0],
        [0.0, 10.0],
        [8.0, 3.0],
        [8.0, 7.0],
        [10.0 + delta, 5.0],
    ]);
    s.acc = Some(1e-3);
    s.polygons(&[&[0, 1, 2, 3], &[4, 5, 6]])
}

#[test]
fn a_crossing_is_one_only_past_both_allowances() {
    // The allowance is the sum of the two edges' reaches, 2e-3.
    clean(&poke(-1e-4));
    clean(&poke(0.0));
    clean(&poke(1e-3));
    clean(&poke(1.9e-3));
    assert_eq!(crossings(&poke(2.5e-3)).len(), 2);
    assert_eq!(crossings(&poke(1.0)).len(), 2);
}

/// The overlaps as (ends, length's lower bound), nothing undecided and nothing else found.
fn overlaps(b: &Brep) -> Vec<([Point3; 2], f64)> {
    let f = found(b);
    assert!(f.undecided.is_empty(), "{:?}", f.undecided);
    f.list
        .iter()
        .map(|x| match x {
            Finding::EdgesOverlap { ends, length, .. } => (*ends, length.lower()),
            _ => panic!("{x:?}"),
        })
        .collect()
}

#[test]
fn a_boundary_that_runs_back_along_itself_is_an_overlap() {
    // The side from x = 10 to 4 and the next back to 8.
    let b = flat(&[
        [0.0, 0.0],
        [10.0, 0.0],
        [10.0, 10.0],
        [4.0, 10.0],
        [8.0, 10.0],
        [8.0, 20.0],
        [0.0, 20.0],
    ])
    .polygons(&[&[0, 1, 2, 3, 4, 5, 6]]);
    let all = overlaps(&b);
    assert_eq!(all.len(), 1, "{all:?}");
    let mut x = all[0].0.map(|p| p.x);
    x.sort_by(f64::total_cmp);
    assert!(
        (x[0] - 4.0).abs() < 1e-9 && (x[1] - 8.0).abs() < 1e-9 && (all[0].1 - 4.0).abs() < 1e-6
    );
}

#[test]
fn a_hole_whose_side_lies_on_the_outline_is_an_overlap() {
    let b = flat(&[
        [0.0, 0.0],
        [10.0, 0.0],
        [10.0, 10.0],
        [0.0, 10.0],
        [10.0, 3.0],
        [8.0, 5.0],
        [10.0, 7.0],
    ])
    .polygons(&[&[0, 1, 2, 3], &[4, 5, 6]]);
    let all = overlaps(&b);
    assert_eq!(all.len(), 1, "{all:?}");
    assert!((all[0].1 - 4.0).abs() < 1e-6);
}

/// Within the wider reach the two sides are one line; past it they are two, though the sum of
/// the reaches covers the gap, and they don't cross.
#[test]
fn a_hole_whose_side_runs_beside_the_outline_is_an_overlap_only_within_one_reach() {
    let beside = |gap: f64| {
        let mut s = flat(&[
            [0.0, 0.0],
            [10.0, 0.0],
            [10.0, 10.0],
            [0.0, 10.0],
            [10.0 - gap, 3.0],
            [8.0, 5.0],
            [10.0 - gap, 7.0],
        ]);
        s.acc = Some(1e-3);
        s.polygons(&[&[0, 1, 2, 3], &[4, 5, 6]])
    };
    assert_eq!(overlaps(&beside(0.9e-3)).len(), 1);
    for gap in [1.02e-3, 1.5e-3, 1.99e-3, 2.5e-3] {
        clean(&beside(gap));
    }
}

/// A hair into the face: the outline goes from a corner to a point and back by another edge.
/// Two bodies' faces that meet this one along a line leave the same records, so it is
/// undecided; `Draft::finish` refuses the same two edges as a loop of their own.
#[test]
fn two_edges_along_each_other_with_the_same_vertices_stay_undecided() {
    let b = flat(&[
        [0.0, 0.0],
        [10.0, 0.0],
        [10.0, 10.0],
        [0.0, 10.0],
        [5.0, 5.0],
    ])
    .polygons(&[&[0, 1, 2, 4, 2, 3]]);
    let f = found(&b);
    assert!(f.list.is_empty(), "{:?}", f.list);
    assert!(
        matches!(
            f.undecided[..],
            [Undecided::LoopsCross {
                why: Why::Contact,
                ..
            }]
        ),
        "{:?}",
        f.undecided
    );
}

/// A round wall of radius 5 all the way round, its two ends on one ruling: the same two
/// vertices, two edges (a hole that touches another).
#[test]
fn a_wall_that_touches_itself_along_a_ruling_is_no_finding() {
    let mut s = Sheet::new(&[[5.0, 0.0, 0.0], [5.0, 0.0, 8.0]]);
    let low = s.arc([0.0; 3], 5.0, 0.0, TAU, 0, 0);
    let up = s.line(0, 1);
    let high = s.arc([0.0, 0.0, 8.0], 5.0, 0.0, TAU, 1, 1);
    let back = s.line(0, 1);
    let wall = Surface::Cylinder(
        Cylinder::new(Frame::WORLD, Length::from_mm(5.0), Sense::Forward).unwrap(),
    );
    let b = s.on(
        &wall,
        &[vec![
            low,
            up,
            (high.0, Sense::Reversed),
            (back.0, Sense::Reversed),
        ]],
    );
    let f = found(&b);
    assert!(f.is_clean(), "{f:?}");
}

/// A region under an arc of radius 10 that comes down to `y = sag` above the line y = 0 it
/// faces, every edge recorded 1e-3.
fn dip(sag: f64) -> Brep {
    let (r, h) = (10.0, 1.0);
    // The arc's centre is r above its lowest point.
    let (cy, half) = (sag + r, fmath::acos((r - h) / r));
    let (x, y) = (r * fmath::sin(half), cy - r * fmath::cos(half));
    let mut s = flat(&[
        [-20.0, 0.0],
        [20.0, 0.0],
        [20.0, y],
        [x, y],
        [-x, y],
        [-20.0, y],
    ]);
    s.acc = Some(1e-3);
    let down = -0.25 * TAU;
    let ring = [
        s.line(0, 1),
        s.line(1, 2),
        s.line(2, 3),
        {
            let (e, _) = s.arc([0.0, cy, 0.0], r, down - half, down + half, 4, 3);
            (e, Sense::Reversed)
        },
        s.line(4, 5),
        s.line(5, 0),
    ];
    s.on(&plane(), &[ring.to_vec()])
}

#[test]
fn a_tangent_contact_is_no_crossing() {
    for sag in [1e-2, 1e-3, 1e-6, 0.0, -1e-6, -1e-3, -1.9e-3] {
        clean(&dip(sag));
    }
    assert_eq!(crossings(&dip(-2.5e-3)).len(), 2);
    assert_eq!(crossings(&dip(-0.5)).len(), 2);
}

/// Two arcs of one radius with centres `off` apart that leave one vertex almost together.
#[test]
fn arcs_that_leave_a_vertex_almost_together_are_clear() {
    for off in [1e-4, 1e-3, 1e-1] {
        let r = 5.0;
        // Both circles pass the points (off / 2, +-k).
        let k = f64::sqrt(r * r - 0.25 * off * off);
        let t = fmath::atan2(k, 0.5 * off);
        // The first from the shared point down to (r, 0), the second to (off + r, 0).
        let mut s = flat(&[[0.5 * off, k], [r, 0.0], [off + r, 0.0]]);
        let a = s.arc([0.0; 3], r, 0.0, t, 1, 0);
        let b = s.arc([off, 0.0, 0.0], r, 0.0, TAU / 2.0 - t, 2, 0);
        let close = s.line(1, 2);
        let body = s.on(&plane(), &[vec![(a.0, Sense::Reversed), close, b]]);
        clean(&body);
    }
}

/// A lens `wide` at its middle between two arcs of one radius over a chord `long`, their centres on either side.
fn lens(long: f64, wide: f64) -> Brep {
    let (half, sag) = (0.5 * long, 0.5 * wide);
    let r = (half * half + sag * sag) / (2.0 * sag);
    let (up, a) = (0.25 * TAU, fmath::asin(half / r));
    let mut s = flat(&[[0.0, 0.0], [long, 0.0]]);
    let low = s.arc([half, r - sag, 0.0], r, -up - a, -up + a, 0, 1);
    let high = s.arc([half, sag - r, 0.0], r, up - a, up + a, 1, 0);
    s.on(&plane(), &[vec![low, high]])
}

/// Centres far off add to what a width may be short of the resolution by and still count as it, by their own
/// rounding and no more: up to 1e8 off, a lens a tenth of the resolution wide, or nine tenths, is still named, and
/// one of the resolution stands.
#[test]
fn far_centres_hide_no_lens_thinner_than_the_resolution() {
    for long in [0.77, 20.0] {
        for (wide, named) in [(1e-6, true), (9e-6, true), (1e-5, false), (1.1e-5, false)] {
            let f = with(&lens(long, wide), |b, cx| {
                check(b, cx, Scope::Full).unwrap()
            });
            let one = |x: &Finding| matches!(x, Finding::EdgesWithinCoincidence { .. });
            let what = format!("{long}, {wide:e}: {:?} {:?}", f.list, f.undecided);
            assert_eq!(f.list.iter().any(one), named, "{what}");
            assert!(
                named || f.list.is_empty() && f.undecided.is_empty(),
                "{what}"
            );
        }
    }
}

/// A plate 40 x 30 whose bottom side touches a round hole of radius 10 at the origin, the
/// face's one loop passing that vertex twice: in along the bottom, round the hole, out along
/// the bottom. The hole's circle is split `turn` radians round from the touch (a boss's seam
/// a little off a round's touch, row PF1693), every edge recorded 1e-3.
fn touched(turn: f64) -> Brep {
    let (r, down) = (10.0, -0.25 * TAU);
    let mut s = Sheet::new(&[
        [-20.0, 0.0, 0.0],
        [0.0, 0.0, 0.0],
        [20.0, 0.0, 0.0],
        [20.0, 30.0, 0.0],
        [-20.0, 30.0, 0.0],
        [r * fmath::sin(turn), r - r * fmath::cos(turn), 0.0],
    ]);
    s.acc = Some(1e-3);
    let c = [0.0, r, 0.0];
    // Round the hole clockwise from the touch, so the face is on its left.
    let hole = if turn < 0.0 {
        let short = s.arc(c, r, down + turn, down, 5, 1);
        let long = s.arc(c, r, down - TAU, down + turn, 1, 5);
        [short.0, long.0]
    } else {
        let long = s.arc(c, r, down + turn - TAU, down, 5, 1);
        let short = s.arc(c, r, down, down + turn, 1, 5);
        [long.0, short.0]
    };
    let mut ring = vec![s.line(0, 1)];
    ring.extend(hole.map(|e| (e, Sense::Reversed)));
    ring.extend([s.line(1, 2), s.line(2, 3), s.line(3, 4), s.line(4, 0)]);
    s.on(&plane(), &[ring])
}

/// The hole's short edge, from the touch to the split, lies within the bottom's reach all
/// along and is longer than ten reaches, but the two leave the touch one way and part: a
/// contact, as with the circle whole (row PF1693). A boundary that runs back along itself
/// from a vertex is an overlap still (`a_boundary_that_runs_back_along_itself_is_an_overlap`).
#[test]
fn a_contact_cut_short_by_a_vertex_is_no_overlap() {
    for turn in [5e-3, -5e-3, 1e-2, -1e-2] {
        clean(&touched(turn));
    }
}

/// The same plate, its hole one whole circle from the touch round to it or, `halves`, split across from
/// the touch too. The bottom has a vertex `x` beside the touch and goes on from there along itself or,
/// `down`, square to itself, a turn at that vertex. The hole leans by `lean` radians about the touch, so
/// that it crosses the bottom there and again `20 sin(lean)` on.
fn touched_whole(x: f64, lean: f64, down: bool, halves: bool, forward: bool) -> Brep {
    let r = 10.0;
    let side = x.signum();
    let far = if down { [x, -5.0] } else { [20.0 * side, 0.0] };
    let c = [r * fmath::sin(lean), r * fmath::cos(lean), 0.0];
    let at = -0.25 * TAU - lean;
    let mut points = vec![
        [-20.0 * side, 0.0, 0.0],
        [0.0, 0.0, 0.0],
        [x, 0.0, 0.0],
        [far[0], far[1], 0.0],
        [20.0 * side, if down { far[1] } else { 10.0 }, 0.0],
        [20.0 * side, 30.0, 0.0],
        [-20.0 * side, 30.0, 0.0],
    ];
    if halves {
        points.push([2.0 * c[0], 2.0 * c[1], 0.0]);
    }
    let mut s = Sheet::new(&points);
    s.acc = Some(1e-3);
    let back = |u: Vec<Use>| -> Vec<Use> {
        let turned = |(e, sense)| match sense {
            Sense::Forward => (e, Sense::Reversed),
            Sense::Reversed => (e, Sense::Forward),
        };
        u.into_iter().rev().map(turned).collect()
    };
    // the hole counter-clockwise from the touch, whichever way its circle runs
    let up = if halves {
        let half = 0.5 * TAU;
        vec![
            s.arc(c, r, at, at + half, 1, 7),
            s.arc(c, r, at + half, at + TAU, 7, 1),
        ]
    } else if forward {
        vec![s.arc(c, r, at, at + TAU, 1, 1)]
    } else {
        let f = Frame::new(Point3::new(c[0], c[1], 0.0), -Vec3::Z, Vec3::X).unwrap();
        let round = Curve::Circle(Circle::new(f, Length::from_mm(r), Sense::Forward).unwrap());
        vec![(s.edge(round, -at, TAU - at, 1, 1), Sense::Reversed)]
    };
    // the outline from the far corner on the other side, by the touch, the hole and the vertex
    let hole = if side > 0.0 { back(up) } else { up };
    let mut ring = vec![s.line(0, 1)];
    ring.extend(hole);
    ring.extend([[1, 2], [2, 3], [3, 4], [4, 5], [5, 6], [6, 0]].map(|[a, b]| s.line(a, b)));
    let ring = if side > 0.0 { ring } else { back(ring) };
    s.on(&plane(), &[ring])
}

/// The piece of the bottom from the touch to the vertex lies within the hole's reach all along, and starts
/// where the whole circle both starts and ends: a contact still (row PF11409, two rounds that touch one
/// edge from its two faces).
#[test]
fn a_contact_with_a_whole_circle_cut_short_by_a_vertex_is_no_overlap() {
    for x in [0.05, 0.1, -0.05, -0.1] {
        for (halves, forward) in [(true, true), (false, true), (false, false)] {
            clean(&touched_whole(x, 0.0, false, halves, forward));
        }
    }
}

/// And what is wrong at a whole circle's own vertex is found as it is with the circle split across from
/// it: a hole that leans over the bottom crosses it, on the piece or past it (4.5e-3 deep at the least,
/// where 2e-3 is allowed; a piece of 0.02 lies within the hole's reach whole), and a boundary that turns
/// where the piece ends lies along the hole up to there.
#[test]
fn what_is_wrong_at_a_whole_circles_own_vertex_is_found() {
    for side in [1.0, -1.0] {
        for (x, lean) in [(0.02, 0.03), (0.05, 0.05), (3.0, 0.05), (3.0, 0.03)] {
            for forward in [true, false] {
                let told = |halves| {
                    found(&touched_whole(
                        x * side,
                        lean * side,
                        false,
                        halves,
                        forward,
                    ))
                };
                let (whole, split) = (told(false), told(true));
                let crosses = |f: &Findings| {
                    let is = |x: &&Finding| matches!(x, Finding::LoopsCross { .. });
                    f.list.iter().filter(is).count()
                };
                let case =
                    format!("vertex {x}, lean {lean}, side {side}: {whole:?}, split {split:?}");
                assert!(crosses(&whole) > 0, "{case}");
                assert_eq!(crosses(&whole), crosses(&split), "{case}");
            }
        }
        for forward in [true, false] {
            let told = |halves| overlaps(&touched_whole(0.1 * side, 0.0, true, halves, forward));
            let (whole, split) = (told(false), told(true));
            assert_eq!(
                (whole.len(), split.len()),
                (1, 1),
                "side {side}: {whole:?} {split:?}"
            );
        }
    }
}

/// A cubic with `points` as Bezier control points.
fn cubic(points: [[f64; 2]; 4]) -> Curve {
    bezier(points.map(|[x, y]| [x, y, 0.0]))
}

fn bezier(points: [[f64; 3]; 4]) -> Curve {
    let p = points.to_vec();
    let knots = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    Curve::Nurbs(Arc::new(NurbsCurve::<3>::new(knots, p, None).unwrap()))
}

/// How the edge back leaves the side it runs along: by `off` at its far end, at an even
/// rate, or as the square of the way.
#[derive(Clone, Copy, Debug)]
enum Leaves {
    Straight(f64),
    Bent(f64),
}

/// A plate 100 x 40 whose side x = 100 goes up to y = 40, the boundary then running back down
/// it by a cubic of length `long` before it leaves for x = 0 (row PF6521: a round's rail on
/// the end cap's far edge).
fn spiked(long: f64, leaves: Leaves) -> Brep {
    spiked_from(0.0, long, leaves)
}

/// [`spiked`] with the plate's left side at `left`.
fn spiked_from(left: f64, long: f64, leaves: Leaves) -> Brep {
    let (off, poles) = match leaves {
        Leaves::Straight(d) => (d, [0.0, d / 3.0, 2.0 * d / 3.0, d]),
        Leaves::Bent(d) => (d, [0.0, 0.0, d / 3.0, d]),
    };
    let low = 40.0 - long;
    let mut s = flat(&[
        [left, 0.0],
        [100.0, 0.0],
        [100.0, 40.0],
        [100.0 + off, low],
        [left, low],
    ]);
    let c = cubic([0_u8, 1, 2, 3].map(|i| {
        [
            100.0 + poles[usize::from(i)],
            40.0 - long * f64::from(i) / 3.0,
        ]
    }));
    let back = (s.edge(c, 0.0, 1.0, 2, 3), Sense::Forward);
    let ring = vec![s.line(0, 1), s.line(1, 2), back, s.line(3, 4), s.line(4, 0)];
    s.on(&plane(), &[ring])
}

/// One edge lies along the other, whatever the last bits of its poles say, for as long as the
/// run is. The first is the body PF6521 found, 1.4e-14 out of line over 20 mm, which the
/// crossing rules read as clear.
#[test]
fn a_boundary_that_runs_back_a_rounding_out_of_line_is_an_overlap() {
    let hair = 1.4e-14;
    for long in [0.5, 2.0, 20.0, 39.0] {
        for off in [0.0, hair, 1e-12, 1e-9] {
            for off in [off, -off] {
                for leaves in [Leaves::Straight(off), Leaves::Bent(off)] {
                    let all = overlaps(&spiked(long, leaves));
                    assert_eq!(all.len(), 1, "{long} {leaves:?}: {all:?}");
                    assert!((all[0].1 - long).abs() < 1e-6, "{long} {leaves:?}: {all:?}");
                }
            }
        }
    }
}

/// The run ends at a sharp turn with the edges a hundredth of a reach apart: the face's width
/// says nothing of it (row PF6521).
#[test]
fn a_boundary_that_runs_back_is_an_overlap_however_wide_the_face() {
    for left in [60.0, 0.0, -100.0] {
        for off in [1e-7, 5e-6] {
            for leaves in [Leaves::Straight(-off), Leaves::Bent(-off)] {
                let all = overlaps(&spiked_from(left, 1.0, leaves));
                assert_eq!(all.len(), 1, "{left} {leaves:?}: {all:?}");
                assert!((all[0].1 - 1.0).abs() < 1e-6, "{left} {leaves:?}: {all:?}");
            }
        }
    }
}

/// A plate 100 x 40 whose boundary runs back down the side x = 100 for 0.1, steps in by `step`
/// (0: no step) and leaves for (99.8, 19.9); every edge recorded `acc`, the sheet moved by `by`.
fn stepped(step: f64, acc: f64, by: [f64; 2]) -> Brep {
    let mut p = vec![[0.0, 0.0], [100.0, 0.0], [100.0, 40.0], [99.9999, 39.9]];
    if step > 0.0 {
        p.push([99.9999 - step, 39.9]);
    }
    p.extend([[99.7999 - step, 19.9], [0.0, 19.9]]);
    let ring: Vec<usize> = (0..p.len()).collect();
    let mut s = flat(
        &p.iter()
            .map(|[x, y]| [x + by[0], y + by[1]])
            .collect::<Vec<_>>(),
    );
    s.acc = Some(acc);
    s.polygons(&[&ring])
}

/// The run of 0.1 stays within 1e-4 of the side and ends in a turn. Where the edges' accuracy
/// leaves the turn open it is undecided, never clean (t2's review of row PF6521).
#[test]
fn a_turn_the_accuracy_could_excuse_is_undecided_and_never_clean() {
    for by in [[0.0, 0.0], [1e4, -3e4]] {
        for (step, acc, told) in [
            (0.0015, 0.001, false),
            (0.0015, 0.0002, true),
            (0.003, 0.001, true),
            (0.0, 0.001, false),
            (0.0, 0.0002, true),
        ] {
            let f = found(&stepped(step, acc, by));
            let what = format!("{step} {acc} {by:?}: {:?} {:?}", f.list, f.undecided);
            if told {
                assert!(f.undecided.is_empty(), "{what}");
                let [Finding::EdgesOverlap { length, .. }] = &f.list[..] else {
                    panic!("{what}")
                };
                assert!((length.lower() - 0.1).abs() < 1e-6, "{what}");
            } else {
                assert!(f.list.is_empty(), "{what}");
                let [Undecided::LoopsCross { near, .. }] = f.undecided[..] else {
                    panic!("{what}")
                };
                let end = Point3::new(99.9999 + by[0], 39.9 + by[1], 0.0);
                assert!(near.distance(end) < 1e-3, "{what}");
            }
        }
    }
}

/// A run is reported past ten reaches (1e-4 here) and not under, wherever the plate lies.
#[test]
fn an_overlap_is_longer_than_ten_reaches() {
    for left in [0.0, 60.0] {
        for (long, many) in [
            (0.9e-4, 0),
            (0.99e-4, 0),
            (1.01e-4, 1),
            (1.1e-4, 1),
            (2e-4, 1),
        ] {
            let f = found(&spiked_from(left, long, Leaves::Straight(0.0)));
            let what = format!("{left} {long:e}: {:?} {:?}", f.list, f.undecided);
            assert_eq!(f.list.len(), many, "{what}");
            // Under it the crossing search cannot tell the two edges apart, and says so.
            assert_eq!(f.undecided.len(), 1 - many, "{what}");
        }
    }
}

/// A side with a vertex at y = 20, the boundary running back down it from y = 40 to there. It
/// goes on from there by a cubic whose first handle is of no length, so it starts with no
/// speed: `x` and `y` go as the square of its parameter.
fn from_rest(to: [f64; 2], by: [f64; 2]) -> Brep {
    let at = |[x, y]: [f64; 2]| [x + by[0], y + by[1]];
    let (start, end) = ([100.0, 20.0], to);
    let mut s = flat(&[
        at([0.0, 0.0]),
        at([100.0, 0.0]),
        at([100.0, 40.0]),
        at(start),
        at(end),
        at([0.0, end[1]]),
    ]);
    let near = [
        end[0] + (start[0] - end[0]) / 3.0,
        end[1] + (start[1] - end[1]) / 3.0,
    ];
    let c = cubic([at(start), at(start), at(near), at(end)]);
    let on = (s.edge(c, 0.0, 1.0, 3, 4), Sense::Forward);
    let ring = vec![
        s.line(0, 1),
        s.line(1, 2),
        s.line(2, 3),
        on,
        s.line(4, 5),
        s.line(5, 0),
    ];
    s.on(&plane(), &[ring])
}

/// An edge that starts with no speed is not over where it starts: turning there it ends the
/// run, and going on along the side it is never passed over as if it had ended.
#[test]
fn an_edge_that_starts_from_rest_is_read_to_its_end() {
    for by in [[0.0, 0.0], [1e4, -3e4]] {
        let f = found(&from_rest([50.0, 20.0], by));
        assert!(f.undecided.is_empty(), "{by:?}: {:?}", f.undecided);
        assert!(
            matches!(&f.list[..], [Finding::EdgesOverlap { length, .. }]
                if (length.lower() - 20.0).abs() < 1e-6),
            "{by:?}: {:?}",
            f.list
        );
        // On down the side for 10, then square off it.
        let f = found(&from_rest([100.0, 10.0], by));
        assert!(
            !(f.list.is_empty() && f.undecided.is_empty()),
            "{by:?}: clean"
        );
    }
}

/// The answers do not turn on where the plate lies.
#[test]
fn a_run_reads_the_same_wherever_the_plate_lies() {
    for left in [-1e4, -100.0, 0.0] {
        let by = |off| spiked_from(left, 20.0, Leaves::Straight(off));
        for off in [0.0, 1.4e-14, -5e-6] {
            assert_eq!(overlaps(&by(off)).len(), 1, "{left} {off:e}");
        }
        clean(&by(-1e-4));
    }
}

/// The controls: an edge that leaves the side by more than a reach, however slowly it starts.
#[test]
fn an_edge_that_leaves_the_side_it_starts_along_is_no_overlap() {
    // To the face's inside (x < 100), so the boundary does not cross itself.
    for long in [2.0, 20.0, 39.0] {
        for off in [-1e-4, -1e-2] {
            clean(&spiked(long, Leaves::Straight(off)));
            clean(&spiked(long, Leaves::Bent(off)));
        }
    }
    // Within a reach all along and then a sharp turn: the edge does not leave the side, its
    // end does.
    for leaves in [Leaves::Straight(-5e-6), Leaves::Bent(-5e-6)] {
        assert_eq!(overlaps(&spiked(0.5, leaves)).len(), 1, "{leaves:?}");
    }
}

/// The plate of [`touched`] with a hole of radius 1000 cut off by a chord 0.01 radians either
/// side of the touch, its boundary on the right split `splits` along from the touch, every
/// edge recorded 1e-3.
fn segment(splits: &[f64]) -> Brep {
    let (r, down) = (1000.0, -0.25 * TAU);
    let at = |a: f64| [r * fmath::sin(a), r - r * fmath::cos(a), 0.0];
    let mut points = vec![
        [-20.0, 0.0, 0.0],
        [0.0, 0.0, 0.0],
        [20.0, 0.0, 0.0],
        [20.0, 30.0, 0.0],
        [-20.0, 30.0, 0.0],
        at(-0.01),
        at(0.01),
    ];
    points.extend(splits.iter().map(|l| at(l / r)));
    let mut s = Sheet::new(&points);
    s.acc = Some(1e-3);
    let c = [0.0, r, 0.0];
    let left = s.arc(c, r, down - 0.01, down, 5, 1);
    let mut ring = vec![s.line(0, 1), (left.0, Sense::Reversed), s.line(5, 6)];
    // Back to the touch, from the far end.
    let mut stops: Vec<(f64, usize)> = vec![(0.0, 1)];
    stops.extend(splits.iter().enumerate().map(|(i, l)| (l / r, 7 + i)));
    stops.push((0.01, 6));
    for w in stops.windows(2).rev() {
        let ((a, i), (b, j)) = (w[0], w[1]);
        let (e, _) = s.arc(c, r, down + a, down + b, i, j);
        ring.push((e, Sense::Reversed));
    }
    ring.extend([s.line(1, 2), s.line(2, 3), s.line(3, 4), s.line(4, 0)]);
    s.on(&plane(), &[ring])
}

/// One touch, wherever and however often the circle is split (rows PF1693, PF6521).
#[test]
fn a_touch_is_no_overlap_wherever_the_circle_is_split() {
    clean(&segment(&[]));
    for long in [0.011, 0.015, 0.025, 0.05, 0.2, 1.0, 5.0] {
        clean(&segment(&[long]));
    }
    clean(&segment(&[0.015, 0.03]));
    clean(&segment(&[0.015, 0.03, 0.05, 0.2, 1.0, 1.4]));
}

/// The plate of [`segment`] with a conic of the same curvature at the touch in the circle's place, its
/// ends 10 either side of the touch: the parabola of focal distance 500, or the hyperbola of semi-axes
/// 10 and 100.
fn open_segment(hyperbola: bool, splits: &[f64]) -> Brep {
    // the conic's parameter `x` from the touch
    let at = |x: f64| {
        if hyperbola {
            fmath::asinh(x / 100.0)
        } else {
            x / 1000.0
        }
    };
    let len = Length::from_mm;
    let down = if hyperbola { -10.0 } else { 0.0 };
    // opening along y, and running along x
    let frame = Frame::new(Point3::new(0.0, down, 0.0), -Vec3::Z, Vec3::Y).unwrap();
    let conic = if hyperbola {
        Curve::Hyperbola(Hyperbola::new(frame, len(10.0), len(100.0), Sense::Forward).unwrap())
    } else {
        Curve::Parabola(Parabola::new(frame, len(500.0), Sense::Forward).unwrap())
    };
    let on = |x: f64| {
        let p = conic.point(at(x));
        assert!((p.x - x).abs() < 1e-12 && p.y >= -1e-12, "{p:?}");
        [p.x, p.y, 0.0]
    };
    let mut points = vec![
        [-20.0, 0.0, 0.0],
        [0.0, 0.0, 0.0],
        [20.0, 0.0, 0.0],
        [20.0, 30.0, 0.0],
        [-20.0, 30.0, 0.0],
        on(-10.0),
        on(10.0),
    ];
    points.extend(splits.iter().map(|&x| on(x)));
    let mut s = Sheet::new(&points);
    s.acc = Some(1e-3);
    let left = s.edge(conic.clone(), at(-10.0), at(0.0), 5, 1);
    let mut ring = vec![s.line(0, 1), (left, Sense::Reversed), s.line(5, 6)];
    let mut stops: Vec<(f64, usize)> = vec![(0.0, 1)];
    stops.extend(splits.iter().enumerate().map(|(i, &x)| (x, 7 + i)));
    stops.push((10.0, 6));
    for w in stops.windows(2).rev() {
        let ((a, i), (b, j)) = (w[0], w[1]);
        let e = s.edge(conic.clone(), at(a), at(b), i, j);
        ring.push((e, Sense::Reversed));
    }
    ring.extend([s.line(1, 2), s.line(2, 3), s.line(3, 4), s.line(4, 0)]);
    s.on(&plane(), &[ring])
}

/// The same touch of a parabola and of a hyperbola: a piece of one that ends beside the side, within its
/// reach all along, has opened from it by more than its rounding (row PF7022: a lens between two
/// chamfers closes on a hyperbola, cut there by a chamfer's own edge).
#[test]
fn a_touch_is_no_overlap_wherever_an_open_conic_is_split() {
    for hyperbola in [false, true] {
        clean(&open_segment(hyperbola, &[]));
        for x in [0.011, 0.05, 0.2, 1.0, 5.0] {
            clean(&open_segment(hyperbola, &[x]));
        }
        clean(&open_segment(
            hyperbola,
            &[0.015, 0.03, 0.05, 0.2, 1.0, 1.4],
        ));
    }
}

/// A plate whose side x = 100 goes up to y = 40, the boundary then running back down it by a
/// line `off` out at its foot, 20 long, and going on from there by the arc of radius 5 that
/// leaves it the same way.
fn rounded_off(off: f64) -> Brep {
    let r = 5.0;
    let turn = fmath::atan2(off, 20.0);
    let (x, y) = (100.0 - off, 20.0);
    // The line heads down and in by `turn`; the arc's centre is square to it on the inside.
    let c = [x - r * fmath::cos(turn), y + r * fmath::sin(turn), 0.0];
    let to = -0.25 * TAU;
    let mut s = flat(&[
        [0.0, 0.0],
        [100.0, 0.0],
        [100.0, 40.0],
        [x, y],
        [c[0], c[1] - r],
        [0.0, c[1] - r],
    ]);
    let round = s.arc(c, r, to, -turn, 4, 3);
    let ring = vec![
        s.line(0, 1),
        s.line(1, 2),
        s.line(2, 3),
        (round.0, Sense::Reversed),
        s.line(4, 5),
        s.line(5, 0),
    ];
    s.on(&plane(), &[ring])
}

/// The boundary goes on where the run ends and leaves the side, and nothing but a rounding says
/// the run itself is not on the side: neither a contact nor an overlap is proved, and the
/// place is told.
#[test]
fn a_run_on_the_side_that_goes_on_and_leaves_it_is_undecided_at_its_end() {
    for off in [0.0, 1.4e-14] {
        let f = found(&rounded_off(off));
        assert!(f.list.is_empty(), "{off:e}: {:?}", f.list);
        let [Undecided::LoopsCross { near, .. }] = f.undecided[..] else {
            panic!("{off:e}: {:?}", f.undecided)
        };
        assert!(
            near.distance(Point3::new(100.0, 20.0, 0.0)) < 1e-9,
            "{off:e}: {near:?}"
        );
    }
}

/// A quarter of a round wall of radius 5 and height 40, its boundary running back down the
/// ruling at 90 degrees by a cubic `off` round from it at its foot.
fn spiked_wall(long: f64, off: f64) -> Brep {
    let (r, low) = (5.0, 40.0 - long);
    let turn = off / r;
    let at = |a: f64, z: f64| [r * fmath::cos(a), r * fmath::sin(a), z];
    let quarter = 0.25 * TAU;
    let mut s = Sheet::new(&[
        at(0.0, 0.0),
        at(quarter, 0.0),
        at(quarter, 40.0),
        at(quarter + turn, low),
        at(0.0, low),
    ]);
    let c = bezier([0, 1, 2, 3].map(|i| {
        let k = f64::from(i) / 3.0;
        at(quarter + turn * k, 40.0 - long * k)
    }));
    let back = (s.edge(c, 0.0, 1.0, 2, 3), Sense::Forward);
    let foot = s.arc([0.0; 3], r, 0.0, quarter, 0, 1);
    let top = s.arc([0.0, 0.0, low], r, 0.0, quarter + turn, 4, 3);
    let ring = vec![
        foot,
        s.line(1, 2),
        back,
        (top.0, Sense::Reversed),
        s.line(4, 0),
    ];
    let wall =
        Surface::Cylinder(Cylinder::new(Frame::WORLD, Length::from_mm(r), Sense::Forward).unwrap());
    s.on(&wall, &[ring])
}

#[test]
fn a_round_wall_s_boundary_that_runs_back_along_a_ruling_is_an_overlap() {
    for long in [0.5, 2.0, 20.0, 39.0] {
        for off in [0.0, 2e-15, -2e-15, 1e-12, -1e-12, 1e-9, -1e-9] {
            let all = overlaps(&spiked_wall(long, off));
            assert_eq!(all.len(), 1, "{long} {off:e}: {all:?}");
            assert!((all[0].1 - long).abs() < 1e-6, "{long} {off:e}: {all:?}");
        }
    }
    for long in [2.0, 20.0, 39.0] {
        clean(&spiked_wall(long, -1e-3));
    }
}

/// A plate under an arc of radius 50, its boundary running back along the arc by one whose
/// radius is `less` shorter and which touches it at the vertex they share.
fn spiked_arc(turn: f64, less: f64) -> Brep {
    let (r, end) = (50.0, 0.3 * TAU);
    let back = end - turn;
    let q = r - less;
    // The second circle's centre, on the shared vertex's radius.
    let c = [less * fmath::cos(end), less * fmath::sin(end), 0.0];
    let mut s = flat(&[
        [0.0, 0.0],
        [r, 0.0],
        [r * fmath::cos(end), r * fmath::sin(end)],
        [c[0] + q * fmath::cos(back), c[1] + q * fmath::sin(back)],
    ]);
    let over = s.arc([0.0; 3], r, 0.0, end, 1, 2);
    let under = s.arc(c, q, back, end, 3, 2);
    let ring = vec![s.line(0, 1), over, (under.0, Sense::Reversed), s.line(3, 0)];
    s.on(&plane(), &[ring])
}

/// Over a turn `t` the two part by `less (1 - cos t)`.
#[test]
fn a_boundary_that_runs_back_along_an_arc_is_an_overlap() {
    for turn in [0.02, 0.2, 1.0] {
        for less in [0.0, 1e-13, -1e-13, 1e-10, -1e-10, 1e-8, -1e-8] {
            let all = overlaps(&spiked_arc(turn, less));
            assert_eq!(all.len(), 1, "{turn} {less:e}: {all:?}");
            assert!(
                (all[0].1 - 50.0 * turn).abs() < 0.02 * 50.0 * turn,
                "{turn} {less:e}: {all:?}"
            );
        }
        clean(&spiked_arc(turn, 1.0));
    }
}

/// A cubic from (0, 0) to (4, 0) over `y = 0`: with its inner poles swapped about it makes a
/// loop of its own.
pub(crate) fn looped(inner: [f64; 2]) -> Brep {
    let mut s = flat(&[[0.0, 0.0], [4.0, 0.0], [4.0, -3.0], [0.0, -3.0]]);
    let c = cubic([[0.0, 0.0], [inner[0], 4.0], [inner[1], 4.0], [4.0, 0.0]]);
    let e = s.edge(c, 0.0, 1.0, 0, 1);
    let ring = vec![
        s.line(3, 2),
        s.line(2, 1),
        (e, Sense::Reversed),
        s.line(0, 3),
    ];
    s.on(&plane(), &[ring])
}

#[test]
fn an_edge_that_crosses_itself_is_found_once() {
    clean(&looped([1.0, 3.0]));
    let all = crossings(&looped([9.0, -5.0]));
    assert_eq!(all.len(), 1, "{all:?}");
    // It is symmetric about x = 2. x - 2 = (2t - 1)(2 - 23 t (1 - t)) vanishes there at
    // t (1 - t) = 2 / 23, where y = 12 t (1 - t).
    assert!(
        all[0].0.distance(Point3::new(2.0, 24.0 / 23.0, 0.0)) < 1e-6,
        "{all:?}"
    );
}

/// The same body with its edges made in other orders.
#[test]
fn the_order_of_the_records_does_not_matter() {
    let points = [
        [0.0, 0.0],
        [10.0, 0.0],
        [10.0, 10.0],
        [0.0, 10.0],
        [8.0, 4.0],
        [8.0, 6.0],
        [12.0, 5.0],
    ];
    let mut want: Option<Vec<[u64; 2]>> = None;
    for turn in 0..4 {
        for flip in [false, true] {
            let outer: Vec<usize> = (0..4).map(|i| (i + turn) % 4).collect();
            let inner: Vec<usize> = (0..3).map(|i| 4 + (i + turn) % 3).collect();
            let mut s = flat(&points);
            let body = if flip {
                let hole = s.ring(&inner);
                let outline = s.ring(&outer);
                s.on(&plane(), &[outline, hole])
            } else {
                s.polygons(&[&outer, &inner])
            };
            let mut got: Vec<[u64; 2]> = crossings(&body)
                .iter()
                .map(|(p, _)| [p.x, p.y].map(|c| (c * 1e9).round() as u64))
                .collect();
            got.sort_unstable();
            assert_eq!(*want.get_or_insert_with(|| got.clone()), got);
        }
    }
}

/// The pin's `round_room_tests`: a 30 x 20 face crosses itself nowhere; with its front edge's
/// curve made the segment from (0, 0) to (30, 25) it crosses the back edge at (24, 20), and the
/// joint at (0, 0) is no crossing.
#[test]
fn an_edge_swung_across_the_face_crosses_its_far_side() {
    let rect = [[0.0, 0.0], [30.0, 0.0], [30.0, 20.0], [0.0, 20.0]];
    clean(&flat(&rect).polygons(&[&[0, 1, 2, 3]]));
    let b = flat(&[[0.0, 0.0], [30.0, 25.0], [30.0, 20.0], [0.0, 20.0]]).polygons(&[&[0, 1, 2, 3]]);
    let all = crossings(&b);
    assert_eq!(all.len(), 1, "{all:?}");
    assert!(all[0].0.distance(Point3::new(24.0, 20.0, 0.0)) < 1e-9);
}

/// The pin's #21270: the meeting of two edges within their vertex's accuracy is the joint. (One
/// past it is no body here: `Draft::finish` refuses it, `GeometryFault::EdgeEndOffVertex`.)
#[test]
fn a_meeting_off_its_vertex_is_the_joint() {
    let mut d = flat(&[[0.0, 0.0], [30.0, 0.0], [30.0, 20.0], [0.0, 20.0]])
        .polygons(&[&[0, 1, 2, 3]])
        .into_draft();
    let v = d
        .vertices()
        .find(|v| v.point().distance(Point3::new(0.0, 0.0, 0.0)) < 1e-9)
        .unwrap()
        .id();
    let v = d.vertex_mut(v).unwrap();
    v.point = Point3::new(0.0, 1e-3, 0.0);
    v.accuracy = recorded(2e-3);
    clean(
        &d.finish(&Document::default())
            .map_err(|u| u.cause)
            .unwrap()
            .0,
    );
}

/// The top half of a thin tube round a wide ring (rig 25115's inner wall, PF1541): its two
/// boundary circles, 3140 long, lie side by side in the plane of the frame at any point
/// and 0.9 apart along the surface's normal. Clear by the pieces' heights; before, by
/// their boxes alone, which part only once the pieces are shorter than the gap, and the
/// pair ran out of pieces (`Why::Ceiling`).
#[test]
fn edges_round_a_thin_tube_are_apart_by_their_heights() {
    let (major, minor) = (500.0, 0.45);
    let mut s = Sheet::new(&[[major + minor, 0.0, 0.0], [major - minor, 0.0, 0.0]]);
    let outer = s.arc([0.0; 3], major + minor, 0.0, TAU, 0, 0);
    let inner = s.arc([0.0; 3], major - minor, 0.0, TAU, 1, 1);
    let f = Frame::new(Point3::new(major, 0.0, 0.0), -Vec3::Y, Vec3::X).unwrap();
    let c = Curve::Circle(Circle::new(f, Length::from_mm(minor), Sense::Forward).unwrap());
    let seam = s.edge(c, 0.0, core::f64::consts::PI, 0, 1);
    let tube = Surface::Torus(
        Torus::new(
            Frame::WORLD,
            Length::from_mm(major),
            Length::from_mm(minor),
            Sense::Forward,
        )
        .unwrap(),
    );
    let b = s.on(
        &tube,
        &[vec![
            outer,
            (seam, Sense::Forward),
            (inner.0, Sense::Reversed),
            (seam, Sense::Reversed),
        ]],
    );
    let f = found(&b);
    assert!(f.is_clean(), "{f:?}");
    assert!(f.spent.work < 100_000, "{}", f.spent.work);
}

/// The wall of a rod of radius `r` and height 5 about the z axis, its seam written before its
/// rims (so the seam is each pair's first edge), every edge within the resolution.
fn thin_rod_wall(r: f64) -> Brep {
    let mut s = Sheet::new(&[[r, 0.0, 0.0], [r, 0.0, 5.0]]);
    let seam = s.line(0, 1);
    let low = s.arc([0.0; 3], r, 0.0, TAU, 0, 0);
    let high = s.arc([0.0, 0.0, 5.0], r, 0.0, TAU, 1, 1);
    let wall =
        Surface::Cylinder(Cylinder::new(Frame::WORLD, Length::from_mm(r), Sense::Forward).unwrap());
    s.on(
        &wall,
        &[vec![
            low,
            seam,
            (high.0, Sense::Reversed),
            (seam.0, Sense::Reversed),
        ]],
    )
}

/// A rod just past the resolution across, as a shell's cavity is (row PF3333): the whole of
/// each rim lies within the allowance of the seam's end, so the seam's pieces beside that end
/// can only meet a rim within the vertex's reach. Decided, not exhausted.
#[test]
fn a_rod_just_past_the_resolution_across_is_decided_beside_its_seam_s_ends() {
    let zone = Document::default().resolution().zone().mm();
    for k in [1.05, 1.5, 2.0, 4.0] {
        let f = found(&thin_rod_wall(k * zone));
        assert!(f.is_clean(), "k {k}: {f:?}");
        assert!(f.spent.work < 10_000, "k {k}: {}", f.spent.work);
    }
}

/// A face between a side along `x` and a polyline over it that crosses it twice, 1e-3 deep, at
/// `x = -1.75e-2` and `-1.25e-2`, and then dips past it by 1e-6 at `x = -5e-3`, closer than the
/// allowance: a place never told from a crossing. The search reads the last half of an edge
/// first, so it leaves the dip open before it comes to the crossings.
fn dipped_and_crossed() -> Brep {
    let xy = [
        [-2e-2, 1e-3],
        [-1.5e-2, -1e-3],
        [-1e-2, 1e-3],
        [-5e-3, -1e-6],
        [0.0, 1e-3],
        [1e-2, 5e-3],
    ];
    let knots = (0..xy.len()).map(|i| i as f64 / (xy.len() - 1) as f64);
    let knots = core::iter::once(0.0).chain(knots).chain([1.0]).collect();
    let poly = Curve::Nurbs(Arc::new(
        NurbsCurve::<3>::new(
            KnotVector::new(1, knots).unwrap(),
            xy.iter().map(|&[x, y]| [x, y, 0.0]).collect(),
            None,
        )
        .unwrap(),
    ));
    let mut s = flat(&[[-3e-2, 0.0], [1e-2, 0.0], [1e-2, 5e-3], [-2e-2, 1e-3]]);
    let side = s.line(0, 1);
    let up = s.line(1, 2);
    let back = (s.edge(poly, 0.0, 1.0, 3, 2), Sense::Reversed);
    let close = s.line(3, 0);
    s.on(&plane(), &[vec![side, up, back, close]])
}

/// The same hidden crossing, asked of the one face: the finding or an error at every grant, never an empty list.
#[test]
fn beside_a_face_a_share_spent_is_an_error() {
    let b = dipped_and_crossed();
    let face = b.faces().next().unwrap();
    let ask = |grant: u64| {
        let mut budget = Budget::new(grant);
        let found = loops_cross_beside(&b, face, &mut budget, &Stop::new());
        found.map(|(list, _)| (list, budget.used()))
    };
    let (whole, work) = ask(1 << 30).unwrap();
    assert_eq!(whole.len(), found(&b).list.len());
    assert!(!whole.is_empty());
    let mut short = 0;
    for grant in
        core::iter::successors(Some(1_u64), |l| Some(l + l / 16 + 1)).take_while(|&l| l < 16 * work)
    {
        match ask(grant) {
            Ok((list, _)) => assert!(!list.is_empty(), "{grant}"),
            Err(e) => {
                assert!(matches!(e, CheckError::Exhausted { .. }));
                short += 1;
            }
        }
    }
    assert!(short > 0);
    let stop = Stop::new();
    stop.set();
    let stopped = loops_cross_beside(&b, face, &mut Budget::new(1 << 30), &stop);
    assert_eq!(stopped.unwrap_err(), CheckError::Cancelled);
}

/// A pair open first for its geometry, whose share of the budget then runs out before its
/// crossing is found, ran short all the same: on any limit the check gives the whole answer or
/// says that it ran short, alone and as part of the full check.
#[test]
fn a_share_spent_after_an_open_piece_is_told() {
    let b = dipped_and_crossed();
    let ask = |limit: u64, full: bool| {
        let doc = Document::with_resolution(b.resolution());
        let settings = Settings::new().with_budget(limit);
        let (mut scratch, stop) = (Scratch::default(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        if full {
            check(&b, &mut cx, Scope::Full)
        } else {
            loops_cross(&b, &mut cx)
        }
    };
    let geometric =
        |f: &Findings| !f.undecided.is_empty() && !f.undecided.iter().any(Undecided::ran_short);
    for full in [false, true] {
        let whole = ask(1 << 30, full).unwrap();
        assert!(!whole.ran_short() && geometric(&whole), "{whole:?}");
        let crosses = |f: &Findings| {
            let is = |x: &&Finding| matches!(x, Finding::LoopsCross { .. });
            f.list.iter().filter(is).count()
        };
        assert!(crosses(&whole) > 0, "{whole:?}");
        let most = 4 * whole.spent.work;
        let mut hidden = 0;
        for limit in core::iter::successors(Some(16_u64), |l| Some(l + l / 16 + 1))
            .take_while(|&l| l < 4 * most)
        {
            let Ok(f) = ask(limit, full) else { continue };
            if f.ran_short() {
                hidden += usize::from(geometric(&f));
            } else {
                assert_eq!(
                    (&f.list, &f.undecided),
                    (&whole.list, &whole.undecided),
                    "limit {limit}, full {full}"
                );
            }
        }
        assert!(
            full || hidden > 0,
            "no limit cut the pair after its open piece"
        );
    }
}

/// A strip 100 long and `wide`, turned by 0.7 rad, whose two long sides are straight cubics but for the two
/// middle poles of the one, each `bow` nearer the other.
fn oblique_strip(wide: f64, bow: f64) -> Brep {
    let (s, c) = (fmath::sin(0.7), fmath::cos(0.7));
    let at = |x: f64, y: f64| [x * c - y * s, x * s + y * c];
    let ends = [[0.0, 0.0], [100.0, 0.0], [100.0, wide], [0.0, wide]].map(|[x, y]| at(x, y));
    let mut sheet = flat(&ends);
    let [p, q, r, o] = ends;
    let third = 100.0 / 3.0;
    let out = cubic([p, at(third, 0.0), at(2.0 * third, 0.0), q]);
    let low = wide - bow;
    let back = cubic([r, at(2.0 * third, low), at(third, low), o]);
    let ring = vec![
        (sheet.edge(out, 0.0, 1.0, 0, 1), Sense::Forward),
        sheet.line(1, 2),
        (sheet.edge(back, 0.0, 1.0, 2, 3), Sense::Forward),
        sheet.line(3, 0),
    ];
    sheet.on(&plane(), &[ring])
}

/// #3310: the boxes of two oblique spline rails overlap all along them, their hulls do not. The work is the same at 0.5
/// and at 2e-4 apart, and a grant too small ends as a pair not decided, never as a crossing. Where the one bends over
/// the other, both crossings are found.
#[test]
fn oblique_spline_rails_are_apart_by_their_hulls() {
    let run = |b: &Brep, grant: u64| {
        let doc = Document::with_resolution(b.resolution());
        let (settings, mut scratch) = (Settings::new().with_budget(grant), Scratch::default());
        let stop = Stop::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let f = loops_cross(b, &mut cx).unwrap();
        (f.list.len(), f.undecided.len(), scratch.charged())
    };
    let (_, _, work) = run(&oblique_strip(0.5, 0.0), 1 << 20);
    for wide in [0.5, 0.01, 2e-4] {
        let b = oblique_strip(wide, 0.0);
        assert_eq!(run(&b, 1 << 20), (0, 0, work), "{wide:e}");
        for grant in 0..4 * work {
            let (found, open, charged) = run(&b, grant);
            assert!(found == 0 && charged <= grant, "{wide:e} {grant}");
            assert!(open > 0 || charged == work, "{wide:e} {grant} {charged}");
        }
    }
    // two zones apart: no gap past the two reaches, so the search tells it
    clean(&oblique_strip(2e-5, 0.0));
    assert_eq!(crossings(&oblique_strip(0.5, 2.0)).len(), 2);
    // near, but never over the other
    clean(&oblique_strip(0.5, 0.6));
}
