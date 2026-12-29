// Written for solidcorex. Apache-2.0.
//! Where a walk along the wall can end: on an edge's image, on the join
//! in uv between two of them, or nowhere on a seam.

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use core::f64::consts::{FRAC_PI_2, TAU};
use std::sync::Arc;

use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeId, FaceRecord, RegionId, ShellId, ShellRecord, VertexId,
    VertexRecord,
};
use scx_curve::{Circle, Ellipse, Line};
use scx_num::{
    cert::{Basis, Recorded},
    extent1d::Extent1d,
    fmath,
    frame::Frame,
    units::{Accuracy, Length},
};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::Cylinder;

use super::*;

const R: f64 = 5.;
const TOP: f64 = 10.;
/// The pair allowance.
const A: f64 = 1e-3;

/// The lower rim past the shared arc, which runs from 0 to 1 at height 0.
#[derive(Clone, Copy)]
enum Rim {
    /// To the angle 2, split at 1.5, the images ending this far either
    /// side of the vertex there.
    Split(f64),
    /// All the way round, to a seam along a ruling or slanting off one.
    Round { slanted: bool },
}

fn at(r: f64, angle: f64, z: f64) -> Point3 {
    Point3::new(r * fmath::cos(angle), r * fmath::sin(angle), z)
}

struct Sheets(Draft);

impl Sheets {
    fn vertex(&mut self, p: Point3) -> VertexId {
        self.0.add_vertex(VertexRecord::new(p)).unwrap()
    }

    fn edge(&mut self, curve: Curve, over: (f64, f64), ends: [VertexId; 2]) -> EdgeId {
        let interval = Extent1d::new(over.0, over.1).unwrap();
        let shape = EdgeShape::Curve { curve, interval };
        self.0.add_edge(EdgeGeom::new(shape, ends)).unwrap()
    }

    fn line(&mut self, a: VertexId, b: VertexId) -> EdgeId {
        let [p, q] = [a, b].map(|v| self.0.vertex(v).unwrap().point());
        self.edge(Line::new(p, q - p).unwrap().into(), (0., 1.), [a, b])
    }

    fn circle(&mut self, z: f64, over: (f64, f64), ends: [VertexId; 2]) -> EdgeId {
        let frame = Frame::new(Point3::new(0., 0., z), Vec3::Z, Vec3::X).unwrap();
        let c = Circle::new(frame, Length::from_mm(R), Sense::Forward).unwrap();
        self.edge(c.into(), over, ends)
    }

    /// The arc of radius `r` from the angle 0 to 1, as a net's side.
    fn arc(&mut self, r: f64, z: f64, ends: [VertexId; 2]) -> EdgeId {
        let c = NurbsCurve::new(bent(), arc(r, z).to_vec(), Some(weights().to_vec())).unwrap();
        self.edge(Curve::Nurbs(c.into()), (0., 1.), ends)
    }

    fn face(&mut self, s: Surface, shell: ShellId, uses: Vec<(EdgeId, Sense)>, doc: Document) {
        let loops = self.0.exact_loops(&s, &[uses], &doc).unwrap();
        self.0
            .add_face(FaceRecord::new(s, [shell, shell], loops))
            .unwrap();
    }
}

fn bent() -> KnotVector {
    KnotVector::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap()
}

fn weights() -> [f64; 3] {
    [1., fmath::cos(0.5), 1.]
}

fn arc(r: f64, z: f64) -> [[f64; 3]; 3] {
    [at(r, 0., z), at(r / fmath::cos(0.5), 0.5, z), at(r, 1., z)].map(Point3::to_array)
}

/// The wall of radius 5 about z with its rim, the arc it shares with a
/// patch to come and that arc's ends.
fn wall(rim: Rim) -> (Sheets, ShellId, EdgeId, [VertexId; 2]) {
    use Sense::{Forward, Reversed};
    let doc = Document::default();
    let mut s = Sheets(Draft::new());
    let shell = s.0.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let (p0, p1) = (s.vertex(at(R, 0., 0.)), s.vertex(at(R, 1., 0.)));
    let shared = s.arc(R, 0., [p0, p1]);
    let mut uses = vec![(shared, Forward)];
    match rim {
        Rim::Split(off) => {
            let [mid, end, above, start] =
                [(1.5, 0.), (2., 0.), (2., TOP), (0., TOP)].map(|(u, z)| s.vertex(at(R, u, z)));
            s.0.vertex_mut(mid).unwrap().accuracy = Some(Arc::new(Recorded {
                acc: Accuracy::new(Length::from_mm(A)).unwrap(),
                basis: Basis::Measured,
            }));
            let off = off / R;
            uses.extend([
                (s.circle(0., (1., 1.5 - off), [p1, mid]), Forward),
                (s.circle(0., (1.5 + off, 2.), [mid, end]), Forward),
                (s.line(end, above), Forward),
                (s.circle(TOP, (0., 2.), [start, above]), Reversed),
                (s.line(start, p0), Forward),
            ]);
        }
        Rim::Round { slanted } => {
            let from = if slanted { 0.5 } else { 0. };
            let top = s.vertex(at(R, from, TOP));
            let seam = if slanted {
                // On the plane z = k y, which holds both ends.
                let k = TOP / (R * fmath::sin(from));
                let long = Length::from_mm(R * (1. + k * k).sqrt());
                let frame = Frame::new(Point3::ORIGIN, Vec3::new(0., k, -1.), Vec3::new(0., 1., k))
                    .unwrap();
                let e = Ellipse::new(frame, long, Length::from_mm(R), Forward).unwrap();
                s.edge(e.into(), (FRAC_PI_2 - from, FRAC_PI_2), [top, p0])
            } else {
                s.line(top, p0)
            };
            uses.extend([
                (s.circle(0., (1., TAU), [p1, p0]), Forward),
                (seam, Reversed),
                (s.circle(TOP, (from, from + TAU), [top, top]), Reversed),
                (seam, Forward),
            ]);
        }
    }
    let cylinder = Cylinder::new(Frame::WORLD, Length::from_mm(R), Forward).unwrap();
    s.face(Surface::Cylinder(cylinder), shell, uses, doc);
    (s, shell, shared, [p0, p1])
}

/// The wall, and a spline patch from the arc they share inwards, rising
/// to `high`.
fn sheets(rim: Rim, high: f64) -> Brep {
    use Sense::{Forward, Reversed};
    let doc = Document::default();
    let (mut s, shell, shared, [p0, p1]) = wall(rim);
    let (q0, q1) = (s.vertex(at(3., 0., high)), s.vertex(at(3., 1., high)));
    let (inner, outer, w) = (arc(3., high), arc(R, 0.), weights());
    let points = (0..3).flat_map(|i| [inner[i], outer[i]]).collect();
    let across = KnotVector::new(1, vec![0., 0., 1., 1.]).unwrap();
    let net = NurbsSurface::new(
        bent(),
        across,
        Net::new(3, 2, points).unwrap(),
        Some(Net::new(3, 2, w.iter().flat_map(|&w| [w, w]).collect()).unwrap()),
    )
    .unwrap();
    let uses = vec![
        (s.arc(3., high, [q0, q1]), Forward),
        (s.line(q1, p1), Forward),
        (shared, Reversed),
        (s.line(p0, q0), Forward),
    ];
    s.face(Surface::Nurbs(net.into()), shell, uses, doc);
    s.0.finish(&doc).map_err(|u| u.cause).unwrap().0
}

/// The wall, and a patch that bulges a millimetre inwards from the arc
/// they share and comes back to a tenth of the allowance from it, 0.35 of
/// it up. There, in a last span 0.001 long, it turns and runs straight to
/// 0.01 of the allowance outside the wall and `top` up. The face ends
/// there, at the parameter 1; the net at `end`, its uses recorded to the
/// allowance.
fn turned_out(top: f64, end: f64) -> Brep {
    use Sense::{Forward, Reversed};
    let doc = Document::default();
    let (mut s, shell, shared, [p0, p1]) = wall(Rim::Split(0.));
    let (c, d) = (0.968, 0.969);
    let (r, z) = (R - 0.1 * A, 0.35 * A);
    let (dr, dz) = (0.11 * A / (1. - d), (top - z) / (1. - d));
    let along = |t: f64| (r + dr * t, z + dz * t);
    // The net to `end`: its last span is one straight piece from `d`.
    let profile = |end: f64| {
        let (r3, z3) = along(0.5 * (c - d));
        [
            (R, 0.),
            (3., 0.),
            (r3, z3 - 0.02 * A),
            (r3, z3),
            along(0.5 * (end - d)),
            along(end - d),
        ]
    };
    let across = |end: f64| KnotVector::new(2, vec![0., 0., 0., 0.5, c, d, end, end, end]).unwrap();
    let net = |end: f64| {
        let rows = profile(end).map(|(r, z)| arc(r, z));
        let points = (0..3).flat_map(|i| rows.map(|row| row[i])).collect();
        let w = weights().iter().flat_map(|&w| [w; 6]).collect();
        let net = NurbsSurface::new(
            bent(),
            across(end),
            Net::new(3, 6, points).unwrap(),
            Some(Net::new(3, 6, w).unwrap()),
        );
        Surface::Nurbs(net.unwrap().into())
    };
    let (r1, z1) = along(1. - d);
    let (q0, q1) = (s.vertex(at(r1, 0., z1)), s.vertex(at(r1, 1., z1)));
    let mut side = |angle: f64, ends| {
        let points = profile(1.).map(|(r, z)| at(r, angle, z).to_array());
        let c = NurbsCurve::new(across(1.), points.to_vec(), None).unwrap();
        s.edge(Curve::Nurbs(c.into()), (0., 1.), ends)
    };
    let (near, far) = (side(0., [p0, q0]), side(1., [p1, q1]));
    let uses = vec![
        (shared, Forward),
        (far, Forward),
        (s.arc(r1, z1, [q0, q1]), Reversed),
        (near, Reversed),
    ];
    s.face(net(1.), shell, uses, doc);
    let made = s.0.finish(&doc).map_err(|u| u.cause).unwrap().0;
    let id = made.faces().nth(1).unwrap().id();
    let mut draft = made.edit();
    let face = draft.face_mut(id).unwrap();
    face.surface = net(end);
    for u in face.loops.iter_mut().flat_map(|l| &mut l.uses) {
        u.bound = Some(Arc::new(Recorded {
            acc: Accuracy::new(Length::from_mm(A)).unwrap(),
            basis: Basis::Measured,
        }));
    }
    draft.finish(&doc).map_err(|u| u.cause).unwrap().0
}

/// A patch that crosses the wall only past the open end of its net, 1.17
/// of the allowance from the arc they share. Its net's own patches stop
/// 0.38 of it up, before it crosses.
#[test]
fn a_patch_that_crosses_past_the_end_of_its_net_is_not_cleared() {
    for end in [1.1, 1., 0.97] {
        assert!(!cleared(&turned_out(1.25 * A, end)), "{end}");
    }
    // Turned out only to 0.4 of it, it is cleared where the net holds it.
    assert!(cleared(&turned_out(0.4 * A, 1.)));
}

fn cleared(b: &Brep) -> bool {
    let faces: Vec<_> = b.faces().collect();
    let shared: Vec<_> = faces[0]
        .uses()
        .map(Use::edge)
        .filter(|e| e.fins().any(|fin| fin.face == faces[1].id()))
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(shared.len(), 1);
    let read = |a, b| {
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        near_trim(a, b, &shared, A, &mut budget, &stop).is_some()
    };
    let found = read(faces[0], faces[1]);
    assert_eq!(found, read(faces[1], faces[0]));
    found
}

/// The height the patches rise to: the image gaps, each bounded by a
/// quarter of the allowance at worst, leave the proof this much.
const HIGH: f64 = 0.45 * A;

/// The rim's two images end 0.9 of the allowance either side of their
/// vertex. A patch rising 0.45 of it can meet the wall straight above
/// the join, 1.006 of it from every edge: height alone tells nothing
/// there. Ending on one another, or a hundredth apart, they do bound it.
#[test]
fn a_rim_split_wide_of_its_vertex_does_not_bound_the_wall() {
    let split = sheets(Rim::Split(0.9 * A), HIGH);
    let p = at(R, 1.5, HIGH);
    let wall = split.faces().next().unwrap();
    let near = wall
        .uses()
        .filter_map(|u| match u.edge().shape() {
            EdgeShape::Curve { curve, interval } => Some((curve, interval)),
            EdgeShape::Collapsed => None,
        })
        .flat_map(|(c, on)| {
            (0..=1000).map(move |i| {
                let t = on.min() + (on.max() - on.min()) * f64::from(i) / 1000.;
                (c.point(t) - p).length()
            })
        })
        .fold(f64::INFINITY, f64::min);
    assert!((near / A - 1.00623).abs() < 1e-4, "{near}");
    assert!(!cleared(&split));
    assert!(cleared(&sheets(Rim::Split(0.), HIGH)));
    assert!(cleared(&sheets(Rim::Split(0.01 * A), HIGH)));
}

/// A walk up the wall never leaves by a seam along a ruling, and leaves
/// by a slanting one far from any edge the allowance is measured to.
#[test]
fn a_seam_is_run_along_and_never_an_end() {
    assert!(cleared(&sheets(Rim::Round { slanted: false }, HIGH)));
    assert!(!cleared(&sheets(Rim::Round { slanted: true }, HIGH)));
}

/// On a net a join is read a knot cell at a time: here it spans the knot
/// under the split.
#[test]
fn a_join_on_a_net_is_read_across_its_knots() {
    let net = || {
        let u = KnotVector::new(1, vec![0., 0., 0.5, 1., 1.]).unwrap();
        let v = KnotVector::new(1, vec![0., 0., 1., 1.]).unwrap();
        let points = [0., 0.5, 1.]
            .iter()
            .flat_map(|&x| [[x, 0., 0.], [x, 1., 0.]]);
        let net = Net::new(3, 2, points.collect()).unwrap();
        Surface::Nurbs(NurbsSurface::new(u, v, net, None).unwrap().into())
    };
    let read = |off: f64| {
        let doc = Document::default();
        let mut s = Sheets(Draft::new());
        let shell = s.0.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
        let corners = [(0.2, 0.2), (0.8, 0.2), (0.8, 0.8), (0.2, 0.8)];
        let v = corners.map(|(x, y)| s.vertex(Point3::new(x, y, 0.)));
        let mid = s.vertex(Point3::new(0.5, 0.2, 0.));
        s.0.vertex_mut(mid).unwrap().accuracy = Some(Arc::new(Recorded {
            acc: Accuracy::new(Length::from_mm(A)).unwrap(),
            basis: Basis::Measured,
        }));
        let along = |x| Curve::from(Line::new(Point3::new(x, 0.2, 0.), Vec3::X).unwrap());
        let uses = vec![
            s.edge(along(0.2), (0., 0.3 - off), [v[0], mid]),
            s.edge(along(0.5), (off, 0.3), [mid, v[1]]),
            s.line(v[1], v[2]),
            s.line(v[2], v[3]),
            s.line(v[3], v[0]),
        ];
        let uses = uses.into_iter().map(|e| (e, Sense::Forward)).collect();
        s.face(net(), shell, uses, doc);
        let b = s.0.finish(&doc).map_err(|u| u.cause).unwrap().0;
        let wall = b.faces().next().unwrap();
        joins(wall.surface(), wall, &mut [true; 2], &mut || Some(()))
    };
    assert!(read(0.).is_some_and(|gap| gap < 1e-12));
    let split = read(0.4 * A).unwrap();
    assert!((0.8 * A..0.8001 * A).contains(&split), "{split}");
}

/// A curve counts as running along a walk only where the other
/// coordinate is one constant exactly.
#[test]
fn only_an_exactly_held_coordinate_runs_along() {
    use scx_curve::Line2;
    use scx_num::vector2d::Vec2;
    let line = |x, y| Curve2::Line(Line2::new(Point2::new(TAU, 1.), Vec2::new(x, y)).unwrap());
    assert_eq!(runs_along(&line(0., 3.)), [false, true]);
    assert_eq!(runs_along(&line(-2., 0.)), [true, false]);
    assert_eq!(runs_along(&line(1e-300, 3.)), [false, false]);
    let net = |x: f64| {
        let k = KnotVector::new(1, vec![0., 0., 1., 2., 2.]).unwrap();
        let points = vec![[TAU, 0.], [x, 1.], [TAU, 2.]];
        Curve2::Nurbs(NurbsCurve::new(k, points, None).unwrap().into())
    };
    assert_eq!(runs_along(&net(TAU)), [false, true]);
    assert_eq!(runs_along(&net(TAU - 0.01)), [false, false]);
    // Rational, with one stored u: the middle numerator 3k rounds up by
    // 2^-52, so the curve stands 2^-52 / 3 off k at the middle knot.
    let rational = |k: f64, swap: bool| {
        let knots = KnotVector::new(1, vec![0., 0., 1., 2., 2.]).unwrap();
        let at = |v| if swap { [v, k] } else { [k, v] };
        let points = vec![at(0.), at(1.), at(2.)];
        assert!(points.iter().all(|p| p[usize::from(swap)] == k));
        let n = NurbsCurve::new(knots, points, Some(vec![1., 3., 1.])).unwrap();
        runs_along(&Curve2::Nurbs(n.into()))
    };
    let off = 1. + f64::EPSILON;
    assert_eq!(rational(1., false), [false, true]);
    assert_eq!(rational(1., true), [true, false]);
    assert_eq!(rational(off, false), [false, false]);
    assert_eq!(rational(off, true), [false, false]);
}

/// The rail can be split both at a periodic seam and at a cut.
/// Test each piece as the proposal, including one only a small
/// fraction of the full arc. The whole wall still has to clear.
#[test]
fn split_rails_use_the_other_pieces_and_the_whole_net() {
    for (body, want) in [
        (sheets(Rim::Round { slanted: false }, HIGH), true),
        (sheets(Rim::Round { slanted: true }, HIGH), false),
        (turned_out(1.25 * A, 1.), false),
    ] {
        let faces: Vec<_> = body.faces().collect();
        let id = faces[0]
            .uses()
            .map(Use::edge)
            .find(|e| e.fins().any(|fin| fin.face == faces[1].id()))
            .unwrap()
            .id();
        let mut draft = body.edit();
        let (_, second) = draft.split_edge(id, 0.125).unwrap();
        let (_, third) = draft.split_edge(second, 0.75).unwrap();
        let split = draft
            .finish(&Document::default())
            .map_err(|e| e.cause)
            .unwrap()
            .0;
        let mut ids = [id, second, third];
        let faces: Vec<_> = split.faces().collect();
        for _ in 0..3 {
            ids.rotate_left(1);
            for (a, b) in [(0, 1), (1, 0)] {
                let found = near_trim(
                    faces[a],
                    faces[b],
                    &ids,
                    A,
                    &mut Budget::unlimited(),
                    &Stop::new(),
                );
                assert_eq!(found.is_some(), want, "{ids:?}");
            }
        }
    }
}
