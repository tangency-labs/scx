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
    math::Affine,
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

/// `b` turned by `turn` about a slanting axis and set down `far` from the origin along x, its
/// pcurves as they were.
fn put(b: &Brep, turn: f64, far: f64) -> Brep {
    let axis = Vec3::new(1., 2., -1.5);
    let map = Affine::translation(Vec3::new(far, -0.7 * far, 0.3 * far))
        * Affine::rotation(Point3::ORIGIN, axis, turn).unwrap();
    let mut d = b.edit();
    for v in b.vertices() {
        d.vertex_mut(v.id()).unwrap().point = map.apply(v.point());
    }
    for e in b.edges() {
        if let EdgeShape::Curve { curve, .. } = &mut d.edge_mut(e.id()).unwrap().shape {
            let (moved, shift) = curve.transformed(&map).unwrap();
            assert_eq!(shift, scx_curve::ParamShift::NONE);
            *curve = moved;
        }
    }
    for f in b.faces() {
        let rec = d.face_mut(f.id()).unwrap();
        let (moved, uv) = rec.surface.transformed(&map).unwrap();
        assert_eq!(uv, scx_surface::UvMap::IDENTITY);
        rec.surface = moved;
    }
    d.finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

/// The answers of the tests above stand for the same sheets far out. Turned, none is cleared that
/// is not at the origin; one cleared there may be left to the proofs after this one, since a rim's
/// circle is read by its box along the axes.
#[test]
fn far_out_or_turned_no_wall_is_cleared_that_is_not_at_the_origin() {
    let clear = [
        sheets(Rim::Split(0.), HIGH),
        sheets(Rim::Split(0.01 * A), HIGH),
        sheets(Rim::Round { slanted: false }, HIGH),
        turned_out(0.4 * A, 1.),
    ];
    let not = [
        sheets(Rim::Split(0.9 * A), HIGH),
        sheets(Rim::Round { slanted: true }, HIGH),
        turned_out(1.25 * A, 1.),
    ];
    for far in [0., 1e3, 1e4] {
        for (i, b) in clear.iter().enumerate() {
            assert!(cleared(&put(b, 0., far)), "clear {i} at {far}");
        }
        for (i, b) in not.iter().enumerate() {
            for turn in [0., 0.9] {
                assert!(
                    !cleared(&put(b, turn, far)),
                    "not clear {i} at {far}, {turn}"
                );
            }
        }
    }
}

/// #5129: the gap a cylinder's trims are measured by is never under the distance seen, for a line,
/// a circle, an ellipse and a rational arc, each moved off its wall by a known step: a goal just
/// over the step is met, one just under it is not. Turned and far out too.
#[test]
fn a_cylinder_s_trims_are_never_measured_short() {
    let step = |off: f64| Vec3::new(2. * off / 3., -off / 3., 2. * off / 3.);
    let mut kinds = [0; 4];
    for far in [0., 1e3, 1e4] {
        // what a point's own coordinates round by there
        let round = 1e-14 * (100. + far);
        for rim in [Rim::Split(0.), Rim::Round { slanted: true }] {
            let b = put(&sheets(rim, HIGH), 0.9, far);
            let wall = b.faces().next().unwrap();
            assert!(matches!(wall.surface(), Surface::Cylinder(_)));
            for u in wall.uses() {
                let (
                    UseGeom::Pcurve { curve: q, .. },
                    EdgeShape::Curve {
                        curve,
                        interval: on,
                    },
                ) = (u.geom(), u.edge().shape())
                else {
                    panic!("a wall's edge is a curve with its image");
                };
                kinds[match curve {
                    Curve::Line(_) => 0,
                    Curve::Circle(_) => 1,
                    Curve::Ellipse(_) => 2,
                    _ => 3,
                }] += 1;
                for off in [1e-7, 1e-5, 2e-4] {
                    let (moved, _) = curve.transformed(&Affine::translation(step(off))).unwrap();
                    let seen = (0..=2000)
                        .map(|i| on.min() + (on.max() - on.min()) * f64::from(i) / 2000.)
                        .map(|t| (wall.surface().point(q.point(t)) - moved.point(t)).length())
                        .fold(0., f64::max);
                    let gap = |goal: f64| {
                        let (mut budget, stop) = (Budget::new(1_000_000), Stop::new());
                        let edge = (q, &moved, on);
                        trim_gap(wall.surface(), edge, goal, &mut budget, &stop)
                    };
                    let at = format!("{curve:?} off {off} at {far}");
                    let over = gap(1.02 * seen + 4. * round).unwrap();
                    assert!(over >= seen, "{over} under {seen}: {at}");
                    assert!(over <= 1.02 * seen + 4. * round, "{over} for {seen}: {at}");
                    let goal = 0.98 * seen - 4. * round;
                    assert!(gap(goal).is_none(), "{at}");
                }
            }
        }
    }
    assert!(kinds.iter().all(|&n| n > 0), "{kinds:?}");
}

/// The largest distance seen between an edge and its image, at 2,001 places.
fn seen(s: &Surface, q: &Curve2, c: &Curve, on: &Extent1d) -> f64 {
    (0..=2000)
        .map(|i| on.min() + (on.max() - on.min()) * f64::from(i) / 2000.)
        .map(|t| (s.point(q.point(t)) - c.point(t)).length())
        .fold(0., f64::max)
}

/// The wall of `b` with its loop moved `k` whole periods round the chart, the edges as they were.
fn lifted(b: &Brep, k: f64) -> Brep {
    let wall = b.faces().next().unwrap();
    assert!(matches!(wall.surface(), Surface::Cylinder(_)));
    let mut d = b.edit();
    let face = d.face_mut(wall.id()).unwrap();
    let surface = face.surface.clone();
    for u in face.loops.iter_mut().flat_map(|l| &mut l.uses) {
        u.geom = scx_brep::pcurve::moved_by_periods(&surface, &u.geom, [k, 0.]).unwrap();
        u.bound = Some(Arc::new(Recorded {
            acc: Accuracy::new(Length::from_mm(0.9 * A)).unwrap(),
            basis: Basis::Measured,
        }));
    }
    d.finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

/// #5129: a loop many periods round the chart has its `u` rounded at that size, 3.5e-9 mm at a
/// million periods and 1.2e-6 at a thousand million. The bound holds that: it is never under the
/// distance seen, with nothing added to either.
#[test]
fn a_wall_lifted_by_many_periods_is_not_measured_short() {
    for rim in [Rim::Split(0.), Rim::Round { slanted: true }] {
        let made = sheets(rim, HIGH);
        for k in [0., 1., -1., 999., 1e6, -1e6, 1e9] {
            let b = lifted(&made, k);
            let wall = b.faces().next().unwrap();
            for u in wall.uses() {
                let (
                    UseGeom::Pcurve { curve: q, .. },
                    EdgeShape::Curve {
                        curve,
                        interval: on,
                    },
                ) = (u.geom(), u.edge().shape())
                else {
                    panic!("a wall's edge is a curve with its image");
                };
                let (mut budget, stop) = (Budget::new(1_000_000), Stop::new());
                let edge = (q, curve, on);
                let bound = trim_gap(wall.surface(), edge, 0.25 * A, &mut budget, &stop);
                let (bound, far) = (bound.unwrap(), seen(wall.surface(), q, curve, on));
                assert!(bound >= far, "{bound} under {far} at {k}: {q:?}");
            }
            if k.abs() <= 1e6 {
                assert_eq!(cleared(&b), matches!(rim, Rim::Split(_)), "at {k}");
            }
        }
    }
}

/// The same for a spline that is no circle, rising along the wall over a quarter of it: on its own
/// chart, far from the origin, and where the wall has been moved with its edge and the image still
/// stands in the old chart.
#[test]
fn a_rising_spline_lifted_by_many_periods_is_not_measured_short() {
    let on = Extent1d::new(0., 1.).unwrap();
    let knots = KnotVector::new(3, vec![0., 0., 0., 0., 1., 1., 1., 1.]).unwrap();
    for o in [Point3::ORIGIN, Point3::new(9e6, -6.3e6, 2.7e6)] {
        let frame = Frame::new(o, Vec3::Z, Vec3::X).unwrap();
        let wall =
            |f| Surface::Cylinder(Cylinder::new(f, Length::from_mm(6.), Sense::Forward).unwrap());
        let points = [[6., 0., 0.], [6., 4., 1.], [3., 6., 1.5], [0., 6., 3.]]
            .map(|[x, y, z]| [o.x + x, o.y + y, o.z + z]);
        let weights = Some(vec![1., 1., 4. / 3., 2.]);
        let c = NurbsCurve::new(knots.clone(), points.to_vec(), weights).unwrap();
        let c = Curve::Nurbs(c.into());
        let here = wall(frame);
        let ends = [[0., 0.], [1.5 * TAU, 3.]].map(|[u, v]| Point2::new(u, v));
        let chart = here.chart().unwrap();
        let image = scx_curve::OnChart::new(c.clone(), chart, on, ends).unwrap();
        let map = Affine::translation(Vec3::new(3., -2., 5.))
            * Affine::rotation(o, Vec3::new(1., 2., -1.5), 0.9).unwrap();
        let (there, _) = here.transformed(&map).unwrap();
        let (carried, _) = c.transformed(&map).unwrap();
        for k in [0., 1., -1., 999., 1e6, 1e9] {
            let q = Curve2::OnChart(Arc::new(image.shifted([k, 0.]).unwrap()));
            for (surface, curve) in [(&here, &c), (&there, &carried)] {
                let far = seen(surface, &q, curve, &on);
                let bound = |goal| {
                    let (mut budget, stop) = (Budget::new(1_000_000), Stop::new());
                    trim_gap(surface, (&q, curve, &on), goal, &mut budget, &stop)
                };
                let wide = bound(1e-3).unwrap_or_else(|| panic!("no bound at {k}, {o:?}"));
                assert!(wide >= far, "{wide} under {far} at {k}, {o:?}");
                // 8.7e-6 off at a thousand million periods, which is no gap under 2.5e-6
                let near = bound(2.5e-6);
                assert!(
                    near.is_none_or(|b| b >= far),
                    "{near:?} under {far} at {k}, {o:?}"
                );
                if o == Point3::ORIGIN {
                    assert_eq!(near.is_some(), k < 1e9, "at {k}");
                }
            }
        }
    }
}

/// The largest `u` is bounded for each kind of image a cylinder's edge has: several turns long, with
/// poles further out than its ends, or whole periods away.
#[test]
fn no_image_reaches_past_its_largest_u() {
    use scx_curve::{AngleLine2, AngleWave2, Line2, OnChart, arcs::Arcs};
    use scx_num::vector2d::Vec2;
    let turn = TAU * 6.;
    let arcs = Arcs::turn(turn);
    let at = |a: f64, b: f64| Extent1d::new(a, b).unwrap();
    // the space curve's poles and the trim's own lie well outside what they reach at their ends
    let bulge = |points: Vec<[f64; 2]>| {
        let knots = KnotVector::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap();
        Curve2::Nurbs(
            NurbsCurve::new(knots, points, Some(vec![1., 5., 1.]))
                .unwrap()
                .into(),
        )
    };
    let wall = Cylinder::new(Frame::WORLD, Length::from_mm(6.), Sense::Forward).unwrap();
    let chart = Surface::Cylinder(wall).chart().unwrap();
    let rim = Circle::new(Frame::WORLD, Length::from_mm(6.), Sense::Forward).unwrap();
    for k in [0., 1., -1., 999., -1e6, 1e9] {
        let far = k * turn;
        let mut all = vec![(
            Curve2::Line(Line2::new(Point2::new(far, 1.), Vec2::new(-2., 1.)).unwrap()),
            at(-3., 40.),
        )];
        for sense in [Sense::Forward, Sense::Reversed] {
            for start in [0.4, -7.] {
                let start = start + k * TAU;
                let line = AngleLine2::new(arcs, AngleAxis::U, start, sense, 1., 0.5).unwrap();
                let wave = AngleWave2::new(arcs, start, sense, 1., 2., -1.).unwrap();
                all.push((Curve2::AngleLine(line), at(-9., 20.)));
                all.push((Curve2::AngleWave(wave), at(-9., 20.)));
            }
        }
        for poles in [[0., 90., 1.], [0., -90., 1.]] {
            all.push((bulge(poles.map(|u| [far + u, 1.]).to_vec()), at(0., 1.)));
        }
        for (a, b) in [(0.1, TAU - 0.1), (-9., 20.)] {
            let ends = [a, b].map(|t| Point2::new(far + 6. * t, 0.));
            let on = at(a, b);
            let image = OnChart::new(Curve::Circle(rim), chart, on, ends).unwrap();
            all.push((Curve2::OnChart(Arc::new(image)), on));
        }
        for (q, on) in all {
            let bound = largest_u(&q, &on).unwrap();
            let most = (0..=2000)
                .map(|i| on.min() + (on.max() - on.min()) * f64::from(i) / 2000.)
                .map(|t| q.point(t).x.abs())
                .fold(0., f64::max);
            // the bound is a rounded number too: two parts in 2^52
            assert!(
                bound * (1. + 2. * f64::EPSILON) >= most,
                "{bound} under {most}: {q:?}"
            );
        }
    }
}

/// The angle line and the wave of a half turn have no bound: here every angle is between -0.002 and
/// 0, and the sum of start and end is just past the pole of the half turn's end arc, where its
/// parameter is some -1e8. Taken for a bound, that lowered the gap under the edge's 2.7e-6 mm.
#[test]
fn a_half_turn_s_image_is_not_measured_short() {
    use core::f64::consts::PI;
    use scx_curve::{AngleLine2, AngleWave2, arcs::Arcs};
    let wall = Cylinder::new(Frame::WORLD, Length::from_mm(6.), Sense::Forward).unwrap();
    let wall = Surface::Cylinder(wall);
    let half = Arcs::half();
    for past in [1e-8, 1e-9] {
        let t = (1.25 * PI + past) / 2.;
        assert!(half.parameter(2. * t) < 0., "the sum is past the pole");
        let on = Extent1d::new(t - 0.002, t).unwrap();
        let line = AngleLine2::new(half, AngleAxis::U, -t, Sense::Forward, 0., 0.).unwrap();
        let wave = AngleWave2::new(half, -t, Sense::Forward, 0., 0., 0.).unwrap();
        for q in [Curve2::AngleLine(line), Curve2::AngleWave(wave)] {
            let at = |t: f64| wall.point(q.point(t));
            let d = (at(t) - at(t - 0.002)) / 0.002;
            let o = at(t) - d * t + Vec3::new(0., 0., 2.7e-6);
            let edge = Curve::Line(Line::new(o, d).unwrap());
            let far = seen(&wall, &q, &edge, &on);
            assert!(far > 2.6e-6, "{far}");
            assert_eq!(largest_u(&q, &on), None, "{q:?}");
            for goal in [2.5e-6, 1e-3] {
                let (mut budget, stop) = (Budget::new(1_000_000), Stop::new());
                let bound = trim_gap(&wall, (&q, &edge, &on), goal, &mut budget, &stop);
                assert!(
                    bound.is_none_or(|b| b >= far),
                    "{bound:?} under {far}: {q:?}"
                );
            }
        }
    }
}
