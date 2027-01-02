// Written for solidcorex. Apache-2.0.
//! Tests that the bands of a smooth joint and the balls at its ends leave nothing of it between
//! them (`band` module doc, "Runs within the ball"): every point of the joint, on either face,
//! lies in the hole of one of its ends or in the kept band. The asks of the pair meet the faces
//! along what is left, where they are tangent and the intersector does not resolve them.

use std::sync::Arc;

use scx_brep::{
    Document, Draft, EdgeGeom, FaceId, FaceRecord, RegionId, ShellRecord, VertexRecord,
};
use scx_curve::{Circle, Line};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_surface::{Cylinder, Plane, Torus};

use super::super::corner::{self, KeptCorners, Local};
use super::walk::tests::stopped_at;
use super::*;

const ALLOWED: f64 = 1e-5;

/// A sheet of two faces under construction.
struct Sheet {
    d: Draft,
}

impl Sheet {
    fn new() -> Self {
        Self { d: Draft::new() }
    }

    fn v(&mut self, p: Point3) -> VertexId {
        self.d.add_vertex(VertexRecord::new(p)).unwrap()
    }

    fn edge(&mut self, curve: Curve, over: [f64; 2], ends: [VertexId; 2]) -> EdgeId {
        let interval = Extent1d::new(over[0], over[1]).unwrap();
        let shape = EdgeShape::Curve { curve, interval };
        self.d.add_edge(EdgeGeom::new(shape, ends)).unwrap()
    }

    fn line(&mut self, a: VertexId, b: VertexId) -> EdgeId {
        let [p, q] = [a, b].map(|v| self.d.vertex(v).unwrap().point());
        self.edge(
            Curve::Line(Line::new(p, q - p).unwrap()),
            [0.0, 1.0],
            [a, b],
        )
    }

    fn arc(&mut self, frame: Frame, r: f64, over: [f64; 2], ends: [VertexId; 2]) -> EdgeId {
        let circle = Circle::new(frame, Length::from_mm(r), Sense::Forward).unwrap();
        self.edge(Curve::Circle(circle), over, ends)
    }

    /// The sheet of the two faces, each a surface and its loop, and their ids; as their spline
    /// copies where `copies`.
    fn finish(
        mut self,
        faces: [(Surface, Vec<(EdgeId, Sense)>); 2],
        copies: bool,
    ) -> (Brep, [FaceId; 2]) {
        let doc = Document::default();
        let shell = self
            .d
            .add_shell(ShellRecord::new(RegionId::OUTSIDE))
            .unwrap();
        let ids = faces.map(|(surface, uses)| {
            let loops = self.d.exact_loops(&surface, &[uses], &doc).unwrap();
            let face = FaceRecord::new(surface, [shell, shell], loops);
            self.d.add_face(face).unwrap()
        });
        let body = self.d.finish(&doc).map_err(|u| u.cause).unwrap().0;
        if !copies {
            return (body, ids);
        }
        let mut d = body.clone().into_draft();
        for id in ids {
            let face = body.face(id).unwrap();
            let image = face.surface().to_nurbs(&face.uv_box().unwrap()).unwrap();
            d.face_mut(id).unwrap().surface = Surface::Nurbs(Arc::new(image));
        }
        (d.finish(&doc).map_err(|u| u.cause).unwrap().0, ids)
    }
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

/// A floor on `z = 0` whose frame is turned by `turn`, and the round of radius `small` at the foot
/// of a post, along the circle of radius `foot` from angle 0 to `cuts`' last, the joint cut at each
/// angle between. The floor's sides leave the joint at `lean` from square.
fn foot_round(
    foot: f64,
    small: f64,
    cuts: &[f64],
    lean: f64,
    turn: f64,
    copies: bool,
) -> (Brep, [FaceId; 2]) {
    let mut s = Sheet::new();
    let on = |r: f64, t: f64, z: f64| p(r * fmath::cos(t), r * fmath::sin(t), z);
    let flat = Frame::new(p(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let joint: Vec<VertexId> = core::iter::once(0.0)
        .chain(cuts.iter().copied())
        .map(|t| s.v(on(foot, t, 0.0)))
        .collect();
    let mut from = 0.0;
    let mut arcs = Vec::new();
    for (k, &t) in cuts.iter().enumerate() {
        arcs.push(s.arc(flat, foot, [from, t], [joint[k], joint[k + 1]]));
        from = t;
    }
    let (first, last, end) = (joint[0], joint[cuts.len()], from);
    // the floor
    let out = 3.0 * foot;
    let far = |t: f64, lean: f64| {
        let (q, a) = (on(foot, t, 0.0), t + lean);
        p(q.x + out * fmath::cos(a), q.y + out * fmath::sin(a), 0.0)
    };
    let (f0, f1) = (s.v(far(0.0, -lean)), s.v(far(end, lean)));
    let mid = s.v(on(4.0 * foot, 0.5 * end, 0.0));
    let sides = [
        s.line(first, f0),
        s.line(f0, mid),
        s.line(mid, f1),
        s.line(f1, last),
    ];
    let floor = sides
        .map(|e| (e, Sense::Forward))
        .into_iter()
        .chain(arcs.iter().rev().map(|&e| (e, Sense::Reversed)))
        .collect();
    // the round
    let half = core::f64::consts::PI;
    let quarter = |t: f64| {
        let x = Vec3::new(fmath::cos(t), fmath::sin(t), 0.0);
        Frame::new(on(foot, t, small), x.cross(Vec3::Z), x).unwrap()
    };
    let up = [0.0, end].map(|t| s.v(on(foot - small, t, small)));
    let rise = [(0.0, first, up[0]), (end, last, up[1])]
        .map(|(t, low, high)| s.arc(quarter(t), small, [half, 1.5 * half], [high, low]));
    let top = Frame::new(p(0.0, 0.0, small), Vec3::Z, Vec3::X).unwrap();
    let rim = s.arc(top, foot - small, [0.0, end], up);
    let round = arcs
        .iter()
        .map(|&e| (e, Sense::Forward))
        .chain([
            (rise[1], Sense::Reversed),
            (rim, Sense::Reversed),
            (rise[0], Sense::Forward),
        ])
        .collect();
    let x = Vec3::new(fmath::cos(turn), fmath::sin(turn), 0.0);
    let plane = Plane::new(Frame::new(p(0.0, 0.0, 0.0), Vec3::Z, x).unwrap());
    let torus = Torus::new(
        top,
        Length::from_mm(foot),
        Length::from_mm(small),
        Sense::Reversed,
    )
    .unwrap();
    s.finish(
        [
            (Surface::Plane(plane), floor),
            (Surface::Torus(torus), round),
        ],
        copies,
    )
}

/// A floor on `z = 0` whose frame is turned by `turn`, and a wall of radius `round` leaving it
/// smoothly along the line of length `long` on the `y` axis. The floor's sides leave the joint at
/// `lean` from square.
fn bent_floor(round: f64, long: f64, lean: f64, turn: f64, copies: bool) -> (Brep, [FaceId; 2]) {
    let mut s = Sheet::new();
    let ends = [0.0, long].map(|y| s.v(p(0.0, y, 0.0)));
    let joint = s.line(ends[0], ends[1]);
    let (x, y) = (long * fmath::cos(lean), long * fmath::sin(lean));
    let far = [-y, long + y].map(|y| s.v(p(-x, y, 0.0)));
    let floor = [(ends[1], far[1]), (far[1], far[0]), (far[0], ends[0])]
        .map(|(a, b)| (s.line(a, b), Sense::Forward))
        .into_iter()
        .chain([(joint, Sense::Forward)])
        .collect();
    let about = |y: f64| Frame::new(p(0.0, y, round), -Vec3::Y, -Vec3::Z).unwrap();
    let high = [0.0, long].map(|y| {
        s.v(p(
            round * fmath::sin(1.0),
            y,
            round * (1.0 - fmath::cos(1.0)),
        ))
    });
    let rise = [0, 1].map(|k| s.arc(about([0.0, long][k]), round, [0.0, 1.0], [ends[k], high[k]]));
    let wall = vec![
        (rise[0], Sense::Forward),
        (s.line(high[0], high[1]), Sense::Forward),
        (rise[1], Sense::Reversed),
        (joint, Sense::Reversed),
    ];
    let x = Vec3::new(fmath::cos(turn), fmath::sin(turn), 0.0);
    let plane = Plane::new(Frame::new(p(0.0, 0.0, 0.0), Vec3::Z, x).unwrap());
    let cylinder = Cylinder::new(about(0.0), Length::from_mm(round), Sense::Reversed).unwrap();
    s.finish(
        [
            (Surface::Plane(plane), floor),
            (Surface::Cylinder(cylinder), wall),
        ],
        copies,
    )
}

/// The edges the two faces share, and the bands proved along them.
fn bands_of(
    body: &Brep,
    ids: [FaceId; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> (Vec<EdgeId>, Banded) {
    let faces = ids.map(|f| body.face(f).unwrap());
    let surfaces = faces.map(Face::surface);
    let boxes = faces.map(|f| f.uv_box().unwrap());
    let shared: Vec<EdgeId> = faces[0]
        .loops()
        .flat_map(scx_brep::Loop::uses)
        .map(|u| u.edge().id())
        .filter(|&e| {
            let mut uses = faces[1].loops().flat_map(scx_brep::Loop::uses);
            uses.any(|u| u.edge().id() == e)
        })
        .collect();
    let bounds = faces.map(|f| super::super::bounds(f).unwrap());
    let bounds = [&bounds[0][..], &bounds[1][..]];
    let laid = banded(
        body,
        faces,
        surfaces,
        boxes,
        [&[], &[]],
        bounds,
        &shared,
        [0, 1].map(|k| axis_speeds(surfaces[k], boxes[k])),
        [0.0, 0.0],
        false,
        ALLOWED,
        None,
        &mut KeptBoxes::default(),
        &Arc::default(),
        Lifts::SEARCHED,
        budget,
        stop,
    );
    (shared, laid)
}

/// The points of the faces' joint that neither the holes at its ends nor its bands hold, as the
/// pair's proof lays them, of 4,096 a joint: the joint, the face and how far along.
fn left_between(body: &Brep, ids: [FaceId; 2]) -> Vec<(EdgeId, usize, f64)> {
    let faces = ids.map(|f| body.face(f).unwrap());
    let surfaces = faces.map(Face::surface);
    let boxes = faces.map(|f| f.uv_box().unwrap());
    let bounds = faces.map(|f| super::super::bounds(f).unwrap());
    let bounds = [&bounds[0][..], &bounds[1][..]];
    let (stop, mut budget) = (Stop::new(), Budget::unlimited());
    let (shared, laid) = bands_of(body, ids, &mut budget, &stop);
    assert_eq!(laid.bands.len(), shared.len(), "every joint has its bands");
    let (mut reads, mut speeds) = (KeptCorners::default(), KeptSpeeds::default());
    let mut holes: [Vec<Extent2d>; 2] = [Vec::new(), Vec::new()];
    let mut ends: Vec<VertexId> = (shared.iter())
        .flat_map(|&e| body.edge(e).unwrap().ends())
        .collect();
    ends.sort_unstable();
    ends.dedup();
    for v in ends {
        let at = body.vertex(v).unwrap().point();
        let toward = [0, 1].map(|k| super::super::toward_run(body, &laid.bands, v, k));
        let least = super::super::dropped_at(body, &laid.bands, v);
        let near = (v, corner::least_ball(ALLOWED));
        let mut walk = VertexWalk::new(body, &mut budget, &stop);
        let want = (0..2)
            .filter_map(|k| {
                let (f, s, uv) = (faces[k], surfaces[k], boxes[k]);
                reach_toward(&mut walk, f, s, uv, near, at, &toward[k])
            })
            .fold(least, f64::max);
        let ball = corner::local(
            &mut reads,
            body,
            faces,
            surfaces,
            bounds,
            v,
            0.0,
            ALLOWED,
            0.0,
            want,
            &laid.trims,
            &mut budget,
            &stop,
        );
        let Local::Ball { at, r, .. } = ball else {
            continue;
        };
        let mut walk = VertexWalk::new(body, &mut budget, &stop);
        for k in 0..2 {
            let (f, s, uv) = (faces[k], surfaces[k], boxes[k]);
            let (reads, to) = (&mut reads, &toward[k]);
            let hole = corner::hole(reads, &mut walk, f, s, uv, v, at, r, to, &mut speeds);
            if let Some(h) = hole {
                let cells = corner::spent(f, s, uv, v, at, r, h);
                holes[k].push(corner::grown(h, &cells, uv));
                holes[k].extend(corner::run_hole(&mut walk, f, s, uv, v, at, r, to));
            }
        }
    }
    let mut left = Vec::new();
    for (e, strips) in &laid.bands {
        for k in 0..2 {
            let u = (faces[k].loops().flat_map(scx_brep::Loop::uses))
                .find(|u| u.edge().id() == *e)
                .unwrap();
            let UseGeom::Pcurve { curve, interval } = u.geom() else {
                panic!("{e:?} has no pcurve");
            };
            for i in 0..=4096_u32 {
                let share = f64::from(i) / 4096.0;
                let q = curve.point(interval.min() + share * interval.length());
                let holds = |b: &Extent2d| {
                    let hair = 1e-12;
                    (b.x_min() - hair..=b.x_max() + hair).contains(&q.x)
                        && (b.y_min() - hair..=b.y_max() + hair).contains(&q.y)
                };
                if !holes[k].iter().any(holds) && !strips[k].within(boxes[k]).iter().any(holds) {
                    left.push((*e, k, share));
                }
            }
        }
    }
    left
}

/// Row PF9430: every point of a smooth joint lies in the hole of one of its ends or in its kept band,
/// on both faces, whichever is asked first, for planes, a cylinder and a torus and for their spline
/// copies, wherever the floor's frame is turned. The rounds of 0.6 about a foot of 3, 8 and 20 on
/// a floor turned by 0.3 are those whose graded cut at the first count is not proved: before the
/// next counts were tried, 249, 445 and 423 of the points read were in neither, and the balls
/// asked for reached 1.3 to 5.5 times as far as the ones proved.
#[test]
fn a_smooth_joint_lies_in_the_holes_at_its_ends_or_in_its_band() {
    let all = |body: &Brep, [a, b]: [FaceId; 2], tag: &str| {
        for ids in [[a, b], [b, a]] {
            let left = left_between(body, ids);
            assert!(left.is_empty(), "{tag}: {} from {:?}", left.len(), left[0]);
        }
    };
    for copies in [false, true] {
        for (foot, cuts) in [(3.0, &[0.8][..]), (8.0, &[1.2, 2.4]), (20.0, &[0.8])] {
            for (lean, turn) in [
                (0.0, 0.0),
                (0.0, 0.3),
                (1.2, 0.3),
                (0.0, 0.6131),
                (0.0, 1.226),
            ] {
                let (body, ids) = foot_round(foot, 0.6, cuts, lean, turn, copies);
                all(&body, ids, &format!("foot {foot} {lean} {turn} {copies}"));
            }
        }
        for (round, long) in [(0.6, 5.0), (2.1, 20.0)] {
            for (lean, turn) in [(0.0, 0.0), (0.0, 0.3), (1.2, 0.6131), (0.0, 1.9)] {
                let (body, ids) = bent_floor(round, long, lean, turn, copies);
                all(
                    &body,
                    ids,
                    &format!("wall {round} {long} {lean} {turn} {copies}"),
                );
            }
        }
    }
}

/// Row PF9430: a stop set at any place where the bands' proofs read it, in a tube's pieces, among the
/// pairs of pieces or between two counts, ends them there: they read and charge nothing more. The edge
/// of this joint is proved at the fourth count.
#[test]
fn a_stop_anywhere_in_the_bands_ends_them() {
    let (body, ids) = foot_round(8.0, 0.6, &[1.2, 2.4], 1.2, 0.3, true);
    let run = |stop: &Stop| {
        let mut budget = Budget::unlimited();
        let (shared, laid) = bands_of(&body, ids, &mut budget, stop);
        (laid.bands.len(), shared.len(), budget.used())
    };
    let ((bands, shared, units), polls) = stopped_at(0, run);
    assert_eq!(bands, shared);
    assert!(polls.len() > 1_000, "{}", polls.len());
    for at in (1..=polls.len()).step_by(polls.len() / 150) {
        let ((_, _, used), polls) = stopped_at(at, run);
        assert_eq!(polls.len(), at, "nothing is read past the stop");
        assert!(used <= units, "poll {at}: {used} of {units}");
    }
}

/// The check of a pair whose bands are stopped is cancelled, wherever that is, and nothing they proved
/// before is taken for an answer: two faces of a loft to a tangent tip.
#[test]
fn a_pair_whose_bands_are_stopped_is_cancelled() {
    let text = include_str!("../../../tests/data/loft_tangent_tip.scx.txt");
    let limits = scx_record::Limits::default();
    let body = scx_record::read_text(text, &Document::default(), limits).unwrap();
    let pair: Vec<FaceId> = body.faces().map(Face::id).take(2).collect();
    let run = |stop: &Stop| {
        let touch = super::super::Touching::Unasked;
        let mut budget = Budget::unlimited();
        super::super::run_pairs(&body, &[(pair[0], pair[1])], touch, &mut budget, stop)
    };
    let (whole, polls) = stopped_at(0, run);
    assert!(whole.is_ok());
    assert!(polls.len() > 100, "{}", polls.len());
    for at in (1..=polls.len()).step_by(polls.len().div_ceil(40)) {
        let (got, polls) = stopped_at(at, run);
        assert!(
            matches!(got, Err(crate::CheckError::Cancelled)),
            "poll {at}"
        );
        assert_eq!(polls.len(), at, "no band is read past the stop");
    }
}
