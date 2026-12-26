// Written for solidcorex. Apache-2.0.
//! Every edge of a convex part rounded at the size where the ball fills it across (row `PF8765`,
//! the pin's `ball_filled`, #34989): a cube at half its side is the ball, a square bar at half its
//! width a capsule. What is left is the union of the balls of that radius inside the part, so every
//! volume here is written from the drawing: the ball `4 pi r^3 / 3`, the capsule over a segment `l`
//! long `pi r^2 l` more.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, BlendOptions, Blended, InsertError, Size, blend_with};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document, EdgeId, Origin};
use scx_check::{Class, Scope};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;

use crate::sc::{block, cut, extrude_xy, line, mm, union, vol, with_cx};

fn all(b: &Brep) -> Vec<EdgeId> {
    b.edges().map(scx_brep::Edge::id).collect()
}

fn round(b: &Brep, edges: Vec<EdgeId>, r: f64, proofs: Proofs) -> Result<Blended, InsertError> {
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    let (doc, stop, mut scratch) = (Document::default(), Stop::new(), Scratch::new());
    let settings = Settings::new().with_proofs(proofs);
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend_with(b, &[ask], &BlendOptions::default(), &mut cx)
}

/// `b` with every edge rounded `r` is `want` in volume, of `faces` faces, in both modes.
fn is(case: &str, b: &Brep, r: f64, want: f64, faces: usize) {
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let done = round(b, all(b), r, proofs).unwrap_or_else(|e| panic!("{case}: {e}"));
        let out = &done.done.body;
        assert!(
            (vol(out) - want).abs() < 1e-6,
            "{case}: {} {want}",
            vol(out)
        );
        assert_eq!(out.faces().count(), faces, "{case}");
        if faces <= 3 {
            every_edge_named(case, &all(b), &done);
        }
        let report = with_cx(|cx| scx_check::check(out, cx, Scope::Full).unwrap());
        assert!(
            report.is_clean() && report.class == Class::Solid,
            "{case}: {report:?}"
        );
    }
}

/// Every edge of `edges` has its round named, by a face of the body on the round's own surface, once
/// a face, under its own place in the one ask (row `PF9473`: an application that reads no made face
/// takes the blend for one that did nothing).
fn every_edge_named(case: &str, edges: &[EdgeId], done: &Blended) {
    for (i, e) in edges.iter().enumerate() {
        let mine: Vec<_> = done.made.iter().filter(|m| m.edge() == *e).collect();
        assert!(!mine.is_empty(), "{case}: {e:?} has no face");
        for m in mine {
            assert_eq!((m.ask(), m.chain()), (0, i), "{case}");
            let face = done.done.body.face(m.face()).unwrap();
            let round = m.blend().exact().unwrap().surface();
            assert_eq!(&round, face.surface(), "{case}: {e:?}");
        }
    }
    assert!(
        done.made.iter().all(|m| edges.contains(&m.edge())),
        "{case}"
    );
}

fn ball(r: f64) -> f64 {
    4.0 / 3.0 * PI * r * r * r
}

#[test]
fn a_cube_rounded_by_half_its_side_is_the_ball() {
    for at in [[0.0; 3], [1000.0, -500.0, 300.0]] {
        let cube = block(at, [20.0; 3]);
        is("cube", &cube, 10.0, 4_188.790_204_786_391, 1);
    }
}

#[test]
fn a_square_bar_rounded_by_half_its_width_is_a_capsule() {
    for size in [[40.0, 20.0, 20.0], [20.0, 40.0, 20.0], [20.0, 20.0, 40.0]] {
        let want = ball(10.0) + PI * 100.0 * 20.0;
        is(&format!("{size:?}"), &block([0.0; 3], size), 10.0, want, 3);
    }
}

/// A plate at half its thickness is neither: the balls' centres fill a rectangle `a x b`, so it is
/// the slab over that, a half cylinder along its outline and the ball's quarters at its corners,
/// made by the usual rounds.
#[test]
fn a_plate_rounded_by_half_its_thickness_keeps_its_flats() {
    let (r, a, b) = (10.0, 20.0, 10.0);
    let want = ball(r) + PI * r * r * (a + b) + 2.0 * r * a * b;
    is("plate", &block([0.0; 3], [40.0, 30.0, 20.0]), r, want, 18);
}

/// A right prism on the 3-4-5 triangle, its inscribed circle 1 in radius: a capsule along it, and
/// where the prism is 2 high, the ball that touches all five faces.
#[test]
fn a_triangular_bar_at_its_inscribed_circle_is_a_capsule() {
    for (h, faces) in [(9.0, 3), (2.0, 1)] {
        let sides = vec![
            line([0.0, 0.0], [4.0, 0.0]),
            line([4.0, 0.0], [0.0, 3.0]),
            line([0.0, 3.0], [0.0, 0.0]),
        ];
        let bar = extrude_xy(sides, vec![], 0.0, h);
        is(
            &format!("{h}"),
            &bar,
            1.0,
            ball(1.0) + PI * (h - 2.0),
            faces,
        );
    }
}

/// The ball comes from the eight corners and the cube's own entities are gone; a capsule's side from
/// the four edges along it, each end from its own four corners.
#[test]
fn the_ball_and_the_capsule_say_what_they_came_from() {
    for (size, from) in [
        ([20.0, 20.0, 20.0], vec![(8, 0)]),
        ([40.0, 20.0, 20.0], vec![(0, 4), (4, 0), (4, 0)]),
    ] {
        let b = block([0.0; 3], size);
        let done = round(&b, all(&b), 10.0, Proofs::Sample).unwrap().done;
        let faces = &done.changes.faces;
        assert_eq!(faces.removed.len(), 6);
        assert_eq!(done.changes.edges.removed.len(), 12);
        assert_eq!(done.changes.vertices.removed.len(), 8);
        let mut got: Vec<(usize, usize)> = faces
            .created
            .iter()
            .map(|(_, o)| {
                let of = |f: fn(&Origin) -> bool| o.iter().filter(|o| f(o)).count();
                (
                    of(|o| matches!(o, Origin::Vertex(_))),
                    of(|o| matches!(o, Origin::Edge(_))),
                )
            })
            .collect();
        got.sort_unstable();
        assert_eq!(got, from, "{size:?}");
    }
}

/// The height of the centre of the ball on `face`, `None` for the barrel.
fn height(done: &Blended, face: scx_brep::FaceId) -> Option<f64> {
    match done.done.body.face(face).unwrap().surface() {
        Surface::Sphere(s) => Some(s.frame().origin().z),
        Surface::Cylinder(_) => None,
        other => panic!("{other:?}"),
    }
}

fn same(x: Option<f64>, y: Option<f64>) -> bool {
    match (x, y) {
        (Some(x), Some(y)) => (x - y).abs() < 1e-6,
        (x, y) => x.is_none() && y.is_none(),
    }
}

/// Each edge of a capsule's part and the face its round is, by hand: the barrel along a side, the ball
/// of its own end beside a cap, however near the other end the edge's corners are (t2, 1312P). `on`
/// gives the height of the ball's centre for an edge from its two ends, `None` for the barrel.
fn edges_go_to(case: &str, b: &Brep, done: &Blended, on: &dyn Fn(Point3, Point3) -> Option<f64>) {
    for made in &done.made {
        let e = b.edge(made.edge()).unwrap();
        let (p, q) = (e.start().point(), e.end().point());
        let (got, on) = (height(done, made.face()), on(p, q));
        assert!(same(got, on), "{case}: {p:?} {q:?}: {got:?} for {on:?}");
    }
}

/// The faces come from the same as [`edges_go_to`] has it: the barrel from its edges, a ball from its
/// end's corners.
fn faces_come_from(
    case: &str,
    b: &Brep,
    done: &Blended,
    on: &dyn Fn(Point3, Point3) -> Option<f64>,
) {
    for (face, from) in &done.done.changes.faces.created {
        for o in from {
            let ends = match *o {
                Origin::Edge(e) => {
                    let e = b.edge(e).unwrap();
                    on(e.start().point(), e.end().point())
                }
                // the corners of a cap are the ends of its own edges
                Origin::Vertex(v) => b
                    .edges()
                    .filter(|e| [e.start().id(), e.end().id()].contains(&v))
                    .find_map(|e| on(e.start().point(), e.end().point())),
                ref other => panic!("{case}: {other:?}"),
            };
            assert!(same(height(done, *face), ends), "{case}: {o:?}");
        }
    }
}

/// A square bar under a top that leans 1 in 1 both ways, its lowest corner's upright 8 long, below
/// the lower centre: that upright is the barrel's, and the top's edges there the upper ball's. And
/// its mirror, upside down.
#[test]
fn an_edge_of_a_leaning_capsule_goes_to_the_round_that_touches_its_faces() {
    let plan = [[-10.0, -10.0], [10.0, -10.0], [10.0, 10.0], [-10.0, 10.0]];
    let top = 28.0 - 10.0 * 3.0_f64.sqrt();
    let want = 4000.0 / 3.0 * PI + 100.0 * PI * (top - 10.0);
    for sign in [1.0, -1.0] {
        let low = plan.map(|[x, y]| Point3::new(x, y, 0.0));
        let high = plan.map(|[x, y]| Point3::new(x, y, sign * (28.0 + x + y)));
        let points = [low, high].concat();
        let mut rings = vec![vec![0, 3, 2, 1], vec![4, 5, 6, 7]];
        rings.extend((0..4).map(|k| vec![k, (k + 1) % 4, 4 + (k + 1) % 4, 4 + k]));
        if sign < 0.0 {
            for r in &mut rings {
                r.reverse();
            }
        }
        let rings: Vec<&[usize]> = rings.iter().map(Vec::as_slice).collect();
        let b = with_cx(|cx| scx_make::polyhedron(&points, &rings, cx).unwrap().body);
        let case = format!("leaning {sign}");
        is(&case, &b, 10.0, want, 3);
        let done = round(&b, all(&b), 10.0, Proofs::Sample).unwrap();
        let on = |p: Point3, q: Point3| {
            let at = |v: Point3| v.z.abs() < 1e-9;
            match (at(p), at(q)) {
                (true, true) => Some(sign * 10.0),
                (false, false) => Some(sign * top),
                _ => None,
            }
        };
        edges_go_to(&case, &b, &done, &on);
        faces_come_from(&case, &b, &done, &on);
    }
}

/// A triangular bar whose corners are cut flat clear of the inscribed circle: the ball touches three
/// of its six sides. The flats go whole, and say so; of the two edges a flat's sides stand for one is
/// named, and each named goes where it does without the flats.
#[test]
fn an_edge_of_a_flat_the_ball_misses_goes_where_the_corner_s_would() {
    let h = 3.0_f64.sqrt();
    // the triangle about the circle of 10, its corners at 20, cut square at 15
    let ring: Vec<[f64; 2]> = [90.0_f64, 210.0, 330.0]
        .iter()
        .flat_map(|a| {
            let (s, c) = (fmath::sin(a.to_radians()), fmath::cos(a.to_radians()));
            [-5.0 / h, 5.0 / h].map(|w| [15.0 * c - w * s, 15.0 * s + w * c])
        })
        .collect();
    let n = ring.len();
    let points: Vec<Point3> = [0.0, 40.0]
        .iter()
        .flat_map(|&z| ring.iter().map(move |q| Point3::new(q[0], q[1], z)))
        .collect();
    let mut rings: Vec<Vec<usize>> = vec![(0..n).rev().collect(), (n..2 * n).collect()];
    rings.extend((0..n).map(|k| vec![k, (k + 1) % n, n + (k + 1) % n, n + k]));
    let rings: Vec<&[usize]> = rings.iter().map(Vec::as_slice).collect();
    let b = with_cx(|cx| scx_make::polyhedron(&points, &rings, cx).unwrap().body);
    let want = 4000.0 / 3.0 * PI + 2000.0 * PI;
    let done = round(&b, all(&b), 10.0, Proofs::Sample).unwrap();
    let off = (vol(&done.done.body) - want).abs();
    assert!(off < 1e-6 && done.done.body.faces().count() == 3, "{off}");
    assert_eq!((features_gone(&done), done.made.len()), (3, 9));
    edges_go_to("cut corners", &b, &done, &|p, q| {
        ((p.z - q.z).abs() < 1e-9).then_some(if p.z < 20.0 { 10.0 } else { 30.0 })
    });
}

/// Past half the side no ball of the size is in the cube: refused, naming the size that gives the
/// ball. A hair past it, within the edges' own accuracy, is that size.
#[test]
fn a_cube_past_half_its_side_is_refused_naming_it() {
    let cube = block([0.0; 3], [20.0; 3]);
    for r in [10.0 + 1e-4, 10.1, 15.0, 25.0] {
        match round(&cube, all(&cube), r, Proofs::Sample) {
            Err(e @ InsertError::TooLarge { fits, .. }) => {
                assert_eq!(e.kind(), ErrorKind::Refused);
                assert!((fits - 10.0).abs() < 1e-9, "{r}: {fits}");
            }
            other => panic!("{r}: {:?}", other.map(|b| vol(&b.done.body))),
        }
    }
    for r in [10.0 - 1e-9, 10.0 + 1e-9] {
        is(&format!("{r}"), &cube, r, ball(10.0), 1);
    }
}

/// The cube written as nets is the same ball.
#[test]
fn a_net_cube_is_the_same_ball() {
    let net = scx_bodyq::nurbs_twin(&block([0.0; 3], [20.0; 3]), &[])
        .unwrap()
        .body;
    is("net", &net, 10.0, ball(10.0), 1);
}

/// A bar 200 m long whose sides widen by 4e-10 a length: moved in by 10 they meet at the origin at an
/// angle no determinant tells from none, and the ball of 10 runs from there over the 100 m to the
/// far cap. Built or refused, it is never the little that stands at the far end.
/// Today its narrow end refuses it (row `PF3962`) before the ball is asked; that the ball's own reading
/// declines it is `a_bar_a_hair_wider_at_one_end_is_not_its_end`.
#[test]
fn a_bar_a_hair_wider_at_one_end_keeps_its_length() {
    let k = 4e-10;
    // the slanted cap, `-0.8 x + 0.6 y = 80010`, on the sides `y = +-(10 + k x)`
    let on = |side: f64| {
        let x = (0.6 * side * 10.0 - 80_010.0) / (0.8 - 0.6 * side * k);
        [x, side * (10.0 + k * x)]
    };
    let far = |side: f64| [100_010.0, side * (10.0 + k * 100_010.0)];
    let at = [on(-1.0), far(-1.0), far(1.0), on(1.0)];
    let sides = (0..4).map(|i| line(at[i], at[(i + 1) % 4])).collect();
    let bar = extrude_xy(sides, vec![], -10.0, 10.0);
    for proofs in [Proofs::Sample, Proofs::Prove] {
        match round(&bar, all(&bar), 10.0, proofs) {
            Ok(out) => {
                let v = vol(&out.done.body);
                assert!(v > PI * 100.0 * 100_000.0, "{proofs:?}: {v}");
            }
            Err(e) => assert_eq!(e.kind(), ErrorKind::Refused, "{proofs:?}: {e}"),
        }
    }
}

/// Not this blend: an edge left out, a cube standing on a plate, all its own upper edges asked.
#[test]
fn a_cube_with_an_edge_left_sharp_is_no_ball() {
    let cube = block([0.0; 3], [20.0; 3]);
    let mut eleven = all(&cube);
    eleven.pop();
    let stands = union(
        &block([-20.0, -20.0, -10.0], [60.0, 60.0, 10.0]),
        &block([0.0; 3], [20.0; 3]),
    );
    let upper: Vec<EdgeId> = stands
        .edges()
        .filter(|e| e.start().point().z.max(e.end().point().z) > 1.0)
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(upper.len(), 8);
    for (what, b, edges) in [("eleven", &cube, eleven), ("standing", &stands, upper)] {
        if let Ok(out) = round(b, edges, 10.0, Proofs::Sample) {
            let out = out.done.body;
            assert!(vol(&out) > ball(10.0) + 1.0, "{what}: {}", vol(&out));
            assert!(out.faces().count() > 1, "{what}");
        }
    }
}

/// The block `size` from the origin less its far corner, past the plane `t` in along each edge.
pub fn less_corner(size: [f64; 3], t: f64) -> Brep {
    let n = Vec3::new(1.0, 1.0, 1.0) * (1.0 / 3f64.sqrt());
    let x = Vec3::new(1.0, -1.0, 0.0) * (1.0 / 2f64.sqrt());
    let y = n.cross(x);
    let far = Point3::new(size[0], size[1], size[2]);
    let foot = far - n * (t / 3f64.sqrt()) - x * 20.0 - y * 20.0;
    let frame = Frame::new(foot, n, x).unwrap();
    let tool = with_cx(|cx| scx_make::block(&frame, [mm(40.0); 3], cx).unwrap().body);
    cut(&block([0.0; 3], size), &tool)
}

/// The faces a blend says it took away as features of their own.
fn features_gone(b: &Blended) -> usize {
    let warnings = b.done.report.warnings.iter();
    warnings
        .filter(|w| matches!(w.kind, WarningKind::FeatureRemoved { .. }))
        .count()
}

/// A cube and a bar with a small corner cut off, every edge rounded at half the width: the cut's face
/// is used up by its own rounds (row `PF8547`) and the ball fills the part (this row), so both
/// could take the pick. The ball explains all of it and is asked first: the cut goes like the other
/// faces, no feature of its own. Either way round the body is the same.
#[test]
fn a_whole_pick_is_the_ball_before_a_corner_face_used_up() {
    for (size, want, faces) in [
        ([20.0, 20.0, 20.0], ball(10.0), 1),
        ([40.0, 20.0, 20.0], ball(10.0) + PI * 100.0 * 20.0, 3),
    ] {
        let b = less_corner(size, 4.0);
        assert_eq!(b.faces().count(), 7);
        is(&format!("{size:?}"), &b, 10.0, want, faces);
        let made = round(&b, all(&b), 10.0, Proofs::Sample).unwrap();
        assert_eq!(features_gone(&made), 0, "{size:?}");
        assert_eq!(made.done.changes.faces.removed.len(), 7, "{size:?}");
    }
}

/// The same parts with the cut's three edges picked and the three that run out of it, no more: the
/// ball does not answer for a part of the edges, whatever the size, and the corner is rounded as the
/// sharp one the cut closes to, the cut named as gone.
#[test]
fn a_partial_pick_is_the_corner_face_and_not_the_ball() {
    for size in [[20.0, 20.0, 20.0], [40.0, 20.0, 20.0]] {
        let b = less_corner(size, 2.0);
        let on = |p: Point3| (size.iter().sum::<f64>() - 2.0 - p.x - p.y - p.z).abs() < 1e-6;
        let picks: Vec<EdgeId> = b
            .edges()
            .filter(|e| on(e.start().point()) || on(e.end().point()))
            .map(scx_brep::Edge::id)
            .collect();
        assert_eq!(picks.len(), 6);
        for r in [3.0, 10.0] {
            let long: f64 = size.iter().map(|s| s - r).sum();
            let want = size.iter().product::<f64>()
                - (1.0 - PI / 4.0) * r * r * long
                - (1.0 - PI / 6.0) * r * r * r;
            for proofs in [Proofs::Sample, Proofs::Prove] {
                let case = format!("{size:?} {r} {proofs:?}");
                let made =
                    round(&b, picks.clone(), r, proofs).unwrap_or_else(|e| panic!("{case}: {e}"));
                let got = vol(&made.done.body);
                assert!((got - want).abs() < 1e-5, "{case}: {got} {want}");
                assert_eq!(features_gone(&made), 1, "{case}");
            }
        }
        // every edge but one far from the cut: not the ball either
        let mut most = all(&b);
        let far = most.iter().position(|e| !picks.contains(e)).unwrap();
        most.remove(far);
        if let Ok(made) = round(&b, most, 10.0, Proofs::Sample) {
            let filled = ball(10.0) + PI * 100.0 * (size[0] - 20.0);
            assert!(vol(&made.done.body) > filled + 1.0, "{size:?}");
        }
    }
}
