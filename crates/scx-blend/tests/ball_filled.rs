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
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, Vec3};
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
        let report = with_cx(|cx| scx_check::check(out, cx, Scope::Full).unwrap());
        assert!(
            report.is_clean() && report.class == Class::Solid,
            "{case}: {report:?}"
        );
    }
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
