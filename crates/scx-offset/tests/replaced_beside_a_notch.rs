// Written for solidcorex. Apache-2.0.
//! A bevelled end put onto a leaning plane beside a notch that is cut through the bevel (row
//! PF11278). The roof of the notch meets the bevel in an edge behind the end. Where the plane comes
//! to that edge at the notch's own wall, it cuts the edge and the body is the block up to the plane.
//! Where the whole edge is left standing in front of the plane, no edge the block has comes to it,
//! and the end is refused: the roof run on over the notch's wall would leave a lip along the bevel.
#![allow(clippy::unwrap_used)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_local::{GapCause, LocalError, LocalRefusal, Motion, MoveRefusal, ReplaceRefusal};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{OffsetError, direct};
use scx_surface::{Plane, Surface};

fn with<R>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let (doc, set) = (Document::default(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &set, &mut scratch, &stop, &NoTrace))
}

/// A block of 20 about the origin, its end at x = 10 bevelled 1 deep on the wall z = 10 and `b`
/// down the end, with a notch 1.5 deep where y > 5, from 3 `b` under that wall up to half of `b`;
/// and that end.
fn notched(b: f64, cx: &mut Cx<'_>) -> (Brep, FaceId) {
    let mut block = |at: [f64; 3], z: Vec3, x: Vec3, size: [f64; 3]| {
        let at = Frame::new(Point3::new(at[0], at[1], at[2]), z, x).unwrap();
        scx_make::block(&at, size.map(Length::from_mm), cx)
            .unwrap()
            .body
    };
    let all = block([-10.0; 3], Vec3::Z, Vec3::X, [20.0; 3]);
    let notch = [20.0, 10.0, 2.5 * b];
    let notch = block([8.5, 5.0, 10.0 - 3.0 * b], Vec3::Z, Vec3::X, notch);
    // A slab of 200 on the bevel's plane, its corner 100 off along both of its sides.
    let long = fmath::hypot(b, 1.0);
    let (out, up) = (Vec3::new(b, 0.0, 1.0), Vec3::new(-1.0, 0.0, b));
    let at = Point3::new(9.0, 100.0, 10.0) - up * (100.0 / long);
    let bevel = block([at.x, at.y, at.z], out, up, [200.0; 3]);
    let b = boolean(&all, &bevel, BooleanOp::Subtract, cx).unwrap().body;
    let b = boolean(&b, &notch, BooleanOp::Subtract, cx).unwrap().body;
    let b = b.compact().0;
    let end = |f: &scx_brep::Face<'_>| {
        f.outward_flat()
            .is_some_and(|(at, n)| n.x > 0.999 && at.x > 9.9)
    };
    let end = b.faces().find(end).unwrap().id();
    assert_eq!(b.faces().count(), 11);
    (b, end)
}

/// The plane x + `ty` y = `c`.
fn plane(c: f64, ty: f64) -> Surface {
    let n = Vec3::new(1.0, ty, 0.0).normalized().unwrap().as_vec();
    let at = Frame::new(Point3::new(c, 0.0, 0.0), n, Vec3::Z).unwrap();
    Surface::Plane(Plane::new(at))
}

fn volume(b: &Brep, of: &str, cx: &mut Cx<'_>) -> f64 {
    let c = scx_check::check(b, cx, scx_check::Scope::Full).unwrap();
    let solid = c.is_clean() && c.class == scx_check::Class::Solid;
    assert!(solid, "{of}: {c:?}");
    let near = scx_mass::RelAccuracy::new(1e-13).unwrap();
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    scx_mass::volume(b, near, &mut Scratch::new(), &mut budget, &stop)
        .unwrap()
        .value
}

/// That the edit was refused because the edge of the bevel and the notch's side wall vanishes.
fn vanishes(made: Result<Brep, OffsetError>, body: &Brep, of: &str) {
    let why = made.map(|b| b.faces().count()).unwrap_err();
    let edge = match &why {
        OffsetError::Local(LocalError::Refused(LocalRefusal::Replace(
            ReplaceRefusal::GapDoesNotClose {
                cause: GapCause::EdgeVanishes { edge },
                ..
            },
        ))) => Some(*edge),
        _ => None,
    };
    assert!(edge.is_some(), "{of}: {why:?}");
    let edge = edge.unwrap();
    let ends = body.edge(edge).unwrap().ends();
    let ends = ends.map(|v| body.vertex(v).unwrap().point());
    let on = |p: Point3| (p.y - 5.0).abs() < 1e-9 && p.x > 9.4;
    assert!(ends.into_iter().all(on), "{of}: {ends:?}");
}

/// How far the end goes in, as x at y = 0.
const TO: [f64; 3] = [9.001, 9.00001, 9.000_001];

#[test]
fn an_end_that_leaves_the_notchs_lip_in_front_of_it_is_refused() {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        with(proofs, |cx| {
            for b in [1.0, 3.0] {
                let (body, end) = notched(b, cx);
                for c in TO {
                    let made = direct::replace_faces(&body, &[(end, plane(c, 0.05))], cx);
                    vanishes(
                        made.map(|d| d.body),
                        &body,
                        &format!("{proofs:?} {b} {c}: replaced"),
                    );
                    // The same edit as a motion, the bevel in its plane.
                    let by = Motion::TurnThenShift {
                        point: Point3::new(10.0, 0.0, 0.0),
                        axis: Vec3::Z.normalized().unwrap(),
                        angle: fmath::atan(0.05),
                        shift: Vec3::new(c - 10.0, 0.0, 0.0),
                    };
                    let made = crate::in_plane::move_faces(&body, &[end], by, cx);
                    // Refused before the flip is asked: the space the end sweeps leaves the lip.
                    let why = made.map(|d| d.body.faces().count()).unwrap_err();
                    let past = matches!(
                        &why,
                        OffsetError::Local(LocalError::Refused(LocalRefusal::Move(
                            MoveRefusal::PassesEnd { faces },
                        ))) if *faces == [end]
                    );
                    assert!(past, "{proofs:?} {b} {c}: moved: {why:?}");
                }
            }
        });
    }
}

#[test]
fn an_end_that_leans_the_other_way_cuts_the_lip_off() {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        with(proofs, |cx| {
            for b in [1.0, 3.0] {
                let (body, end) = notched(b, cx);
                for c in TO {
                    let of = format!("{proofs:?} {b} {c}");
                    let made = direct::replace_faces(&body, &[(end, plane(c, -0.05))], cx);
                    let is = volume(&made.unwrap().body, &of, cx);
                    // The end is at x = c + y / 20, up to c + 0.5. Less than the block up to there:
                    // the wedge over the bevel from x = 9 on, and the notch, which counts double
                    // what is over the bevel under its roof, from x = 9.5 on.
                    let past = |x: f64| b * fmath::powi(x.max(0.0), 3) / (6.0 * 0.05);
                    let notch = 2.5 * b * 5.0 * (c + 0.375 - 8.5);
                    let want = 400.0 * (10.0 + c) - past(c - 8.5) - notch + past(c - 9.0);
                    assert!((is - want).abs() < 1e-9, "{of}: {is} for {want}");
                }
            }
        });
    }
}

/// A notch along the edge x = z = 0 of a block 20 by 3 by 17, half a millimetre wide and 0.3 high,
/// chamfered, from the front y = -3 to an end that leans both ways. The end goes out until one of
/// its corners has passed the front by a thousandth. The front closes over that corner: its new
/// corners lie behind the old one on the lines of the edges there, and are right.
#[test]
fn a_notchs_end_at_its_mouth_closes_the_front_over_its_corner() {
    let end = |x: f64, z: f64| 0.05 * x - 0.1 * z + 0.01;
    // The slab that cuts the notch, as (x, z) round the outline seen along +y.
    let outline = [[-0.5 - 1.0 / 0.6, -1.0], [1.0, -1.0], [1.0, 0.9]];
    let corners = [[-0.5, 0.0], [0.0, 0.0], [0.0, 0.3]];
    let past = 1e-3;
    // How far the end goes along y, for its corner at (0, 0.3) to stand `past` in front.
    let by = 3.0 + end(0.0, 0.3) + past;
    for proofs in [Proofs::Prove, Proofs::Sample] {
        with(proofs, |cx| {
            let at = Frame::new(Point3::new(-20.0, -3.0, 0.0), Vec3::Z, Vec3::X).unwrap();
            let all = scx_make::block(&at, [20.0, 3.0, 17.0].map(Length::from_mm), cx).unwrap();
            let front = outline.map(|[x, z]| Point3::new(x, -8.0, z));
            let back = outline.map(|[x, z]| Point3::new(x, end(x, z), z));
            let points = [front, back].concat();
            let rings = [
                vec![0, 1, 2],
                vec![5, 4, 3],
                vec![1, 0, 3, 4],
                vec![2, 1, 4, 5],
                vec![0, 2, 5, 3],
            ];
            let tool = scx_make::polyhedron(&points, &rings, cx).unwrap().body;
            let body = boolean(&all.body, &tool, BooleanOp::Subtract, cx).unwrap();
            let leans = |f: &scx_brep::Face<'_>| {
                f.outward_flat()
                    .is_some_and(|(_, n)| n.y < -0.9 && n.y > -0.9999)
            };
            let pick = body.body.faces().find(leans).unwrap().id();
            let go = by / (1.0_f64 + 0.05 * 0.05 + 0.1 * 0.1).sqrt();
            let go = Motion::Offset(Length::from_mm(go));
            let made = direct::move_faces(&body.body, &[pick], go, cx).unwrap();
            let is = volume(&made.body, "mouth", cx);
            // What is left of the notch, a prism over its triangle, without what is in front.
            let left = corners.map(|[x, z]| end(x, z) + 3.0 - by);
            let [a, b, c] = left;
            let area = 0.5 * 0.5 * 0.3;
            let notch = area * (a + b + c) / 3.0
                + area * fmath::powi(past, 3) / (3.0 * (past + a) * (past + b));
            let want = 20.0 * 3.0 * 17.0 - notch;
            assert!((is - want).abs() < 1e-9, "{proofs:?}: {is} for {want}");
        });
    }
}
