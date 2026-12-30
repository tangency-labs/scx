// Written for solidcorex. Apache-2.0.
//! An end put onto a new plane past the wall its bevel ends on, where a step beside it stands
//! higher (row PF11250). The bevel runs from the end up to both walls, so past the lower one there
//! is no edge left between the two. The end takes the space to its new plane, tilted or not, and
//! the bevel stays on the higher step.
#![allow(clippy::unwrap_used)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_local::{GapCause, LocalError, LocalRefusal, ReplaceRefusal};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::direct;
use scx_surface::{Plane, Surface};

fn with<R>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let (doc, set) = (Document::default(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &set, &mut scratch, &stop, &NoTrace))
}

/// A block of 20 by 20 about the origin from z = -10, 10 high where y < 0 and 12 where y > 0, its
/// end at x = 10 bevelled along x + z = 19; and that end.
fn stepped(cx: &mut Cx<'_>) -> (Brep, FaceId) {
    let mut block = |at: [f64; 3], z: Vec3, x: Vec3, size: [f64; 3]| {
        let at = Frame::new(Point3::new(at[0], at[1], at[2]), z, x).unwrap();
        scx_make::block(&at, size.map(Length::from_mm), cx)
            .unwrap()
            .body
    };
    let all = block([-10.0; 3], Vec3::Z, Vec3::X, [20.0, 20.0, 22.0]);
    let step = block([-20.0, -20.0, 10.0], Vec3::Z, Vec3::X, [40.0, 20.0, 10.0]);
    // A slab of 200 on the bevel's plane, its corner 100 off along both of its sides.
    let (out, up) = (Vec3::new(1.0, 0.0, 1.0), Vec3::new(-1.0, 0.0, 1.0));
    let far = 100.0 * std::f64::consts::FRAC_1_SQRT_2;
    let bevel = block([10.0 + far, 100.0, 9.0 - far], out, up, [200.0; 3]);
    let b = boolean(&all, &step, BooleanOp::Subtract, cx).unwrap().body;
    let b = boolean(&b, &bevel, BooleanOp::Subtract, cx).unwrap().body;
    let b = b.compact().0;
    let end = |f: &scx_brep::Face<'_>| f.outward_flat().is_some_and(|(_, n)| n.x > 0.999);
    let end = b.faces().find(end).unwrap().id();
    assert_eq!(b.faces().count(), 9);
    (b, end)
}

/// The plane through (c, 0, 0) across x, tilted by `ty` over y and by `tz` over z.
fn plane(c: f64, ty: f64, tz: f64) -> Surface {
    let n = Vec3::new(1.0, ty, tz).normalized().unwrap().as_vec();
    let at = Frame::new(Point3::new(c, 0.0, 0.0), n, n.cross(Vec3::Y)).unwrap();
    Surface::Plane(Plane::new(at))
}

/// The volume up to that plane, by hand, one of the tilts 0 and the plane short of x = 9 all over.
fn by_hand(c: f64, ty: f64, tz: f64) -> f64 {
    let low = 200.0 * (10.0 + c) + 1000.0 * ty;
    // Over y the section is a parabola, which Simpson's rule takes exactly; over z the plane ends
    // the step up to `top`, and the bevel from there on.
    let section = |y: f64| {
        let x = c - ty * y;
        22.0 * (10.0 + x) - 0.5 * (x - 7.0) * (x - 7.0)
    };
    let top = (19.0 - c) / (1.0 - tz);
    let below = (10.0 + c) * (top + 10.0) - 0.5 * tz * (top * top - 100.0);
    let above = 29.0 * (12.0 - top) - 0.5 * (144.0 - top * top);
    low + if tz == 0.0 {
        (section(0.0) + 4.0 * section(5.0) + section(10.0)) * 10.0 / 6.0
    } else {
        10.0 * (below + above)
    }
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

#[test]
fn an_end_goes_past_the_lower_wall_of_a_stepped_bevel() {
    let tilts = [0.0_f64, 1e-12, 1e-9, 1e-6, 0.01];
    for proofs in [Proofs::Prove, Proofs::Sample] {
        with(proofs, |cx| {
            let (b, end) = stepped(cx);
            for c in [8.999_f64, 8.6] {
                for t in tilts.into_iter().flat_map(|t| [t, -t]) {
                    // At 8.999 the widest tilt comes back out to the bevel under the lower wall.
                    if c > 8.9 && t.abs() > 1e-5 {
                        continue;
                    }
                    for (ty, tz) in [(t, 0.0), (0.0, t)] {
                        let of = format!("{proofs:?} {c} {ty:e} {tz:e}");
                        let to = [(end, plane(c, ty, tz))];
                        let made = direct::replace_faces(&b, &to, cx).unwrap().body;
                        let count = [
                            made.faces().count(),
                            made.edges().count(),
                            made.vertices().count(),
                        ];
                        assert_eq!(count, [9, 21, 14], "{of}");
                        let (is, want) = (volume(&made, &of, cx), by_hand(c, ty, tz));
                        assert!((is - want).abs() < 1e-9, "{of}: {is} for {want}");
                    }
                }
            }
        });
    }
}

/// The bevel and the lower wall share an edge that is behind the new plane, and their line meets that plane only
/// 1e9 mm off, where it is no corner. The replacement alone has none to put there, and says that the edge
/// goes between the two faces.
#[test]
fn the_replacement_alone_does_not_run_the_bevel_on_to_a_far_corner() {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        with(proofs, |cx| {
            let (b, end) = stepped(cx);
            let made = scx_local::replace_faces(&b, &[(end, plane(8.999, 1e-12, 0.0))], cx);
            let why = made.map(|d| d.body.faces().count()).unwrap_err();
            assert!(
                matches!(
                    why,
                    LocalError::Refused(LocalRefusal::Replace(ReplaceRefusal::GapDoesNotClose {
                        cause: GapCause::EdgeVanishes { .. },
                        ..
                    }))
                ),
                "{why:?}"
            );
        });
    }
}

/// A block of 20 about the origin with two bevels along its end at x = 10, one down from the wall
/// z = 10 along x + 3z = 37, one from the side y = 10 along x + 3y = 34. The end and the first
/// bevel both go in by a hair under 3, the bevel past the end of the edge the wall has with the
/// second. The spaces meet the body a hair off its own corners, which no Boolean holds; the
/// replacement turns that edge over to the side y = 10 and is the body.
#[test]
fn an_end_and_its_bevel_go_in_where_no_space_is_held() {
    let by = 2.99999;
    let long = 10.0_f64.sqrt();
    for proofs in [Proofs::Prove, Proofs::Sample] {
        with(proofs, |cx| {
            let at = Frame::new(Point3::new(-10.0, -10.0, -10.0), Vec3::Z, Vec3::X).unwrap();
            let mut b = scx_make::block(&at, [Length::from_mm(20.0); 3], cx)
                .unwrap()
                .body;
            let normals = [
                Vec3::new(1.0, 0.0, 3.0) * (1.0 / long),
                Vec3::new(1.0, 3.0, 0.0) * (1.0 / long),
            ];
            for (n, d) in normals.into_iter().zip([37.0 / long, 34.0 / long]) {
                let x = n.cross(Vec3::X).normalized().unwrap().as_vec();
                let o = Point3::ORIGIN + n * d - x * 100.0 - n.cross(x) * 100.0;
                let at = Frame::new(o, n, x).unwrap();
                let slab = scx_make::block(&at, [Length::from_mm(200.0); 3], cx)
                    .unwrap()
                    .body;
                b = boolean(&b, &slab, BooleanOp::Subtract, cx).unwrap().body;
            }
            let b = b.compact().0;
            let to: Vec<(FaceId, Surface)> = [Vec3::X, normals[0]]
                .into_iter()
                .map(|n| {
                    let on = |f: &scx_brep::Face<'_>| {
                        f.outward_flat().is_some_and(|(_, m)| m.dot(n) > 0.999)
                    };
                    let f = b.faces().find(on).unwrap();
                    let by = scx_num::math::Affine::translation(n * -by);
                    (f.id(), f.surface().transformed(&by).unwrap().0)
                })
                .collect();
            let made = direct::replace_faces(&b, &to, cx).unwrap().body;
            assert_eq!(made.faces().count(), 8, "{proofs:?}");
            // The section over x, a parabola between these.
            let section = |x: f64| {
                let y = 10.0_f64.min((34.0 - x) / 3.0);
                let z = 10.0_f64.min((37.0 - x - by * long) / 3.0);
                (y + 10.0) * (z + 10.0)
            };
            let ends = [-10.0, 7.0 - by * long, 4.0, 10.0 - by];
            let want: f64 = ends
                .windows(2)
                .map(|w| {
                    let mid = section(0.5 * (w[0] + w[1]));
                    (section(w[0]) + 4.0 * mid + section(w[1])) * (w[1] - w[0]) / 6.0
                })
                .sum();
            let is = volume(&made, "two bevels", cx);
            assert!((is - want).abs() < 1e-8, "{proofs:?}: {is} for {want}");
        });
    }
}
