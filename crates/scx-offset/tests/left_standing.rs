// Written for solidcorex. Apache-2.0.
//! A flat face moved past a face beside it keeps its own footprint and leaves that face where it
//! is (rulings D108 and D129). Offset Face, the direct move and the plain move say so, `LeftStanding`, once for
//! each face left, with how far it stands over the moved one (row PF8520).
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings, Warning, WarningKind};
use scx_brep::{Brep, Changes, Document, Entity, FaceId};
use scx_local::{Goes, LocalError, Motion, move_faces, move_faces_with, say_left_standing};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath::acos;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, direct, offset_faces, offset_faces_with, shell};
use scx_surface::Surface;
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn run<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn made<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    run(Proofs::Prove, f)
}

fn at([x, y, z]: [f64; 3]) -> Frame {
    Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap()
}

fn rod(foot: [f64; 3], r: f64, h: f64) -> Brep {
    made(|cx| scx_make::cylinder(&at(foot), mm(r), mm(h), cx))
        .unwrap()
        .body
}

fn block(o: [f64; 3], size: [f64; 3]) -> Brep {
    made(|cx| scx_make::block(&at(o), size.map(mm), cx))
        .unwrap()
        .body
}

fn with(a: &Brep, tools: &[Brep], op: BooleanOp) -> Brep {
    tools.iter().fold(a.clone(), |a, t| {
        made(|cx| boolean(&a, t, op, cx)).unwrap().body
    })
}

fn less(a: &Brep, tools: &[Brep]) -> Brep {
    with(a, tools, BooleanOp::Subtract)
}

fn plus(a: &Brep, tools: &[Brep]) -> Brep {
    with(a, tools, BooleanOp::Union)
}

/// The one flat face at the height `z`.
fn level(b: &Brep, z: f64) -> FaceId {
    let all: Vec<FaceId> = b
        .faces()
        .filter(|f| {
            matches!(f.surface(), Surface::Plane(p)
                if p.frame().z().z.abs() > 0.5 && (p.frame().origin().z - z).abs() < 1e-9)
        })
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(all.len(), 1, "{z}");
    all[0]
}

fn clean_volume(b: &Brep, cx: &mut Cx<'_>) -> f64 {
    let c = scx_check::check(b, cx, scx_check::Scope::Full).unwrap();
    assert!(c.is_clean() && c.class == scx_check::Class::Solid, "{c:?}");
    scx_mass::volume(
        b,
        scx_mass::RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The outline of the moved face's footprint where a face stands over it, by hand: whether the place
/// x, y is on it.
type Foot<'a> = &'a dyn Fn(f64, f64) -> bool;

/// Nothing stands.
const NONE: Foot<'static> = &|_, _| false;

fn close(a: f64, b: f64) -> bool {
    (a - b).abs() < 1e-6
}

/// On the outline of the rectangle, not at a corner.
fn on_box([x0, x1]: [f64; 2], [y0, y1]: [f64; 2]) -> impl Fn(f64, f64) -> bool {
    move |x, y| {
        ((close(x, x0) || close(x, x1)) && y > y0 && y < y1)
            || ((close(y, y0) || close(y, y1)) && x > x0 && x < x1)
    }
}

/// On the circle.
fn on_ring([x0, y0]: [f64; 2], r: f64) -> impl Fn(f64, f64) -> bool {
    move |x, y| close(((x - x0) * (x - x0) + (y - y0) * (y - y0)).sqrt(), r)
}

/// What `warnings` say was left standing: the height it is at and how far over the moved face,
/// in that order. The face named is the one of `b` at that height, still there in `body`, and
/// the place is on `foot` at that height.
fn left(
    b: &Brep,
    body: &Brep,
    changes: &Changes,
    warnings: &[Warning],
    by: FaceId,
    foot: Foot<'_>,
) -> Vec<[f64; 2]> {
    let mut all = Vec::new();
    for w in warnings {
        let WarningKind::LeftStanding {
            at,
            above,
            passed,
            by: moved,
        } = w.kind
        else {
            continue;
        };
        assert_eq!(moved, by);
        let Entity::Face(part) = w.entity else {
            panic!("{w:?}")
        };
        assert!(changes.faces.kept(passed).contains(&part), "{w:?}");
        let height = |b: &Brep, f| b.face(f).unwrap().uses().next().unwrap().start().point().z;
        let [x, y, z] = at.map(scx_brep::op::Mm::mm);
        assert!(foot(x, y), "{w:?}");
        assert!((height(b, passed) - z).abs() < 1e-6, "{w:?}");
        assert!((height(body, part) - z).abs() < 1e-6, "{w:?}");
        all.push([z, above.mm()]);
    }
    all.sort_by(|a, b| a[0].total_cmp(&b[0]));
    all
}

/// The flat face of `b` at `z` moved up by `by` (down where negative), by Offset Face and the direct
/// move under both proof modes: the volume, and what is said to stand. The same of the plain move
/// where it builds: it refuses some of these (row PF8482).
fn moved(b: &Brep, z: f64, by: f64, volume: f64, want: &[[f64; 2]], foot: Foot<'_>) {
    let face = level(b, z);
    let check = |body: &Brep, changes: &Changes, said: &[Warning], what: &str, cx: &mut Cx<'_>| {
        let got = clean_volume(body, cx);
        assert!(
            (got - volume).abs() < 1e-5,
            "{what} {z} by {by}: {got} for {volume}"
        );
        let left = left(b, body, changes, said, face, foot);
        assert!(
            left.len() == want.len()
                && left
                    .iter()
                    .flatten()
                    .zip(want.iter().flatten())
                    .all(|(a, b)| (a - b).abs() < 1e-6),
            "{what} {z} by {by}: {left:?} for {want:?}"
        );
    };
    for proofs in [Proofs::Prove, Proofs::Sample] {
        run(proofs, |cx| {
            let d = offset_faces_with(
                b,
                &[(face, mm(by))],
                Join::Extend,
                scx_local::PastEnd::AsBefore,
                cx,
            )
            .unwrap_or_else(|e| panic!("offset {z} by {by}: {e:?}"));
            check(&d.body, &d.changes, &d.report.warnings, "offset", cx);
        });
        run(proofs, |cx| {
            let d = direct::move_faces_with(
                b,
                &[face],
                Motion::Translate(Vec3::Z * by),
                scx_local::PastEnd::AsBefore,
                cx,
            )
            .unwrap_or_else(|e| panic!("move {z} by {by}: {e:?}"));
            check(&d.body, &d.changes, &d.report.warnings, "move", cx);
        });
        run(proofs, |cx| {
            match move_faces_with(
                b,
                &[face],
                Motion::Translate(Vec3::Z * by),
                scx_local::PastEnd::AsBefore,
                cx,
            ) {
                Ok(d) => check(&d.body, &d.changes, &d.report.warnings, "plain move", cx),
                Err(LocalError::Refused(_)) => {}
                Err(e) => panic!("plain move {z} by {by}: {e:?}"),
            }
        });
    }
}

/// The plain move builds a boss sunk into the middle of its plate past a void in it, and says that
/// the plate stands. With no void on its way it refuses, `GapDoesNotClose`.
#[test]
fn the_plain_move_says_it_too() {
    let boss = plus(
        &block([0.; 3], [40., 40., 20.]),
        &[block([15., 15., 20.], [10.; 3])],
    );
    let b = less(&boss, &[block([18., 18., 12.], [4.; 3])]);
    let top = level(&b, 30.);
    let foot: Foot<'_> = &on_box([15., 25.], [15., 25.]);
    for (by, volume, want) in [(-5., 32436., &[][..]), (-22., 30800., &[[20., 12.]])] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            run(proofs, |cx| {
                let d = move_faces(&b, &[top], Motion::Translate(Vec3::Z * by), cx).unwrap();
                assert!((clean_volume(&d.body, cx) - volume).abs() < 1e-5, "{by}");
                let said = left(&b, &d.body, &d.changes, &d.report.warnings, top, foot);
                let near = |(a, b): (&f64, &f64)| (a - b).abs() < 1e-6;
                assert_eq!(said.len(), want.len(), "{by}");
                let mut pairs = said.iter().flatten().zip(want.iter().flatten());
                assert!(pairs.all(near), "{by}: {said:?}");
            });
        }
    }
}

/// The cylinder r 20, 60 high, a shelf at 40 past x = 12. Short of the shelf and level with it
/// nothing is said; the top lowered by 30 leaves a ledge 10 high.
#[test]
fn a_top_lowered_past_a_shelf_leaves_a_ledge() {
    let b = less(
        &rod([0.; 3], 20., 60.),
        &[block([12., -30., 40.], [20., 60., 40.])],
    );
    let past = 400. * acos(0.6) - 12. * 16.;
    let ledge = |x: f64, y: f64| close(x, 12.) && y.abs() < 16.;
    let kept = |z: f64| PI * 400. * z + (40. - z) * past;
    moved(&b, 60., -15., kept(45.), &[], NONE);
    moved(&b, 60., -20., kept(40.), &[], NONE);
    moved(&b, 60., -20.5, kept(39.5), &[[40., 0.5]], &ledge);
    moved(&b, 60., -30., kept(30.), &[[40., 10.]], &ledge);
}

/// A hole that breaks out through the side of a hollow part: what of its floor lies in the wall
/// stands as a post.
#[test]
fn an_open_notch_leaves_its_floor() {
    let lens = |a: f64, b: f64, d: f64| {
        let k = (d * d + a * a - b * b) / (2. * d);
        let part = |r: f64, k: f64| r * r * acos(k / r) - k * (r * r - k * k).sqrt();
        part(a, k) + part(b, d - k)
    };
    let hollow = made(|cx| shell(&rod([0.; 3], 20., 60.), &[], mm(-2.4), Join::Extend, cx))
        .unwrap()
        .body;
    let b = less(&hollow, &[rod([19., 0., 40.], 2.4, 25.)]);
    let in_wall = lens(20., 2.4, 19.) - lens(17.6, 2.4, 19.);
    let cup = PI * (400. * 30. - 17.6 * 17.6 * 27.6);
    moved(
        &b,
        60.,
        -30.,
        cup + 10. * in_wall,
        &[[40., 10.]],
        &on_ring([19., 0.], 2.4),
    );
}

/// A plate 20 thick with a boss 10 high beside one 20 high. Raised past the taller one it leaves
/// that below; lowered into the plate it leaves the plate over it, and never says a word of the
/// taller boss.
#[test]
fn a_boss_beside_a_taller_one() {
    let b = plus(
        &block([0.; 3], [40., 40., 20.]),
        &[
            block([10., 15., 20.], [10.; 3]),
            block([20., 15., 20.], [10., 10., 20.]),
        ],
    );
    let beside = |x: f64, y: f64| close(x, 20.) && y > 15. && y < 25.;
    let round = on_box([10., 20.], [15., 25.]);
    let all = |z: f64| 34000. + 100. * (z - 20.);
    moved(&b, 30., 5., all(35.), &[], NONE);
    moved(&b, 30., 15., all(45.), &[[40., -5.]], &beside);
    moved(&b, 30., -5., all(25.), &[], NONE);
    moved(&b, 30., -15., all(15.), &[[20., 5.]], &|x, y| {
        round(x, y) && x < 20. - 1e-6
    });
}

/// The floor of a groove all round lies wholly under the top: it goes with what is cut, and is
/// used up. Nothing is left standing.
#[test]
fn a_face_passed_and_gone_is_used_up() {
    let ring = less(
        &rod([0., 0., 45.], 25., 5.),
        &[rod([0., 0., 40.], 15., 20.)],
    );
    let b = less(&rod([0.; 3], 20., 60.), &[ring]);
    let floor = level(&b, 45.);
    moved(&b, 60., -30., PI * 400. * 30., &[], NONE);
    let top = level(&b, 60.);
    let d = made(|cx| offset_faces(&b, &[(top, mm(-30.))], Join::Extend, cx)).unwrap();
    assert!(d.changes.faces.kept(floor).is_empty());
    let used = |w: &Warning| matches!(w.kind, WarningKind::FaceUsedUp { .. });
    assert!(
        d.report.warnings.iter().any(used),
        "{:?}",
        d.report.warnings
    );
}

/// Three steps in a row, the walls at their ends shared by all. The top one goes below both others:
/// only the step it stood beside is over its edge, and the far one is not its doing.
#[test]
fn a_far_step_is_not_said() {
    let step = |x: f64, z: f64| block([x, 0., 0.], [20., 30., z]);
    let b = plus(&step(0., 60.), &[step(20., 40.), step(40., 20.)]);
    moved(
        &b,
        60.,
        -50.,
        600. * (10. + 40. + 20.),
        &[[40., 30.]],
        &|x, y| close(x, 20.) && y > 0. && y < 30.,
    );
}

/// A post's foot rounded by 1: the pocket has the post's own footprint, and the plate is over it.
#[test]
fn a_post_with_a_rounded_foot() {
    let b = plus(
        &block([0.; 3], [40., 40., 20.]),
        &[block([15., 15., 20.], [10.; 3])],
    );
    let foot =
        |p: Point3| (p.z - 20.).abs() < 1e-9 && (p.x - 20.).abs() < 6. && (p.y - 20.).abs() < 6.;
    let edges: Vec<_> = b
        .edges()
        .filter(|e| foot(e.start().point()) && foot(e.end().point()))
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(edges.len(), 4);
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(1.)),
        section: Section::Circle,
    };
    let b = made(|cx| blend(&b, &[ask], cx))
        .unwrap()
        .done
        .body
        .compact()
        .0;
    moved(
        &b,
        30.,
        -15.,
        32000. - 500.,
        &[[20., 5.]],
        &on_box([15., 25.], [15., 25.]),
    );
}

/// A boss flush with the plate's side, the plate raised past its top: the boss's top lies in a
/// notch 5 deep.
#[test]
fn a_plate_raised_past_a_boss_at_its_side() {
    let b = plus(
        &block([0.; 3], [40., 40., 20.]),
        &[block([0., 15., 20.], [10., 10., 20.])],
    );
    moved(&b, 20., 25., 71500., &[[40., -5.]], &|x, y| {
        x > 0. && on_box([-1., 10.], [15., 25.])(x, y)
    });
}

/// A tube on a plate, its end lowered into it: a ring is cut, and the plate stands round it and as
/// a pin inside it, two faces.
#[test]
fn a_tube_leaves_the_plate_on_both_sides() {
    let tube = less(
        &rod([20., 20., 20.], 6., 10.),
        &[rod([20., 20., 20.], 3., 10.)],
    );
    let b = plus(&block([0.; 3], [40., 40., 20.]), &[tube]);
    let v = 32000. - PI * 27. * 5.;
    let [out, inner] = [6., 3.].map(|r| on_ring([20., 20.], r));
    moved(&b, 30., -15., v, &[[20., 5.], [20., 5.]], &|x, y| {
        out(x, y) || inner(x, y)
    });
}

/// The boss pushed on through the plate and out: a hole, the moved face gone, and the plate's top
/// over the place it was asked to go to.
#[test]
fn a_boss_pushed_through_its_plate() {
    let b = plus(
        &block([0.; 3], [40., 40., 20.]),
        &[block([15., 15., 20.], [10.; 3])],
    );
    moved(
        &b,
        30.,
        -32.,
        30000.,
        &[[20., 22.]],
        &on_box([15., 25.], [15., 25.]),
    );
}

/// The plate raised past the boss at its side, the boss's three walls moved out by 2 as well: the
/// notch over the boss ends at the walls as they are after the move.
#[test]
fn walls_moved_along_carry_the_edge() {
    let b = plus(
        &block([0.; 3], [40., 40., 20.]),
        &[block([0., 15., 20.], [10., 10., 20.])],
    );
    let top = level(&b, 20.);
    let mut asks = vec![(top, mm(25.))];
    asks.extend(
        b.faces()
            .filter(|f| {
                let ends = |z: f64| f.uses().any(|u| (u.start().point().z - z).abs() < 1e-9);
                let side = f.uses().all(|u| u.start().point().x.abs() < 1e-9);
                ends(20.) && ends(40.) && !side
            })
            .map(|f| (f.id(), mm(2.))),
    );
    assert_eq!(asks.len(), 4);
    let d = made(|cx| offset_faces(&b, &asks, Join::Extend, cx)).unwrap();
    let v = made(|cx| clean_volume(&d.body, cx));
    assert!((v - 71160.).abs() < 1e-5, "{v}");
    let said = left(&b, &d.body, &d.changes, &d.report.warnings, top, &|x, y| {
        x > 0. && on_box([-1., 12.], [13., 27.])(x, y)
    });
    assert!(
        said.len() == 1 && (said[0][1] + 5.).abs() < 1e-6,
        "{said:?}"
    );
}

/// A tapered boss 10 high, 6 wide at the plate and 4 at its end or 4 and 6, made with its axis up and
/// down. Pushed in by 15 its wall runs on 5 into the plate, and the plate stands round the
/// circle the boss had there, not the one its end had. The offset refuses such a wall, so the
/// finished body is made here, by a cut that takes the boss and the frustum under it whole: the
/// moved face is gone, and its old edge is read, down the cone.
#[test]
fn a_tapered_boss_leaves_the_plate_round_its_foot() {
    let plate = block([0.; 3], [40., 40., 20.]);
    for (low, high, deep) in [(6., 4., 7.), (4., 6., 3.)] {
        for up in [true, false] {
            let cone = |foot: f64, r: f64| {
                let (z, axis, radii) = if up {
                    (foot, Vec3::Z, [r, high])
                } else {
                    (30., -Vec3::Z, [high, r])
                };
                let f = Frame::new(Point3::new(20., 20., z), axis, Vec3::X).unwrap();
                made(|cx| scx_make::cone(&f, radii.map(mm), mm(30. - foot), cx))
                    .unwrap()
                    .body
            };
            let b = plus(&plate, &[cone(20., low)]);
            let top = level(&b, 30.);
            made(|cx| {
                let d = boolean(&b, &cone(15., deep), BooleanOp::Subtract, cx).unwrap();
                let cut = PI / 3. * 5. * (low * low + low * deep + deep * deep);
                assert!((clean_volume(&d.body, cx) - (32000. - cut)).abs() < 1e-5);
                assert!(d.changes.faces.kept(top).is_empty());
                let d = say_left_standing(d, &b, &[(top, Goes::Out(-15.))], cx);
                let foot = on_ring([20., 20.], low);
                let said = left(&b, &d.body, &d.changes, &d.report.warnings, top, &foot);
                assert!(
                    said.len() == 1 && close(said[0][0], 20.) && close(said[0][1], 5.),
                    "{said:?}"
                );
            });
        }
    }
}

/// A pin on the floor of a square hole the face is cut down past stays, and its top is said to stand
/// (row PF8769), alone and with a rib to the hole's wall. While the face ends over the hole's floor
/// a pin alone stands clear of it in the open hole, and nothing is said, past the pin's top too.
#[test]
fn a_pin_in_a_passed_hole_is_said() {
    let b = less(
        &block([0.; 3], [40., 40., 60.]),
        &[block([12., 12., 40.], [16., 16., 25.])],
    );
    let b = plus(&b, &[block([17., 17., 40.], [6., 6., 10.])]);
    let pin = on_box([17., 23.], [17., 23.]);
    moved(&b, 60., -5., 84520., &[], NONE);
    moved(&b, 60., -15., 71080., &[], NONE);
    moved(&b, 60., -21., 62796., &[[50., 11.]], &pin);
    moved(&b, 60., -30., 48720., &[[50., 20.]], &pin);

    let b = plus(&b, &[block([23., 19., 40.], [5., 2., 10.])]);
    let rib = on_box([22., 28.], [19., 21.]);
    let foot = |x: f64, y: f64| pin(x, y) || (x > 23. && rib(x, y));
    moved(&b, 60., -21., 62906., &[[50., 11.]], &foot);
}

/// A boss 20 high on a plate 20 thick with a hole in its top. The plate raised past the boss leaves
/// the hole open, and its floor is said to lie below where it was passed: at 25, over
/// where the plate's top was, and not at 10, under it.
#[test]
fn a_hole_in_a_passed_boss_is_said() {
    let boss = plus(
        &block([0.; 3], [40., 40., 20.]),
        &[block([12., 12., 20.], [16., 16., 20.])],
    );
    let holed = |z: f64| less(&boss, &[block([17., 17., z], [6., 6., 45. - z])]);
    let sides = on_box([17., 23.], [17., 23.]);
    moved(
        &holed(25.),
        20.,
        30.,
        80000. - 36. * 25.,
        &[[25., -25.]],
        &sides,
    );
    moved(&holed(10.), 20., 30., 80000. - 36. * 40., &[], NONE);
}
