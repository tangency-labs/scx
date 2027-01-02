// Written for solidcorex. Apache-2.0.
//! A cap moved in until next to nothing is left of two bevels that meet on it (row PF11477). A block
//! has a bevel along the cap's top edge and one along its side edge, so they share the ridge that runs
//! from the cap to the block's far corner. Moved in to `left` short of where both end, the cap keeps a
//! strip of each, and the top one's own end is an edge longer than `left` by the bevel's slope. At the section
//! tolerance, twice the resolution, that edge was read as closed. What is left stays from the
//! resolution on (Brett's D190); the volume tells nothing of it, so the faces, edges and corners are
//! counted. The start has 8 faces and 17 edges, 11 corners: three edges at each but the ridge's far end, where
//! four meet. No corner reaches another before the cap is where the bevels end, so that is what
//! each such step has too.
#![allow(clippy::unwrap_used, clippy::panic)]

use scx_blend::{BlendAsk, BlendOptions, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_local::Motion;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::Join;
use scx_surface::{Plane, Surface, blend::Section};

use crate::in_plane as direct;
use crate::in_plane::offset_faces;

fn with<R>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let (doc, set) = (Document::default(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &set, &mut scratch, &stop, &NoTrace))
}

/// A slab of 200 whose bottom is the plane through `at` with the normal `n`.
fn slab(at: Point3, n: Vec3, cx: &mut Cx<'_>) -> Brep {
    let x = n.cross(Vec3::X).normalized().unwrap().as_vec();
    let corner = at - x * 100.0 - n.cross(x) * 100.0;
    let frame = Frame::new(corner, n, x).unwrap();
    scx_make::block(&frame, [Length::from_mm(200.0); 3], cx)
        .unwrap()
        .body
}

/// A block of 20 about the origin, bevelled along its edges at x = 10, z = 10 and at x = 10, y = 10: `a` along x and
/// `b` on the cap at x = 10; placed by `map`.
fn bevelled(a: f64, b: f64, map: &Affine, cx: &mut Cx<'_>) -> Brep {
    let at = Frame::new(Point3::new(-10.0, -10.0, -10.0), Vec3::Z, Vec3::X).unwrap();
    let mut body = scx_make::block(&at, [Length::from_mm(20.0); 3], cx)
        .unwrap()
        .body;
    let long = fmath::hypot(a, b);
    let (up, side) = (Vec3::new(b, 0.0, a), Vec3::new(b, a, 0.0));
    let rails = [
        (Point3::new(10.0 - a, 0.0, 10.0), up),
        (Point3::new(10.0 - a, 10.0, 0.0), side),
    ];
    for (rail, n) in rails {
        let tool = slab(rail, n * (1.0 / long), cx);
        body = boolean(&body, &tool, BooleanOp::Subtract, cx).unwrap().body;
    }
    placed(&body.compact().0, map)
}

fn boxed(lo: [f64; 3], size: [f64; 3], cx: &mut Cx<'_>) -> Brep {
    let at = Point3::new(lo[0], lo[1], lo[2]);
    let at = Frame::new(at, Vec3::Z, Vec3::X).unwrap();
    let made = scx_make::block(&at, size.map(Length::from_mm), cx);
    made.unwrap().body
}

/// The block of 20 with its back half 2 higher and one bevel over both heights, `a` along x on 1 down the cap.
fn stepped(a: f64, cx: &mut Cx<'_>) -> Brep {
    let whole = boxed([-10.0; 3], [20.0, 20.0, 22.0], cx);
    let front = boxed([-20.0, -20.0, 10.0], [40.0, 20.0, 10.0], cx);
    let step = boolean(&whole, &front, BooleanOp::Subtract, cx)
        .unwrap()
        .body;
    let n = Vec3::new(1.0, 0.0, a) * (1.0 / fmath::hypot(1.0, a));
    let tool = slab(Point3::new(10.0 - a, 0.0, 10.0), n, cx);
    let made = boolean(&step, &tool, BooleanOp::Subtract, cx).unwrap();
    made.body.compact().0
}

fn placed(body: &Brep, map: &Affine) -> Brep {
    let (mut draft, doc) = (body.clone().into_draft(), Document::default());
    draft.transform(map, &doc).unwrap();
    draft.finish(&doc).map_err(|u| u.cause).unwrap().0
}

fn cap(body: &Brep, map: &Affine) -> FaceId {
    let out = map.apply_vec(Vec3::X);
    let is = |f: &scx_brep::Face<'_>| {
        f.outward_flat()
            .is_some_and(|(_, n)| n.dot(out) > 0.999_999)
    };
    body.faces().find(is).unwrap().id()
}

/// The block up to `left` past where the bevels end: each cross-section there is a square of `20 - x b / a`.
fn by_hand(a: f64, b: f64, left: f64) -> f64 {
    let (k, over) = (b / a, left.min(a));
    400.0 * (20.0 - a) + 400.0 * over - 20.0 * k * over * over + k * k * over * over * over / 3.0
}

fn counts(b: &Brep) -> [usize; 3] {
    [b.faces().count(), b.edges().count(), b.vertices().count()]
}

/// A clean solid of `volume`, and its counts.
fn held(b: &Brep, volume: f64, within: f64, what: &str) -> [usize; 3] {
    with(Proofs::Prove, |cx| {
        let check = scx_check::check(b, cx, scx_check::Scope::Full).unwrap();
        assert!(check.is_clean(), "{what}: {check:?}");
    });
    let accuracy = scx_mass::RelAccuracy::new(1e-12).unwrap();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mass = scx_mass::volume(b, accuracy, &mut scratch, &mut Budget::unlimited(), &stop);
    let is = mass.unwrap().value;
    assert!((is - volume).abs() < within, "{what}: {is} for {volume}");
    counts(b)
}

const WITH_BEVELS: [usize; 3] = [8, 17, 11];
const BLOCK: [usize; 3] = [6, 12, 8];

/// Home, turned, and turned far out, with how near the volume is asked there.
fn places() -> [(Affine, f64); 3] {
    let turn = Affine::rotation(Point3::ORIGIN, Vec3::new(0.3, -0.5, 1.1), 1.234).unwrap();
    let far = Affine::from_axes(
        turn.x_axis(),
        turn.y_axis(),
        turn.z_axis(),
        Point3::new(1e5, -0.7e5, 0.4e5),
    );
    [(Affine::IDENTITY, 1e-8), (turn, 1e-8), (far, 1e-6)]
}

#[test]
fn what_is_left_of_two_bevels_stays_from_the_resolution_on() {
    for (a, b) in [(1.0, 1.0), (3.0, 1.0), (1.0, 3.0), (0.2, 0.2)] {
        for (i, (map, within)) in places().iter().enumerate() {
            let body = with(Proofs::Prove, |cx| bevelled(a, b, map, cx));
            assert_eq!(counts(&body), WITH_BEVELS);
            for (left, stays) in [
                (1e-6, false),
                (1e-5, true),
                (1.1e-5, true),
                (1.4e-5, true),
                (1.9e-5, true),
                (2e-5, true),
            ] {
                let what = format!("{a} by {b}, place {i}, {left}");
                let by = Motion::Offset(Length::from_mm(left - a));
                let made = with(Proofs::Prove, |cx| {
                    direct::move_faces(&body, &[cap(&body, map)], by, cx).unwrap()
                });
                let has = held(&made.body, by_hand(a, b, left), *within, &what);
                assert_eq!(has, if stays { WITH_BEVELS } else { BLOCK }, "{what}");
            }
        }
    }
}

/// From there the cap goes on past the strips, which are gone then, and back out, where the bevels are
/// whole again. Back out at home only: turned, the Boolean refuses to grow a body whose edge is exactly
/// the resolution long (PF11786's rule for what counts as one place).
#[test]
fn a_cap_goes_on_and_back_from_what_is_left() {
    for (a, b) in [(1.0, 1.0), (3.0, 1.0)] {
        for (i, (map, within)) in places().iter().enumerate() {
            let step = |body: &Brep, by: f64| {
                let by = Motion::Offset(Length::from_mm(by));
                with(Proofs::Prove, |cx| {
                    direct::move_faces(body, &[cap(body, map)], by, cx)
                        .unwrap()
                        .body
                })
            };
            let left = 1e-5;
            let body = with(Proofs::Prove, |cx| bevelled(a, b, map, cx));
            let short = step(&body, left - a);
            let what = format!("{a} by {b}, place {i}");
            let on = step(&short, -0.1);
            let volume = 400.0 * (20.0 - a + left - 0.1);
            assert_eq!(held(&on, volume, *within, &what), BLOCK, "{what}, on");
            if i > 0 {
                continue;
            }
            let back = step(&short, a - left);
            let whole = held(&back, by_hand(a, b, a), *within, &what);
            assert_eq!(whole, WITH_BEVELS, "{what}, back");
        }
    }
}

/// The bevel on the side runs in twice as far, so the two meet at (9, 7, 10) and not on the block's corner, and the
/// cap leans by `lean`: 1e-5 past that place at y = 0. The strip the top bevel keeps runs out toward it, to 3e-6
/// along x and 0.95e-5 in the bevel at 1e-6. There it is thinner than the resolution and ends in that corner,
/// though the ridge left of it, 1.3e-5, is longer. At 9e-7 it is 1.17e-5 wide, and the ridge stays.
#[test]
fn a_strip_that_runs_out_ends_in_the_corner_that_stood_still() {
    let same = Affine::IDENTITY;
    for (lean, want) in [
        (9e-7, [8, 18, 12]),
        (1e-6, WITH_BEVELS),
        (1.1e-6, WITH_BEVELS),
    ] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let made = with(proofs, |cx| {
                let at = Frame::new(Point3::new(-10.0, -10.0, -10.0), Vec3::Z, Vec3::X).unwrap();
                let made = scx_make::block(&at, [Length::from_mm(20.0); 3], cx);
                let mut body = made.unwrap().body;
                for (rail, n) in [
                    (Point3::new(9.0, 0.0, 10.0), Vec3::new(3.0, 0.0, 1.0)),
                    (Point3::new(8.0, 10.0, 0.0), Vec3::new(3.0, 1.0, 0.0)),
                ] {
                    let tool = slab(rail, n * (1.0 / fmath::hypot(3.0, 1.0)), cx);
                    body = boolean(&body, &tool, BooleanOp::Subtract, cx).unwrap().body;
                }
                let n = Vec3::new(1.0, lean, 0.0).normalized().unwrap().as_vec();
                let on = Frame::new(Point3::new(9.000_01, 0.0, 0.0), n, Vec3::Z).unwrap();
                let to = [(cap(&body, &same), Surface::Plane(Plane::new(on)))];
                let made = direct::replace_faces(&body, &to, cx);
                made.unwrap_or_else(|e| panic!("{lean}: {e}")).body
            });
            // Up to x = 9: 18 of 400, and 1 of 20 by 20 to 17. Past it 20 high, over y from -10 to 7, and
            // `1e-5 - lean y` thick.
            let volume = 7570.0 + 20.0 * (17.0 * 1e-5 + lean * 25.5);
            assert_eq!(
                held(&made, volume, 1e-8, &format!("{lean}")),
                want,
                "{lean}"
            );
            for v in made.vertices() {
                for f in v.edges().flat_map(|e| e.fins().map(|f| f.face)) {
                    let (p, n) = made.face(f).unwrap().outward_flat().unwrap();
                    assert!((v.point() - p).dot(n).abs() < 1e-5, "{lean}: {:?}", v.id());
                }
            }
        }
    }
}

/// A block with a step up of 2 on its back half and one bevel over both heights: the cap's top edge runs along the
/// step's tread. The cap in to `left` short of where the bevel meets the tread, and then 0.1 on: the edge between
/// tread and bevel goes. Turned in space and back, the tread and the cap are square but for a rounding, and the
/// line of the two ran along the bevel to a corner 1e15 away.
#[test]
fn a_cap_passes_a_bevel_s_edge_on_a_tread_turned_and_back() {
    let turn = Affine::rotation(Point3::ORIGIN, Vec3::new(0.3, -0.5, 1.1), 1.234).unwrap();
    let body = with(Proofs::Prove, |cx| stepped(1.0, cx));
    let body = placed(&placed(&body, &turn), &turn.inverse().unwrap());
    let same = Affine::IDENTITY;
    for left in [1e-5, 1.1e-5, 1.5e-5, 3e-5, 1e-4, 1e-3] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let step = |body: &Brep, by: f64| {
                let asks = [(cap(body, &same), Length::from_mm(by))];
                let made = with(proofs, |cx| offset_faces(body, &asks, Join::Extend, cx));
                made.unwrap_or_else(|e| panic!("{left}: {e}")).body
            };
            let on = step(&step(&body, left - 1.0), -0.1);
            // The front is 20 high, the back 22 up to x = 7 and `29 - x` from there.
            let past = 1.9 + left;
            let back = 17.0 * 22.0 + 22.0 * past - past * past / 2.0;
            let volume = 200.0 * (18.9 + left) + 10.0 * back;
            assert_eq!(held(&on, volume, 1e-8, &format!("{left}")), [9, 21, 14]);
        }
    }
}

/// Review 1390E: the cap's new plane given by a point 1e5 off along it is the same plane, and makes the same body, on
/// the block with two bevels.
#[test]
fn where_on_its_plane_the_target_is_given_does_not_matter() {
    let same = Affine::IDENTITY;
    let two = with(Proofs::Prove, |cx| bevelled(1.0, 1.0, &same, cx));
    for left in [1e-5, 1.5e-5, 1e-3] {
        for at in [[0.0, 0.0], [1e5, 0.0], [0.0, -1e5], [7e4, 7e4]] {
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let at = Point3::new(9.0 + left, at[0], at[1]);
                let on = Plane::new(Frame::new(at, Vec3::X, Vec3::Y).unwrap());
                let to = [(cap(&two, &same), Surface::Plane(on))];
                let made = with(proofs, |cx| direct::replace_faces(&two, &to, cx));
                let made = made.unwrap_or_else(|e| panic!("{left}, {at:?}: {e}")).body;
                let what = format!("{left}, {at:?}");
                assert_eq!(
                    held(&made, by_hand(1.0, 1.0, left), 1e-8, &what),
                    WITH_BEVELS
                );
            }
        }
    }
}

/// Review 1390E: the stepped block's cap in to 1e-5 before the bevel's end and leaning over z by a hair, either way.
/// By hand: each half's section over x is its height, less `1 / a` a millimetre from where the bevel starts on it.
/// The lean turns the cap about its middle and takes `lean` times the first moment in z of the cap's section,
/// under 1e-5 here at 1e-9 (20 wide, to z = 10 both sides but for the bevel's hair).
#[test]
fn a_cap_leaning_by_a_hair_over_a_step_and_its_bevel() {
    let left = 1e-5;
    for a in [1.0, 3.0] {
        let body = with(Proofs::Prove, |cx| stepped(a, cx));
        for lean in [1e-12, 1e-9, -1e-12, -1e-9] {
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let n = Vec3::new(1.0, 0.0, lean).normalized().unwrap().as_vec();
                let on = Frame::new(Point3::new(10.0 - a + left, 0.0, 0.0), n, Vec3::Y).unwrap();
                let to = [(
                    cap(&body, &Affine::IDENTITY),
                    Surface::Plane(Plane::new(on)),
                )];
                let made = with(proofs, |cx| direct::replace_faces(&body, &to, cx));
                let what = format!("{a} by 1, {lean}");
                let made = made.unwrap_or_else(|e| panic!("{what}: {e}")).body;
                let long = 20.0 - a + left;
                let below = |over: f64| over * over / (2.0 * a);
                let volume = 10.0 * (20.0 * long - below(left))
                    + 10.0 * (22.0 * long - below(2.0 * a + left));
                assert_eq!(held(&made, volume, 1e-8, &what), [9, 21, 14], "{what}");
            }
        }
    }
}

/// Review 1390E: a post on the block's top ends at x = 8.8, short of a bevel 1 by 1. Cap and bevel go in together by
/// 1 less 1e-5, and the bevel runs in under the post, to x = 7.586. What the bevel sweeps ends on the post's
/// foot (row PF8580), so the post stays as it is over the bevel: 8.8 by 2 by 4 over the top.
#[test]
fn a_cap_and_its_bevel_run_in_under_a_post() {
    let by = 1.0 - 1e-5;
    let n = Vec3::new(1.0, 0.0, 1.0) * core::f64::consts::FRAC_1_SQRT_2;
    let body = with(Proofs::Prove, |cx| {
        let block = boxed([-10.0; 3], [20.0; 3], cx);
        let post = boxed([0.0, -3.0, 5.0], [8.8, 2.0, 9.0], cx);
        let both = boolean(&block, &post, BooleanOp::Union, cx).unwrap().body;
        let tool = slab(Point3::new(9.0, 0.0, 10.0), n, cx);
        let clear = boxed([8.9, -20.0, -20.0], [20.0, 40.0, 40.0], cx);
        let tool = boolean(&tool, &clear, BooleanOp::Intersect, cx)
            .unwrap()
            .body;
        let made = boolean(&both, &tool, BooleanOp::Subtract, cx).unwrap();
        made.body.compact().0
    });
    let bevel = body
        .faces()
        .find(|f| f.outward_flat().is_some_and(|(_, m)| m.dot(n) > 0.999_999));
    // The post's end faces the same way as the cap.
    let cap = body.faces().find(|f| {
        f.outward_flat()
            .is_some_and(|(p, m)| p.x > 9.9 && m.x > 0.999_999)
    });
    let (cap, bevel) = (cap.unwrap().id(), bevel.unwrap().id());
    let ways = [Proofs::Prove, Proofs::Sample].map(|p| [(p, [cap, bevel]), (p, [bevel, cap])]);
    for (proofs, ids) in ways.into_iter().flatten() {
        let made = with(proofs, |cx| {
            let by = Motion::Offset(Length::from_mm(-by));
            direct::move_faces(&body, &ids, by, cx).unwrap().body
        });
        let run = 1.0 - by + by * core::f64::consts::SQRT_2;
        let volume = 400.0 * (20.0 - by) - 10.0 * run * run + 70.4;
        assert_eq!(held(&made, volume, 1e-8, "under a post"), [13, 31, 20]);
    }
}

/// A block with a round of 3 along its edge at y = 10, z = 10 and a bevel along the cap's top edge, the cap and the
/// bevel moved in together by the bevel's length less 1e-5. The cap alone would leave a hair of the bevel, and the
/// space the bevel sweeps from there is not the one it sweeps with the cap.
#[test]
fn a_cap_and_its_bevel_move_together_past_the_hair_the_cap_alone_leaves() {
    let (b, r) = (1.0, 3.0);
    for a in [1.0, 3.0] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let long = fmath::hypot(a, b);
            let n = Vec3::new(b, 0.0, a) * (1.0 / long);
            let body = with(Proofs::Prove, |cx| {
                let at = Frame::new(Point3::new(-10.0, -10.0, -10.0), Vec3::Z, Vec3::X).unwrap();
                let made = scx_make::block(&at, [Length::from_mm(20.0); 3], cx);
                let block = made.unwrap().body;
                let on = |p: Point3| p.y > 9.9 && p.z > 9.9;
                let along = |e: &scx_brep::Edge<'_>| on(e.start().point()) && on(e.end().point());
                let ask = BlendAsk {
                    edges: vec![block.edges().find(along).unwrap().id()],
                    size: Size::Radius(Length::from_mm(r)),
                    section: Section::Circle,
                };
                let round = blend_with(&block, &[ask], &BlendOptions::default(), cx).unwrap();
                let tool = slab(Point3::new(10.0 - a, 0.0, 10.0), n, cx);
                let made = boolean(&round.done.body, &tool, BooleanOp::Subtract, cx);
                made.unwrap().body
            });
            let bevel = body
                .faces()
                .find(|f| f.outward_flat().is_some_and(|(_, m)| m.dot(n) > 0.999_999));
            let ids = [cap(&body, &Affine::IDENTITY), bevel.unwrap().id()];
            let by = a - 1e-5;
            let made = with(proofs, |cx| {
                let by = Motion::Offset(Length::from_mm(-by));
                direct::move_faces(&body, &ids, by, cx).unwrap().body
            });
            // Whole up to `from`, where the bevel now starts; then the top sinks by `b / a` a millimetre over `run`.
            // What the round takes off below a top sunk by `s` is `r w - int_0^w sqrt(r^2 - u^2) du`,
            // `w = r - s`, and `taken` is its integral over `w`.
            let from = 10.0 - a - by * long / b;
            let run = 10.0 - a + 1e-5 - from;
            let sunk = run * b / a;
            let taken = |w: f64| {
                let h = (r * r - w * w).max(0.0).sqrt();
                r * w * w / 2.0 + h * h * h / 6.0 - r * r / 2.0 * (w * fmath::asin(w / r) + h)
            };
            let whole = 400.0 - r * r * (1.0 - core::f64::consts::FRAC_PI_4);
            let volume = (from + 10.0) * whole + 400.0 * run
                - 10.0 * sunk * run
                - a / b * (taken(r) - taken((r - sunk).max(0.0)));
            assert_eq!(held(&made, volume, 1e-8, &format!("{a}")), [8, 18, 12]);
        }
    }
}
