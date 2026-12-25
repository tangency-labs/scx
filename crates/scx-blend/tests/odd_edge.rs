// Written for solidcorex. Apache-2.0.
//! A step's concave edge `K` ending on a curved wall (rows `PF7279`, `PF7525`), every other
//! edge rounded 0.5 beside it: the solid a ball of 0.5 rolled round the body with its concave
//! edges filled leaves. The volumes are that ball's, from outside the kernel: the Steiner sum
//! over the set of the ball's centres (its volume, area and mean curvature by Gauss-Legendre,
//! the same to 1e-9 at 16 and 28 points), with the crease of the two larger rounds beside `K`
//! where `K` is under 0.5, held by a sliced integral of that corner that uses no such sum.
//! The one-pass patch `K` had at the wall is up to 0.03 mm3 out with a clean check, solidcore's too
//! (bug:pin-step-edge-on-a-curved-wall-not-rolled).

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use scx_blend::{BlendAsk, BlendOptions, InsertError, RollRefusedWhy, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, VertexId};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;

use crate::sc::vol;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn made<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    with(Proofs::Prove, f)
}

fn at(o: [f64; 3], z: Vec3, x: Vec3) -> Frame {
    Frame::new(Point3::new(o[0], o[1], o[2]), z, x).unwrap()
}

fn bx(lo: [f64; 3], size: [f64; 3]) -> Brep {
    let f = at(lo, Vec3::Z, Vec3::X);
    made(|cx| scx_make::block(&f, size.map(mm), cx).unwrap().body)
}

fn joined(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    made(|cx| boolean(a, b, op, cx).unwrap().body)
}

/// The block `[-5, 5]^3` with its `+x` side `wall`.
fn walled(wall: &str) -> Brep {
    let block = || bx([-5.0; 3], [10.0; 3]);
    // a wall about `z` from -6 to 6, its radii there
    let turned = |[lo, hi]: [f64; 2]| {
        made(|cx| {
            let f = at([5.0 - f64::midpoint(lo, hi), 0.0, -6.0], Vec3::Z, Vec3::X);
            if lo > hi {
                scx_make::cone(&f, [mm(lo), mm(hi)], mm(12.0), cx)
                    .unwrap()
                    .body
            } else {
                scx_make::cylinder(&f, mm(lo), mm(12.0), cx).unwrap().body
            }
        })
    };
    let long = || bx([-5.0; 3], [20.0, 10.0, 10.0]);
    let f = |o: [f64; 3]| at(o, Vec3::Z, Vec3::X);
    let (b, side) = match wall {
        "cyl20" => (long(), turned([20.0, 20.0])),
        "cyl8" => (long(), turned([8.0, 8.0])),
        "cone" => (long(), turned([21.5, 18.5])),
        "torusz" => (
            block(),
            made(|cx| {
                scx_make::torus(&f([-15.0, 0.0, -1.0]), mm(12.0), mm(8.0), cx)
                    .unwrap()
                    .body
            }),
        ),
        "torusy" => (
            block(),
            made(|cx| {
                scx_make::torus(
                    &at([-15.0, 0.0, 0.0], Vec3::Y, Vec3::X),
                    mm(12.0),
                    mm(8.0),
                    cx,
                )
                .unwrap()
                .body
            }),
        ),
        _ => {
            let r: f64 = wall.trim_start_matches("sph").parse().unwrap();
            (
                block(),
                made(|cx| {
                    scx_make::sphere(&f([5.0 - r, 0.0, 0.0]), mm(r), cx)
                        .unwrap()
                        .body
                }),
            )
        }
    };
    joined(&b, &side, BooleanOp::Intersect)
}

/// [`walled`] less the L-step `x >= 0, y >= 1, z >= 0`.
fn step(wall: &str) -> Brep {
    let tool = bx([0.0, 1.0, 0.0], [30.0, 6.0, 6.0]);
    joined(&walled(wall), &tool, BooleanOp::Subtract)
}

/// `K` (the edge along `x` through `y = 1, z = 0`) and every other edge but seams.
fn picks(b: &Brep) -> (EdgeId, Vec<EdgeId>) {
    let on = |p: Point3| (p.y - 1.0).abs() < 1e-7 && p.z.abs() < 1e-7;
    let k: Vec<EdgeId> = b
        .edges()
        .filter(|e| e.ends().iter().all(|v| on(b.vertex(*v).unwrap().point())))
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(k.len(), 1);
    let rest = b
        .edges()
        .filter(|e| {
            let fs: Vec<_> = e.fins().map(|f| f.face).collect();
            e.id() != k[0] && fs.first() != fs.last()
        })
        .map(scx_brep::Edge::id)
        .collect();
    (k[0], rest)
}

/// How far a body may stand off its truth, mm3. A traced round's fit moves a body by its
/// tolerance over the round's strip; under `Sample` the torus's rounds are held to less. Both are
/// far under what the one-pass patch is out by, 4.6e-3 and more.
fn within(proofs: Proofs) -> f64 {
    if matches!(proofs, Proofs::Prove) {
        1e-7
    } else {
        3e-5
    }
}

/// [`step`]'s body on `wall`, `K` rounded each size and every other edge 0.5 in one call, under
/// `Sample` and `Prove`: a solid with nothing for the Full check to say, at its truth.
fn rolls(wall: &str, truths: [(f64, f64); 5]) {
    let b = step(wall);
    let (kk, rest) = picks(&b);
    let ask = |edges: Vec<EdgeId>, r: f64| BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    for (k, truth) in truths {
        let asks = [ask(rest.clone(), 0.5), ask(vec![kk], k)];
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let at = format!("{wall} K {k} {proofs:?}");
            with(proofs, |cx| {
                let done = blend_with(&b, &asks, &BlendOptions::default(), cx)
                    .unwrap_or_else(|e| panic!("{at}: {e:?}"))
                    .done
                    .body;
                let v = vol(&done);
                assert!((v - truth).abs() <= within(proofs), "{at}: {v} for {truth}");
                let found = scx_check::check(&done, cx, scx_check::Scope::Full).unwrap();
                assert!(found.is_clean(), "{at}: {found:?}");
            });
        }
    }
}

#[test]
fn a_step_s_edge_rolls_off_a_sphere_of_20() {
    rolls(
        "sph20",
        [
            (0.3, 861.737_598_538),
            (0.5, 861.907_882_283),
            (0.7, 862.164_363_023),
            (1.0, 862.708_377_970),
            (1.5, 864.037_523_163),
        ],
    );
}

#[test]
fn a_step_s_edge_rolls_off_a_sphere_of_12() {
    rolls(
        "sph12",
        [
            (0.3, 838.790_038_470),
            (0.5, 838.960_070_368),
            (0.7, 839.215_880_543),
            (1.0, 839.757_767_235),
            (1.5, 841.078_785_951),
        ],
    );
}

#[test]
fn a_step_s_edge_rolls_off_a_sphere_of_8() {
    rolls(
        "sph8",
        [
            (0.3, 805.259_304_480),
            (0.5, 805.429_061_870),
            (0.7, 805.684_067_629),
            (1.0, 806.223_322_771),
            (1.5, 807.534_118_864),
        ],
    );
}

/// At `K` 0.3 its round ends a rounding error past its own curve's knot on the wall: refused
/// under `Prove` (`EndSliver`) before a link's spine dropped such a knot (row `PF7288`).
#[test]
fn a_step_s_edge_rolls_off_a_cylinder_of_20() {
    rolls(
        "cyl20",
        [
            (0.3, 878.251_320_894),
            (0.5, 878.421_262_626),
            (0.7, 878.677_351_506),
            (1.0, 879.220_807_785),
            (1.5, 880.549_785_975),
        ],
    );
}

#[test]
fn a_step_s_edge_rolls_off_a_cylinder_of_8() {
    rolls(
        "cyl8",
        [
            (0.3, 852.709_439_638),
            (0.5, 852.878_259_693),
            (0.7, 853.132_206_478),
            (1.0, 853.669_962_304),
            (1.5, 854.980_260_615),
        ],
    );
}

#[test]
fn a_step_s_edge_rolls_off_a_cone() {
    rolls(
        "cone",
        [
            (0.3, 890.711_724_424),
            (0.5, 890.880_612_849),
            (0.7, 891.134_179_794),
            (1.0, 891.669_838_754),
            (1.5, 892.970_310_488),
        ],
    );
}

#[test]
fn a_step_s_edge_rolls_off_a_torus_about_the_step_s_upright() {
    rolls(
        "torusz",
        [
            (0.3, 834.927_144_740),
            (0.5, 835.095_071_510),
            (0.7, 835.347_427_434),
            (1.0, 835.881_109_503),
            (1.5, 837.178_448_340),
        ],
    );
}

#[test]
fn a_step_s_edge_rolls_off_a_torus_about_the_step_s_width() {
    rolls(
        "torusy",
        [
            (0.3, 835.910_864_443),
            (0.5, 836.080_035_687),
            (0.7, 836.334_378_162),
            (1.0, 836.872_686_041),
            (1.5, 838.183_098_114),
        ],
    );
}

/// The edges of `b` between points where `on` holds.
fn edges_on(b: &Brep, on: impl Fn(Point3) -> bool) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| e.ends().iter().all(|v| on(b.vertex(*v).unwrap().point())))
        .map(scx_brep::Edge::id)
        .collect()
}

/// A mixed plan (row `PF7279`): a slot 3 wide into a ball-shaped side, whose two foot edges
/// share the side's edge between them, and far from it a notch in the block's other corner whose
/// rounds are 0.5, 0.5 and 0.4, a corner of another kind. The slot's corners decide with their
/// own group whatever the notch's does and whichever is asked first. Foot rounds of 1.2 and 1.4
/// leave the shared edge 0.6 and 0.2: the rolled ball, its volume from outside the kernel (the
/// integral of the highest ball over each point of the strip) and what the notch's rounds alone
/// change. Of 1.49998 they leave 4e-5, under ten tolerances: refused at one of the slot's
/// own corners on the side, for want of room.
#[test]
fn a_slot_s_corners_decide_apart_from_a_far_corner_of_another_kind() {
    let eq = |a: f64, b: f64| (a - b).abs() < 1e-7;
    let slot = bx([0.0, -1.5, 0.0], [30.0, 3.0, 12.0]);
    let notch = bx([-7.0, -7.0, 3.0], [4.0; 3]);
    let b = joined(&walled("sph20"), &slot, BooleanOp::Subtract);
    let b = joined(&b, &notch, BooleanOp::Subtract);
    let foot = |p: Point3| eq(p.y.abs(), 1.5) && eq(p.z, 0.0);
    let feet: Vec<EdgeId> = [-1.5, 1.5]
        .iter()
        .flat_map(|&y| edges_on(&b, |p| foot(p) && eq(p.y, y)))
        .collect();
    let side = |p: Point3| p.x > 2.0 && p.z > -1e-7;
    let mut rims = edges_on(&b, |p| side(p) && foot(p));
    for y in [-1.5, 1.5] {
        rims.extend(edges_on(&b, |p| side(p) && eq(p.y, y)));
    }
    assert_eq!((feet.len(), rims.len()), (2, 3));
    let far = |p: Point3| p.x < -2.9 && p.y < -2.9 && p.z > 2.9;
    let mut half = edges_on(&b, |p| far(p) && eq(p.x, -3.0) && eq(p.y, -3.0));
    half.extend(edges_on(&b, |p| far(p) && eq(p.x, -3.0) && eq(p.z, 5.0)));
    let odd = edges_on(&b, |p| far(p) && eq(p.y, -3.0) && eq(p.z, 5.0));
    assert_eq!((half.len(), odd.len()), (2, 1));
    let ask = |edges: &[EdgeId], r: f64| BlendAsk {
        edges: edges.to_vec(),
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    let remote = [ask(&half, 0.5), ask(&odd, 0.4)];
    let corners: Vec<VertexId> = b
        .vertices()
        .filter(|v| foot(v.point()) && v.point().x > 2.0)
        .map(scx_brep::Vertex::id)
        .collect();
    assert_eq!(corners.len(), 2);
    for proofs in [Proofs::Sample, Proofs::Prove] {
        with(proofs, |cx| {
            let o = BlendOptions::default();
            let alone = blend_with(&b, &remote, &o, cx).unwrap().done.body;
            let shift = vol(&alone) - vol(&b);
            for (k, truth) in [
                (1.2, Some(888.411_870_85)),
                (1.4, Some(889.532_326_00)),
                (1.499_98, None),
            ] {
                let mut asks = remote.to_vec();
                asks.extend([ask(&rims, 0.5), ask(&feet, k)]);
                for turned in [false, true] {
                    let at = format!("K {k} {proofs:?} turned {turned}");
                    match (blend_with(&b, &asks, &o, cx), truth) {
                        (Ok(d), Some(truth)) => {
                            // the notch takes a cube of 2 off the block
                            let (v, want) = (vol(&d.done.body), truth - 8.0 + shift);
                            assert!((v - want).abs() <= within(proofs), "{at}: {v} for {want}");
                            let found =
                                scx_check::check(&d.done.body, cx, scx_check::Scope::Full).unwrap();
                            assert!(found.is_clean(), "{at}: {found:?}");
                        }
                        (
                            Err(InsertError::RollRefused {
                                vertex,
                                why: RollRefusedWhy::NoRoom,
                            }),
                            None,
                        ) => assert!(corners.contains(&vertex), "{at}: {vertex:?}"),
                        (got, _) => panic!("{at}: {:?}", got.map(|d| vol(&d.done.body))),
                    }
                    asks.reverse();
                }
            }
        });
    }
}
