// Written for solidcorex. Apache-2.0.
//! Row `PF6003`: the rims of a slit beside a thin wall chamfered past the wall's thickness, on
//! a body all of whose faces are nets (the case lab's `slit_in_block` `run_on_nurbs`, geometry
//! promotion disabled). Each chamfer's sheet is traced on the nets carried past their faces and
//! closed to a region of its own; the regions, proved apart, are taken from the body.
//!
//! The block is 60 x 20 x 10, the slit 3 wide and 4 deep along `x` with its near rim 2 from the
//! side face `y = 0`. A chamfer 3 takes a right triangle of area 9/2 off the far rim; off the
//! near one the same less the triangle of legs 1 that stands past the side face, 4.
//!
//! The whole rim of a pocket beside the thin wall (#1085) turns at its corners: there the regions
//! of two chamfers meet on the plane that halves the turn.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_blend::{BlendAsk, Blended, Chamfer, InsertError, Size, blend};
use scx_bodyq::{nurbs_twin, nurbs_twin_of};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::Scope;
use scx_make::loft::{Loft, LoftRules, Section as Profile, loft};
use scx_make::{Span, extrude};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

const LONG: f64 = 60.0;
const HIGH: f64 = 10.0;
/// The slit's rims.
const RIMS: [f64; 2] = [2.0, 5.0];

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// `f` under `proofs`, geometry promotion disabled as the case lab runs a twin.
fn within<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new()
        .with_proofs(proofs)
        .with_geometry_promotion_disabled(true);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The block between `lo` and `hi`.
fn block(lo: [f64; 3], hi: [f64; 3]) -> Brep {
    let [x, y, z] = lo;
    let at = Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap();
    let size = [mm(hi[0] - x), mm(hi[1] - y), mm(hi[2] - z)];
    made::block(&at, size, &Document::default()).unwrap().body
}

fn combine(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    within(Proofs::Prove, |cx| boolean(a, b, op, cx))
        .unwrap()
        .body
}

/// The block with its slit, its faces the kinds they are built as.
fn slit() -> Brep {
    combine(
        &block([0.0; 3], [LONG, 20.0, HIGH]),
        &block([-1.0, 2.0, 6.0], [LONG + 1.0, 5.0, 11.0]),
        BooleanOp::Subtract,
    )
}

fn all_nets(body: &Brep) -> Brep {
    let twin = nurbs_twin(body, &[]).unwrap().body;
    assert!(
        twin.faces()
            .all(|f| matches!(f.surface(), Surface::Nurbs(_)))
    );
    twin
}

/// The top edge along `x` at `y`.
fn rim(body: &Brep, y: f64) -> EdgeId {
    let found: Vec<EdgeId> = body
        .edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                [interval.min(), interval.max()].into_iter().all(|t| {
                    let q = curve.point(t);
                    (q.y - y).abs() < 1e-9 && (q.z - HIGH).abs() < 1e-9
                })
            }
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect();
    let [e] = *found.as_slice() else {
        panic!("{found:?}");
    };
    e
}

fn chamfered(body: &Brep, rims: &[f64], d: f64, proofs: Proofs) -> Result<Blended, InsertError> {
    let ask = BlendAsk {
        edges: rims.iter().map(|y| rim(body, *y)).collect(),
        size: Size::Chamfer(Chamfer::Equal(mm(d))),
        section: Section::Chord,
    };
    within(proofs, |cx| blend(body, &[ask], cx))
}

/// `got` is clean under a full check, proved whole under Prove, with `faces` faces and the
/// volume `want`.
fn holds(got: &Brep, faces: usize, want: f64, proofs: Proofs, name: &str) {
    let report = within(proofs, |cx| scx_check::check(got, cx, Scope::Full)).unwrap();
    assert!(report.is_clean(), "{name}: {report:?}");
    assert!(
        proofs != Proofs::Prove || report.unchecked.is_empty(),
        "{name}: {:?}",
        report.unchecked
    );
    assert_eq!(got.faces().count(), faces, "{name}");
    let v = volume(
        got,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    assert!((v - want).abs() <= 1e-6, "{name}: {v}, want {want}");
}

/// `body` with `rims` chamfered `d` is clean under a full check, has `faces` faces, a face
/// made along each rim, and the volume `want`, in both modes.
fn chamfers_to(body: &Brep, rims: &[f64], d: f64, faces: usize, want: f64) {
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let name = format!("rims {rims:?} by {d} {proofs:?}");
        let built = chamfered(body, rims, d, proofs).unwrap_or_else(|e| panic!("{name}: {e:?}"));
        for y in rims {
            let e = rim(body, *y);
            assert_eq!(
                built.made.iter().filter(|m| m.edge() == e).count(),
                1,
                "{name}: along {y}"
            );
        }
        holds(&built.done.body, faces, want, proofs, &name);
    }
}

#[test]
fn both_rims_of_a_slit_are_chamfered_past_its_thin_wall_on_nets() {
    chamfers_to(&all_nets(&slit()), &RIMS, 3.0, 11, 10_770.0);
}

#[test]
fn either_rim_of_a_slit_is_chamfered_alone_on_nets() {
    let body = all_nets(&slit());
    chamfers_to(&body, &[RIMS[0]], 3.0, 10, 11_040.0);
    chamfers_to(&body, &[RIMS[1]], 3.0, 11, 11_010.0);
}

/// Simpson's rule for `f` over `[a, b]`.
fn simpson(a: f64, b: f64, f: impl Fn(f64) -> f64) -> f64 {
    let n = 2_000;
    let h = (b - a) / f64::from(n);
    let sum: f64 = (0..=n)
        .map(|i| {
            let w = if i == 0 || i == n {
                1.0
            } else if i % 2 == 1 {
                4.0
            } else {
                2.0
            };
            w * f(a + h * f64::from(i))
        })
        .sum();
    sum * h / 3.0
}

/// A cylinder of radius `r` along `dir` from `at`, `long` long.
fn rod(at: Point3, dir: Vec3, r: f64, long: f64) -> Brep {
    let x = if dir.x.abs() < 0.5 { Vec3::X } else { Vec3::Y };
    let f = Frame::new(at, dir, x).unwrap();
    made::cylinder(&f, mm(r), mm(long), &Document::default())
        .unwrap()
        .body
}

/// The slit's block with its end face at `x = 60` hollow, a cylinder of radius 100 about the
/// axis `x = 159.5, z = 0` along `y`, less `pocket`.
fn hollow_ended(pocket: &Brep) -> Brep {
    let body = combine(
        &block([0.0; 3], [LONG + 5.0, 20.0, HIGH]),
        &rod(Point3::new(159.5, -1.0, 0.0), Vec3::Y, 100.0, 22.0),
        BooleanOp::Subtract,
    );
    all_nets(&combine(&body, pocket, BooleanOp::Subtract))
}

/// An end face that is no plane cuts both regions. By levels: at height `z` the body runs along
/// `x` to the hollow end, and across `y` over what the slit and the chamfers leave.
#[test]
fn both_rims_are_chamfered_onto_a_hollow_end() {
    let body = hollow_ended(&block([-1.0, 2.0, 6.0], [LONG + 1.0, 5.0, 11.0]));
    let end = |z: f64| 159.5 - (1e4 - z * z).sqrt();
    // the chamfers' depth at the level, and the lip and the far side they leave
    let deep = |z: f64| (z - 7.0).max(0.0);
    let left = |z: f64| (2.0 - deep(z)).max(0.0) + 15.0 - deep(z);
    let want = simpson(0.0, 6.0, |z| 20.0 * end(z))
        + [6.0, 7.0, 9.0, HIGH]
            .windows(2)
            .map(|k| simpson(k[0], k[1], |z| end(z) * left(z)))
            .sum::<f64>();
    chamfers_to(&body, &RIMS, 3.0, 11, want);
}

/// The slit's far wall bends in the section (a cylinder of radius 20 along `x` through its rim
/// and its foot): the foot there stands the 3 asked along the wall's arc (row `PF9050`). Refused
/// before, when the trace took one ball's feet, 46 mm3 too little off.
#[test]
fn a_chamfer_whose_net_wall_bends_across_the_rim_keeps_its_distances() {
    let (rho, chord) = (20.0_f64, 2.0_f64);
    // the wall's axis, level with the slit's middle
    let yc = 5.0 - (rho * rho - chord * chord).sqrt();
    let pocket = combine(
        &block([-1.0, 2.0, 6.0], [LONG + 1.0, 6.0, 11.0]),
        &rod(Point3::new(-2.0, yc, 8.0), Vec3::X, rho, LONG + 4.0),
        BooleanOp::Intersect,
    );
    let body = hollow_ended(&pocket);
    let end = |z: f64| 159.5 - (1e4 - z * z).sqrt();
    let wall = |z: f64| yc + (rho * rho - (z - 8.0) * (z - 8.0)).sqrt();
    // 3 down the wall's arc from the rim, and the line from there to 3 along the top
    let turn = fmath::atan2(chord, 5.0 - yc) - 3.0 / rho;
    let foot = [yc + rho * fmath::cos(turn), 8.0 + rho * fmath::sin(turn)];
    let cut = |z: f64| foot[0] + (8.0 - foot[0]) * (z - foot[1]) / (HIGH - foot[1]);
    let lip = |z: f64| (2.0 - (z - 7.0).max(0.0)).max(0.0);
    let far = |z: f64| 20.0 - if z < foot[1] { wall(z) } else { cut(z) };
    let mut levels = [6.0, 7.0, foot[1], 9.0, HIGH];
    levels.sort_by(f64::total_cmp);
    let want = simpson(0.0, 6.0, |z| 20.0 * end(z))
        + levels
            .windows(2)
            .map(|k| simpson(k[0], k[1], |z| end(z) * (lip(z) + far(z))))
            .sum::<f64>();
    chamfers_to(&body, &RIMS, 3.0, 11, want);
}

/// What stands on the end face where a region runs on past it is not cut: the region is cut back
/// by the end face's own plane (row `PF7157`; refused before it). The boss, 2 by 1.5 by 1.5, stands
/// whole beside the chamfered rims, as one clear of both regions does.
#[test]
fn a_boss_on_the_end_face_in_a_regions_way_stands() {
    let with =
        |lo: [f64; 3], hi: [f64; 3]| all_nets(&combine(&slit(), &block(lo, hi), BooleanOp::Union));
    let beside = with([LONG, 5.5, 7.5], [LONG + 2.0, 7.0, 9.0]);
    chamfers_to(&beside, &RIMS, 3.0, 17, 10_770.0 + 4.5);
    let clear = with([LONG, 12.0, 4.0], [LONG + 2.0, 15.0, 6.0]);
    chamfers_to(&clear, &RIMS, 3.0, 16, 10_770.0 + 12.0);
}

/// The lip's two top edges chamfered 1.5 and 2.5 on a lip 2 wide: the regions meet, so neither is
/// made as if the other were not there. Refused.
#[test]
fn chamfers_whose_regions_meet_on_nets_are_refused() {
    let body = all_nets(&slit());
    for proofs in [Proofs::Sample, Proofs::Prove] {
        for d in [1.5, 2.5] {
            let got = chamfered(&body, &[0.0, RIMS[0]], d, proofs);
            assert!(
                got.is_err(),
                "{proofs:?} {d}: {:?}",
                got.map(|b| b.done.body.faces().count())
            );
        }
    }
}

/// The near rim chamfered 3 with the block's bottom edge under it (`y = 0`, `z = 0`), at
/// another size. The two cuts are apart: the rim's lies past `y + z = 9`, the bottom's before
/// `y + z = d`.
#[test]
fn a_rim_is_chamfered_with_another_edge_at_another_size() {
    let body = all_nets(&slit());
    let bottom: Vec<EdgeId> = body
        .edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                [interval.min(), interval.max()].into_iter().all(|t| {
                    let q = curve.point(t);
                    q.y.abs() < 1e-9 && q.z.abs() < 1e-9
                })
            }
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(bottom.len(), 1);
    let near = rim(&body, RIMS[0]);
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let both = |d: f64| {
            let ask = |edges: Vec<EdgeId>, d: f64| BlendAsk {
                edges,
                size: Size::Chamfer(Chamfer::Equal(mm(d))),
                section: Section::Chord,
            };
            let asks = [ask(vec![near], 3.0), ask(bottom.clone(), d)];
            within(proofs, |cx| blend(&body, &asks, cx))
        };
        for d in [6.5, 7.5] {
            let name = format!("{proofs:?} {d}");
            let got = both(d).unwrap_or_else(|e| panic!("{name}: {e:?}"));
            holds(&got.done.body, 11, 11_040.0 - 30.0 * d * d, proofs, &name);
        }
    }
}

/// A rail that leaves the edge's face past its planar end face runs out at that face, as on
/// planes, and is not made a region of its own: a slab 1 thick standing off a plate 1 thick,
/// their fronts one face, a net. The slab's lower front edge is chamfered 0.5; the rail on the
/// front runs on over the plate and off its far side, past the plate's face the edge ends on.
#[test]
fn a_rail_that_leaves_past_a_flat_end_face_beside_a_net_runs_out_there() {
    let body = combine(
        &block([-1.0, 0.0, 0.0], [0.0, 5.0, 15.0]),
        &block([0.0, 0.0, 9.0], [50.0, 5.0, 10.0]),
        BooleanOp::Union,
    );
    let e = body
        .edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let q = curve.point(interval.mid());
                (q - Point3::new(25.0, 0.0, 9.0)).length() < 1e-9
            }
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .unwrap();
    let sides: Vec<_> = body.edge(e).unwrap().fins().map(|f| f.face).collect();
    let front: Vec<_> = sides
        .into_iter()
        .filter(|f| body.face(*f).unwrap().uses().count() > 4)
        .collect();
    assert_eq!(front.len(), 1);
    let body = nurbs_twin_of(&body, &front).unwrap().body;
    let faces = body.faces().count();
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let ask = BlendAsk {
            edges: vec![e],
            size: Size::Chamfer(Chamfer::Equal(mm(0.5))),
            section: Section::Chord,
        };
        let got = within(proofs, |cx| blend(&body, &[ask], cx));
        let got = got.unwrap_or_else(|e| panic!("{proofs:?}: {e:?}"));
        // the plate 75, the slab 250, less 50 of a right triangle of legs 0.5
        holds(
            &got.done.body,
            faces + 1,
            325.0 - 6.25,
            proofs,
            "beside a net",
        );
    }
}

/// The rim at `RIMS[k]` chamfered `top` along the top face and `wall` down the slit's wall.
fn two_distances(body: &Brep, k: usize, top: f64, wall: f64) -> BlendAsk {
    let e = rim(body, RIMS[k]);
    let up = body
        .edge(e)
        .unwrap()
        .fins()
        .map(|f| f.face)
        .find(|f| {
            let face = body.face(*f).unwrap();
            let q = face.surface().point(face.uv_box().unwrap().mid());
            (q.z - HIGH).abs() < 1e-9
        })
        .unwrap();
    BlendAsk {
        edges: vec![e],
        size: Size::Chamfer(Chamfer::Distances {
            first: mm(top),
            second: mm(wall),
            along: up,
        }),
        section: Section::Chord,
    }
}

/// Two distances are each kept along their own face, whichever is the longer: a triangle of legs
/// 3 and 2, less off the near rim what stands past the side face, a third of it each way.
#[test]
fn two_distances_past_the_thin_wall_are_kept_each_on_its_face() {
    let body = all_nets(&slit());
    for proofs in [Proofs::Sample, Proofs::Prove] {
        for (k, top, wall, faces, off) in [
            // past y = 0 stand legs 1 and 2 / 3
            (0, 3.0, 2.0, 10, 60.0 * (3.0 - 1.0 / 3.0)),
            (1, 3.0, 2.0, 11, 180.0),
            (1, 2.0, 3.0, 11, 180.0),
        ] {
            let name = format!("{proofs:?} rim {k} {top} by {wall}");
            let ask = two_distances(&body, k, top, wall);
            let got = within(proofs, |cx| blend(&body, &[ask], cx));
            let got = got.unwrap_or_else(|e| panic!("{name}: {e:?}"));
            holds(&got.done.body, faces, 11_280.0 - off, proofs, &name);
        }
    }
}

/// A chamfer asked by a distance and an angle beside a net rim's, in either order. The two edges
/// are apart, so each is blended on its own and only the rim comes to the traced cuts. The angled
/// one, on the block's far bottom edge, takes `tan(angle) / 2` of a square off all along: its feet
/// stand 1 and `tan(angle)` from the edge at both ends of a straight face.
#[test]
fn an_edge_chamfered_by_an_angle_beside_a_net_rim_keeps_its_angle_in_either_order() {
    let body = all_nets(&slit());
    let far = body
        .edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                [interval.min(), interval.max()].into_iter().all(|t| {
                    let q = curve.point(t);
                    (q.y - 20.0).abs() < 1e-9 && q.z.abs() < 1e-9
                })
            }
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect::<Vec<_>>();
    assert_eq!(far.len(), 1);
    // the face the distance is measured along: the block's bottom
    let along = body
        .edge(far[0])
        .unwrap()
        .fins()
        .map(|f| f.face)
        .find(|f| {
            let Surface::Nurbs(n) = body.face(*f).unwrap().surface() else {
                panic!("a net");
            };
            n.points().points().iter().all(|q| q[2].abs() < 1e-9)
        })
        .unwrap();
    let near = BlendAsk {
        edges: vec![rim(&body, RIMS[0])],
        size: Size::Chamfer(Chamfer::Equal(mm(3.0))),
        section: Section::Chord,
    };
    let angle: f64 = 0.5;
    let angled = BlendAsk {
        edges: far,
        size: Size::Chamfer(Chamfer::DistanceAngle {
            distance: mm(1.0),
            angle,
            along,
        }),
        section: Section::Chord,
    };
    let up = fmath::tan(angle);
    for proofs in [Proofs::Sample, Proofs::Prove] {
        for (name, asks) in [
            ("rim first", [near.clone(), angled.clone()]),
            ("angle first", [angled.clone(), near.clone()]),
        ] {
            let name = format!("{proofs:?} {name}");
            let got = within(proofs, |cx| blend(&body, &asks, cx));
            let got = got.unwrap_or_else(|e| panic!("{name}: {e:?}")).done.body;
            // 11280 less the rim's 240 and the prism of the angled one
            holds(&got, 11, 11_040.0 - 30.0 * up, proofs, &name);
            for x in [0.0, 60.0] {
                for (y, z) in [(19.0, 0.0), (20.0, up)] {
                    let at = Point3::new(x, y, z);
                    let off = got
                        .vertices()
                        .map(|v| v.point().distance(at))
                        .fold(f64::INFINITY, f64::min);
                    assert!(off <= 1e-6, "{name}: {off} from {at:?}");
                }
            }
        }
    }
}

/// A net rim asked by a distance and an angle, on either of its faces: refused before, as no distance
/// was proved to be kept, and held at every station since row `PF9077`. Off the far rim, and off the
/// near one with the distance down the slit, a right triangle of legs 3 and `3 tan 0.5` goes; with the
/// distance over the thin wall's top, 2 wide, the same less the like one of leg 1 past the side face.
#[test]
fn a_net_rim_is_chamfered_by_a_distance_and_an_angle() {
    let body = all_nets(&slit());
    let tan = fmath::sin(0.5) / fmath::cos(0.5);
    let mut tops = 0;
    for y in RIMS {
        let edge = rim(&body, y);
        for along in body.edge(edge).unwrap().fins().map(|f| f.face) {
            let flat = body.face(along).unwrap().bounding_box().unwrap();
            let on_top = flat.z_max() - flat.z_min() < 1.0;
            let past = on_top && y < 3.0;
            tops += u32::from(on_top);
            let (faces, area) = if past {
                (10, 4.0 * tan)
            } else {
                (11, 4.5 * tan)
            };
            let ask = BlendAsk {
                edges: vec![edge],
                size: Size::Chamfer(Chamfer::DistanceAngle {
                    distance: mm(3.0),
                    angle: 0.5,
                    along,
                }),
                section: Section::Chord,
            };
            for proofs in [Proofs::Sample, Proofs::Prove] {
                let name = format!("{y} top {on_top} {proofs:?}");
                let got = within(proofs, |cx| blend(&body, core::slice::from_ref(&ask), cx))
                    .unwrap_or_else(|e| panic!("{name}: {e:?}"));
                let want = LONG * (20.0 * HIGH - 12.0 - area);
                holds(&got.done.body, faces, want, proofs, &name);
                // the whole chamfer lies on the line asked, from end to end of the rim
                let made: Vec<FaceId> = got.made.iter().map(scx_blend::MadeFace::face).collect();
                assert_eq!(made.len(), 1, "{name}");
                let face = got.done.body.face(made[0]).unwrap();
                let mut seen = [LONG, 0.0];
                for u in face.uses() {
                    let EdgeShape::Curve { curve, interval } = u.edge().shape() else {
                        panic!("{name}: a collapsed edge");
                    };
                    for k in 0..=16 {
                        let t = interval.min() + interval.length() * f64::from(k) / 16.0;
                        let q = curve.point(t);
                        let (over, down) = ((q.y - y).abs(), HIGH - q.z);
                        let (near, far) = if on_top { (over, down) } else { (down, over) };
                        let off = far - (3.0 - near) * tan;
                        assert!(off.abs() < 1e-9, "{name}: {off} off at {q:?}");
                        seen = [seen[0].min(q.x), seen[1].max(q.x)];
                    }
                }
                assert!(
                    seen[0].abs() < 1e-9 && (seen[1] - LONG).abs() < 1e-9,
                    "{name}: {seen:?}"
                );
            }
        }
    }
    assert_eq!(tops, 2, "each rim by its top and by the slit's wall");
}

/// A wall ruled from one end to the other, its section straight at every station and turning 11
/// degrees along the straight edge, 90 to the top halfway. Offsets read halfway put the feet a
/// few tenths off the 3 asked at the ends, so it is refused, though every section is straight.
#[test]
fn a_chamfer_whose_net_wall_twists_along_the_rim_is_refused() {
    let level = |z: f64| Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
    let outline = |foot: f64| {
        let p =
            [(10.0, 0.0), (foot, 0.0), (20.0, 20.0), (18.0, 20.0)].map(|(x, y)| Point2::new(x, y));
        (0..4)
            .map(|i| Segment::line(p[i], p[(i + 1) % 4]))
            .collect::<Vec<_>>()
    };
    let body = within(Proofs::Prove, |cx| {
        loft(
            &[
                Profile::new(level(0.0), outline(18.0)),
                Profile::new(level(LONG), outline(22.0)),
            ],
            &Loft::new(LoftRules::as_saved()),
            cx,
        )
    })
    .unwrap()
    .body;
    let body = all_nets(&body);
    let e = body
        .edges()
        .find(|e| {
            [e.start(), e.end()]
                .iter()
                .all(|v| (v.point().x - 20.0).abs() < 1e-9 && (v.point().y - 20.0).abs() < 1e-9)
        })
        .map(scx_brep::Edge::id)
        .unwrap();
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let ask = BlendAsk {
            edges: vec![e],
            size: Size::Chamfer(Chamfer::Equal(mm(3.0))),
            section: Section::Chord,
        };
        let got = within(proofs, |cx| blend(&body, &[ask], cx));
        assert!(
            matches!(got, Err(InsertError::Unrolled { .. })),
            "{proofs:?}: {:?}",
            got.map(|b| b.done.body.faces().count())
        );
    }
}

/// A wall bulging `3 h s (1 - s)`, `h = 1e-6`, over its 20 across: `10 h` more section than flat,
/// and 3 along it square to the edge to `1e-13`. Its chamfer 3 is built at home and 100 m off (a
/// kilometre off, the bound on the rounding of a cubic wall carried past its face is `1e-5`, past
/// the tolerance), and takes the triangle of its legs less what stands past the wall behind, 29/7
/// of the section, to a few `h`.
#[test]
fn a_chamfer_on_a_near_plane_net_wall_is_built_at_home_and_moved_off() {
    const H: f64 = 1e-6;
    let p = |x: f64, y: f64| Point2::new(x, y);
    let outline = vec![
        Segment::line(p(10.0, 0.0), p(20.0, 0.0)),
        Segment::cubic(
            p(20.0, 0.0),
            p(20.0 + H, 20.0 / 3.0),
            p(20.0 + H, 40.0 / 3.0),
            p(20.0, 20.0),
        ),
        Segment::line(p(20.0, 20.0), p(18.0, 20.0)),
        Segment::line(p(18.0, 20.0), p(10.0, 0.0)),
    ];
    let region = Region::new(outline, vec![], Document::default().resolution()).unwrap();
    for x0 in [0.0, 1e5] {
        let at = Frame::new(Point3::new(x0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        let body = within(Proofs::Prove, |cx| {
            extrude(&region, &at, Span::new(mm(0.0), mm(LONG)), cx)
        })
        .unwrap()
        .body;
        let body = all_nets(&body);
        let of = |b: &Brep| {
            volume(
                b,
                RelAccuracy::new(1e-12).unwrap(),
                &mut Scratch::new(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
            .value
        };
        let before = of(&body);
        // the bulge, 6e-4, is in the body: no maker took the wall for a plane
        let bulging = LONG * (120.0 + 10.0 * H);
        assert!(
            (before - bulging).abs() < 1e-4,
            "from {x0}: {before}, want {bulging}"
        );
        let e = body
            .edges()
            .find(|e| {
                [e.start(), e.end()].iter().all(|v| {
                    (v.point().x - x0 - 20.0).abs() < 1e-9 && (v.point().y - 20.0).abs() < 1e-9
                })
            })
            .map(scx_brep::Edge::id)
            .unwrap();
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let name = format!("from {x0} {proofs:?}");
            let ask = BlendAsk {
                edges: vec![e],
                size: Size::Chamfer(Chamfer::Equal(mm(3.0))),
                section: Section::Chord,
            };
            let got = within(proofs, |cx| blend(&body, &[ask], cx))
                .unwrap_or_else(|e| panic!("{name}: {e:?}"));
            let built = &got.done.body;
            let report = within(proofs, |cx| scx_check::check(built, cx, Scope::Full)).unwrap();
            assert!(report.is_clean(), "{name}: {report:?}");
            assert_eq!(built.faces().count(), 6, "{name}");
            let (taken, want) = (before - of(built), LONG * 29.0 / 7.0);
            assert!(
                (taken - want).abs() < LONG * 5.0 * H,
                "{name}: {taken}, want {want}"
            );
        }
    }
}

/// The near rim chamfered 3 and the bottom edge under the far side rounded 2, in either order: each
/// is cut by its own region, the round off `r^2 (1 - pi / 4)` of the section.
#[test]
fn a_net_rim_is_chamfered_with_another_edge_rounded_in_either_order() {
    let body = all_nets(&slit());
    let far = body
        .edges()
        .find(|e| {
            [e.start(), e.end()]
                .iter()
                .all(|v| (v.point().y - 20.0).abs() < 1e-9 && v.point().z.abs() < 1e-9)
        })
        .map(scx_brep::Edge::id)
        .unwrap();
    let near = BlendAsk {
        edges: vec![rim(&body, RIMS[0])],
        size: Size::Chamfer(Chamfer::Equal(mm(3.0))),
        section: Section::Chord,
    };
    let round = BlendAsk {
        edges: vec![far],
        size: Size::Radius(mm(2.0)),
        section: Section::Circle,
    };
    let want = 11_040.0 - LONG * 4.0 * (1.0 - core::f64::consts::FRAC_PI_4);
    for proofs in [Proofs::Sample, Proofs::Prove] {
        for (name, asks) in [
            ("chamfer first", [near.clone(), round.clone()]),
            ("round first", [round.clone(), near.clone()]),
        ] {
            let name = format!("{proofs:?} {name}");
            let got = within(proofs, |cx| blend(&body, &asks, cx));
            let got = got.unwrap_or_else(|e| panic!("{name}: {e:?}"));
            holds(&got.done.body, 11, want, proofs, &name);
        }
    }
}

/// The solid between the outline `low` at the height `z[0]` of `place` and `high`, with as many
/// corners, at `z[1]`: both counter-clockwise, side by side parallel.
fn between_outlines(place: &Frame, low: &[[f64; 2]], high: &[[f64; 2]], z: [f64; 2]) -> Brep {
    let n = low.len();
    let at = |ring: &[[f64; 2]], z: f64| -> Vec<Point3> {
        ring.iter()
            .map(|q| place.to_world(Point3::new(q[0], q[1], z)))
            .collect()
    };
    let corners = [at(low, z[0]), at(high, z[1])].concat();
    let sides = (0..n).map(|i| vec![i, (i + 1) % n, n + (i + 1) % n, n + i]);
    let rings: Vec<Vec<usize>> = [(0..n).rev().collect(), (n..2 * n).collect()]
        .into_iter()
        .chain(sides)
        .collect();
    within(Proofs::Prove, |cx| {
        scx_make::polyhedron(&corners, &rings, cx)
    })
    .unwrap()
    .body
}

fn rectangle(lo: [f64; 2], hi: [f64; 2]) -> Vec<[f64; 2]> {
    vec![lo, [hi[0], lo[1]], hi, [lo[0], hi[1]]]
}

/// The pocket's rim in the top of the 60 x 20 x 10 block, 54 by 3 and 2 from the front.
fn pocket_rim() -> Vec<[f64; 2]> {
    rectangle([3.0, 2.0], [57.0, 5.0])
}

/// The block in `place`, its top at the height 0 there, less a pocket 4 deep with the outline
/// `rim` at the top and `floor` at its floor, all faces nets, and the edges of the pocket's rim
/// in turn.
fn pocketed(place: &Frame, rim: &[[f64; 2]], floor: &[[f64; 2]]) -> (Brep, Vec<EdgeId>) {
    let outside = rectangle([0.0, 0.0], [LONG, 20.0]);
    let block = between_outlines(place, &outside, &outside, [-HIGH, 0.0]);
    // the walls carried on 1 past the top
    let mouth: Vec<[f64; 2]> = rim
        .iter()
        .zip(floor)
        .map(|(r, f)| [0, 1].map(|i| r[i] + (r[i] - f[i]) / 4.0))
        .collect();
    let pocket = between_outlines(place, floor, &mouth, [-4.0, 1.0]);
    let body = all_nets(&combine(&block, &pocket, BooleanOp::Subtract));
    let corner = |i: usize| {
        let [x, y] = rim[i % rim.len()];
        place.to_world(Point3::new(x, y, 0.0))
    };
    let edges = (0..rim.len())
        .map(|i| {
            let joins = |e: &scx_brep::Edge<'_>| {
                let ends = [e.start().point(), e.end().point()];
                let meets = |q: Point3| ends.iter().any(|p| p.distance(q) < 1e-7);
                meets(corner(i)) && meets(corner(i + 1))
            };
            body.edges().find(joins).unwrap().id()
        })
        .collect();
    (body, edges)
}

/// What is left of the block with the pocket of [`pocket_rim`], its walls leaning in `lean` over
/// 1 down, once its rim is chamfered from `out` beside it to `deep` below it. By levels: the
/// outline cut at a level is the rim carried out by one amount all round, less what of it lies
/// past the front, 2 away.
fn pocket_left(out: f64, deep: f64, lean: f64) -> f64 {
    let cut = |o: f64| (54.0 + 2.0 * o) * (3.0 + 2.0 * o - (o - 2.0).max(0.0));
    let fall = (out + lean * deep) / deep;
    // the level at which the chamfer meets the front
    let meets = ((out - 2.0) / fall).max(0.0);
    let chamfer = |t: f64| cut(out - fall * t);
    LONG * 20.0 * HIGH
        - simpson(0.0, meets, chamfer)
        - simpson(meets, deep, chamfer)
        - simpson(deep, 4.0, |t| cut(-lean * t))
}

/// `edges` of `body` blended by `size` in both modes: a face made along each of them, `faces`
/// faces and the volume `want`.
fn rim_chamfers_to(body: &Brep, edges: &[EdgeId], size: &Size, faces: usize, want: f64) {
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let name = format!("{size:?} {proofs:?}");
        let ask = BlendAsk {
            edges: edges.to_vec(),
            size: size.clone(),
            section: Section::Chord,
        };
        let built = within(proofs, |cx| blend(body, &[ask], cx));
        let built = built.unwrap_or_else(|e| panic!("{name}: {e:?}"));
        assert_eq!(built.made.len(), edges.len(), "{name}");
        for e in edges {
            assert!(built.made.iter().any(|m| m.edge() == *e), "{name}: {e:?}");
        }
        holds(&built.done.body, faces, want, proofs, &name);
    }
}

fn equal(d: f64) -> Size {
    Size::Chamfer(Chamfer::Equal(mm(d)))
}

/// A frame on none of the world's axes.
fn tilted() -> Frame {
    let (z, x) = (Vec3::new(0.3, -0.5, 0.8), Vec3::new(1.0, 0.4, 0.1));
    Frame::new(Point3::new(13.0, -7.0, 29.0), z, x).unwrap()
}

/// The whole rim of a pocket 54 x 3 x 4 whose front wall is 2 thick (#1085): refused at 2, as wide
/// as the wall, and past it. Along the sides `d^2 / 2` of the section goes over 114 and `d^3 / 3`
/// more at each corner, 716/3 of the 11352 at 2. At 2.5 it is 377 1/12, less the 7 1/3 that lie
/// past the front.
#[test]
fn the_rim_of_a_pocket_is_chamfered_past_its_thin_wall_on_nets() {
    let rim = pocket_rim();
    let (body, edges) = pocketed(&Frame::WORLD, &rim, &rim);
    for (d, want) in [
        (1.5, 11_352.0 - 132.75),
        (2.0, 11_352.0 - 716.0 / 3.0),
        (2.5, 11_352.0 - 369.75),
    ] {
        assert!((pocket_left(d, d, 0.0) - want).abs() < 1e-8);
        rim_chamfers_to(&body, &edges, &equal(d), 15, want);
    }
    // asked the other way round, and by two distances: 2.5 along the top and 1.5 down the walls
    let turned: Vec<EdgeId> = edges.iter().rev().copied().collect();
    rim_chamfers_to(&body, &turned, &equal(2.5), 15, pocket_left(2.5, 2.5, 0.0));
    let sides = edges.iter().map(|e| body.edge_faces(*e));
    let top = sides
        .reduce(|a, b| a.into_iter().filter(|f| b.contains(f)).collect())
        .unwrap()[0];
    let uneven = Size::Chamfer(Chamfer::Distances {
        first: mm(2.5),
        second: mm(1.5),
        along: top,
    });
    rim_chamfers_to(&body, &edges, &uneven, 15, pocket_left(2.5, 1.5, 0.0));
}

/// The same rim with walls that lean in 1 over 5 down, and the block tilted. The chamfer's foot on
/// a wall lies `d` along it: `d cos a` below the top, `tan a = 1 / 5`. The rim's two long sides are
/// 3 apart and 54 long, so their regions' boxes meet once they are tilted.
#[test]
fn the_rim_of_a_tilted_pocket_with_leaning_walls_is_chamfered_on_nets() {
    let floor = rectangle([3.8, 2.8], [56.2, 4.2]);
    let (body, edges) = pocketed(&tilted(), &pocket_rim(), &floor);
    for d in [2.0, 2.5] {
        let deep = d / 1.04_f64.sqrt();
        rim_chamfers_to(&body, &edges, &equal(d), 15, pocket_left(d, deep, 0.2));
    }
}

/// An L-shaped pocket, one corner of which turns the other way: there `d^3 / 3` less goes than
/// along the sides alone. Its rim is 134 around and holds 262.
#[test]
fn the_rim_of_an_l_shaped_pocket_beside_a_thin_wall_is_chamfered_on_nets() {
    let rim = [
        [3.0, 2.0],
        [57.0, 2.0],
        [57.0, 5.0],
        [13.0, 5.0],
        [13.0, 15.0],
        [3.0, 15.0],
    ];
    let (body, edges) = pocketed(&Frame::WORLD, &rim, &rim);
    let d = 2.0;
    let want = 12_000.0 - 4.0 * 262.0 - 134.0 * d * d / 2.0 - 4.0 * d * d * d / 3.0;
    rim_chamfers_to(&body, &edges, &equal(d), 19, want);
}

/// Where the two walls at a corner lean unlike each other, the two chamfers do not meet on the
/// plane that halves the turn, and two chamfers of unlike sizes do not either: neither is built
/// with a step at the corner. Refused.
#[test]
fn chamfers_that_do_not_meet_on_one_plane_at_a_corner_are_refused() {
    let floor = rectangle([4.2, 2.8], [55.8, 4.2]);
    let (body, edges) = pocketed(&Frame::WORLD, &pocket_rim(), &floor);
    let (even, sides) = pocketed(&Frame::WORLD, &pocket_rim(), &pocket_rim());
    let ask = |edges: &[EdgeId], d: f64| BlendAsk {
        edges: edges.to_vec(),
        size: equal(d),
        section: Section::Chord,
    };
    let unlike = [
        ask(&[sides[0], sides[2]], 2.0),
        ask(&[sides[1], sides[3]], 1.5),
    ];
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let got = within(proofs, |cx| blend(&body, &[ask(&edges, 2.0)], cx));
        assert!(
            matches!(got, Err(InsertError::Unrolled { .. })),
            "{proofs:?}: {got:?}"
        );
        let got = within(proofs, |cx| blend(&even, &unlike, cx));
        assert!(got.is_err(), "{proofs:?}: {got:?}");
    }
}
