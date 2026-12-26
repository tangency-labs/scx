// Written for solidcorex. Apache-2.0.
//! A bevel moved out from under a post whose foot stands over its top edge (PF8548). The foot
//! breaks the bevel's edge at the new place, where it was a hole in the bevel before. The move
//! adds the space the bevel sweeps and nothing else, so what stood stays: the foot is not cut.
//! And a top pushed down between walls that lean in under a post takes its space and adds nothing.
#![allow(clippy::unwrap_used, clippy::panic)]

use scx_blend::{BlendAsk, Chamfer, Size};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_local::Motion;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, direct};
use scx_surface::{Surface, blend::Section};

/// The block.
const DIM: [f64; 3] = [20.0, 18.0, 16.0];

/// The foot: its low corner and its size. Its underside is half a millimetre into the block.
const FOOT: [[f64; 3]; 2] = [[1.25, 7.5, 15.5], [1.0, 3.0, 4.5]];

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with<R>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let (doc, set) = (Document::default(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &set, &mut scratch, &stop, &NoTrace))
}

fn block([x, y, z]: [f64; 3], size: [f64; 3], cx: &mut Cx<'_>) -> Brep {
    let at = Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap();
    scx_make::block(&at, size.map(mm), cx).unwrap().body
}

/// The block, the edge over `x = 0` bevelled by `s`.
fn bevelled(s: f64, cx: &mut Cx<'_>) -> Brep {
    let b = block([0.0; 3], DIM, cx);
    let on = |p: Point3| p.x.abs() < 1e-9 && (p.z - DIM[2]).abs() < 1e-9;
    let edge = b
        .edges()
        .find(|e| on(e.start().point()) && on(e.end().point()))
        .unwrap()
        .id();
    let ask = BlendAsk {
        edges: vec![edge],
        size: Size::Chamfer(Chamfer::Equal(mm(s))),
        section: Section::Chord,
    };
    scx_blend::blend(&b, &[ask], cx).unwrap().done.body
}

fn on_a_foot(s: f64, cx: &mut Cx<'_>) -> Brep {
    let (b, foot) = (bevelled(s, cx), block(FOOT[0], FOOT[1], cx));
    boolean(&b, &foot, BooleanOp::Union, cx).unwrap().body
}

fn bored(s: f64, cx: &mut Cx<'_>) -> Brep {
    let b = bevelled(s, cx);
    let at = Frame::new(Point3::new(2.0, 9.0, -5.0), Vec3::Z, Vec3::X).unwrap();
    let bore = scx_make::cylinder(&at, mm(0.3), mm(40.0), cx).unwrap().body;
    boolean(&b, &bore, BooleanOp::Subtract, cx).unwrap().body
}

/// The volume of the block with its foot, by hand: over the bevel's line `x = z - 16 + s` the foot
/// holds what of `1.25 < x < 2.25` lies outside the block.
fn by_hand(s: f64) -> f64 {
    let run = |t: f64| match t {
        t if t <= 0.0 => 0.0,
        t if t <= 1.0 => 0.5 * t * t,
        t => t - 0.5,
    };
    let past = run(s - 1.25) - run(s - 0.5 - 1.25);
    DIM[0] * DIM[1] * DIM[2] - 0.5 * s * s * DIM[1] + 3.0 * (4.0 + past)
}

fn volume(b: &Brep, of: &str, cx: &mut Cx<'_>) -> f64 {
    let c = scx_check::check(b, cx, scx_check::Scope::Full).unwrap();
    assert!(
        c.is_clean() && c.class == scx_check::Class::Solid,
        "{of}: {c:?}"
    );
    scx_mass::volume(
        b,
        scx_mass::RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn bevel(b: &Brep, n: Vec3) -> FaceId {
    b.faces()
        .find(|f| {
            matches!(f.surface(), Surface::Plane(p) if p.frame().z().as_vec().cross(n).length() < 1e-9)
        })
        .unwrap()
        .id()
}

fn counts(b: &Brep) -> [usize; 3] {
    [b.faces().len(), b.edges().len(), b.vertices().len()]
}

/// The bevel at `from` moved out to `to`, turned and far off as well, by its motion, by the plane it
/// goes to and as an offset.
fn moves(make: fn(f64, &mut Cx<'_>) -> Brep, from: f64, to: f64, by_hand: Option<f64>) {
    let turn = Affine::rotation(Point3::ORIGIN, Vec3::new(1.0, 2.0, 3.0), 0.83).unwrap();
    let away = Affine::translation(Vec3::new(700.0, -300.0, 900.0));
    let n = Vec3::new(-1.0, 0.0, 1.0) * core::f64::consts::FRAC_1_SQRT_2;
    let by = (from - to) * core::f64::consts::FRAC_1_SQRT_2;
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for map in [vec![], vec![turn, away]] {
            for way in ["its motion", "its plane", "an offset"] {
                // past the foot's underside as well: a face given its plane alone does not pass it
                if way == "its plane" && to < 1.75 {
                    continue;
                }
                let of = format!("{from} to {to} {proofs:?}, {} maps, by {way}", map.len());
                with(proofs, |cx| {
                    let want = make(to, cx);
                    let exact = by_hand.unwrap_or_else(|| volume(&want, &of, cx));
                    let mut draft = make(from, cx).edit();
                    let mut n = n;
                    for m in &map {
                        draft.transform(m, cx.doc).unwrap();
                        n = m.apply_vec(n);
                    }
                    let stock = draft.finish(cx.doc).unwrap().0;
                    let id = bevel(&stock, n);
                    let (body, kept) = match way {
                        "its plane" => {
                            let on = stock.face(id).unwrap().surface();
                            let on = on.transformed(&Affine::translation(n * by)).unwrap().0;
                            direct::replace_faces(&stock, &[(id, on)], cx)
                                .map(|m| (m.body, m.changes.faces.kept(id)))
                        }
                        "its motion" => {
                            direct::move_faces(&stock, &[id], Motion::Offset(mm(by)), cx)
                                .map(|m| (m.body, m.changes.faces.kept(id)))
                        }
                        _ => scx_offset::offset_faces(&stock, &[(id, mm(by))], Join::Extend, cx)
                            .map(|m| (m.body, m.changes.faces.kept(id))),
                    }
                    .unwrap_or_else(|e| panic!("{of}: {e:?}"));
                    let v = volume(&body, &of, cx);
                    assert!((v - exact).abs() < 1e-6, "{of}: {v}, by hand {exact}");
                    assert_eq!(counts(&body), counts(&want), "{of}");
                    assert_eq!(kept.len(), 1, "{of}");
                });
            }
        }
    }
}

/// The far wall of the foot is `x = 2.25`: past that the foot breaks the bevel's top edge.
#[test]
fn a_bevel_moved_out_under_a_foot_over_its_edge_leaves_the_foot_whole() {
    for to in [2.3, 2.2, 1.875, 1.6] {
        moves(on_a_foot, 2.4, to, Some(by_hand(to)));
    }
}

/// The same with a bore, open at both places: its mouth comes to lie across the edge.
#[test]
fn a_bevel_moved_out_past_a_bore_leaves_the_bore_open() {
    for to in [2.35, 2.0, 1.875] {
        moves(bored, 2.4, to, None);
    }
}

/// A block 10 high whose side leans in under its top, `2x + z = 10`, with a post over the edge.
/// The top pushed down by 4 comes to the edge at `x = 2`, inside the post's foot, 1 to 3. By hand:
/// 3190 less the slab, `18 (80 - 4)`, but for the post's own column in it, `4 * 7`.
#[test]
fn a_top_pushed_down_under_a_post_over_its_edge_adds_nothing() {
    let n = Vec3::new(-2.0, 0.0, -1.0) * (1.0 / 5.0_f64.sqrt());
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for direct in [true, false] {
            let of = format!("{proofs:?}, direct {direct}");
            with(proofs, |cx| {
                let b = block([0.0; 3], [20.0, 18.0, 10.0], cx);
                let at = Point3::new(0.0, 0.0, 10.0) - Vec3::Y * 40.0 - n.cross(Vec3::Y) * 40.0;
                let at = Frame::new(at, n, Vec3::Y).unwrap();
                let out = scx_make::block(&at, [80.0, 80.0, 40.0].map(mm), cx).unwrap();
                let b = boolean(&b, &out.body, BooleanOp::Subtract, cx)
                    .unwrap()
                    .body;
                let post = block([1.0, 7.0, 10.0], [2.0, 4.0, 5.0], cx);
                let b = boolean(&b, &post, BooleanOp::Union, cx).unwrap().body;
                assert!((volume(&b, &of, cx) - 3190.0).abs() < 1e-8, "{of}");
                let top = b.faces().find(|f| f.loops().len() == 2).unwrap().id();
                let made = if direct {
                    direct::move_faces(&b, &[top], Motion::Offset(mm(-4.0)), cx).map(|m| m.body)
                } else {
                    let ask = [(top, mm(-4.0))];
                    scx_offset::offset_faces(&b, &ask, Join::Extend, cx).map(|m| m.body)
                };
                let v = volume(&made.unwrap_or_else(|e| panic!("{of}: {e:?}")), &of, cx);
                assert!((v - 1850.0).abs() < 1e-8, "{of}: {v}, by hand 1850");
            });
        }
    }
}
