// Written for solidcorex. Apache-2.0.
//! Which old round or chamfer each rebuilt one is (row PF7668): on a box whose `x` side leans, at
//! either end, on either side, in both proof modes. Volumes are integrals of the shapes worked
//! out apart from the kernel.
#![allow(clippy::unwrap_used, clippy::panic)]

use scx_blend::{BlendAsk, Chamfer, Size};
use scx_brep::op::{Cx, Mm, NoTrace, Proofs, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Changes, Document, EdgeId, Entity, FaceId, FaceSide};
use scx_local::{DeleteUnsupported, Motion};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, OffsetError, direct, offset_faces};
use scx_surface::{Surface, blend::Section};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// `f` under both proof modes.
fn modes(f: impl Fn(&mut Cx<'_>)) {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let doc = Document::default();
        let (settings, mut scratch, stop) = (
            Settings::new().with_proofs(proofs),
            Scratch::new(),
            Stop::new(),
        );
        f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace));
    }
}

/// The outward normal of a flat face.
fn normal(b: &Brep, f: FaceId) -> Option<Vec3> {
    let f = b.face(f)?;
    let Surface::Plane(p) = f.surface() else {
        return None;
    };
    let n = p.frame().z().as_vec();
    let inside = f.shell(FaceSide::Front).region().is_solid();
    Some(if inside { -n } else { n })
}

/// The flat face looking along `n`, to the lean of the side.
fn facing(b: &Brep, n: Vec3) -> FaceId {
    let mut on = b
        .faces()
        .map(scx_brep::Face::id)
        .filter(|&f| normal(b, f).is_some_and(|m| m.dot(n) > 0.99));
    let found = on.next().unwrap();
    assert!(on.next().is_none());
    found
}

fn between(b: &Brep, f: FaceId, g: FaceId) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| [f, g].iter().all(|&s| e.fins().any(|n| n.face == s)))
        .map(scx_brep::Edge::id)
        .collect()
}

/// The box of 20 about the origin, its side towards `x` leant by `lean` about the `y` axis.
fn leant(x: Vec3, lean: f64, cx: &mut Cx<'_>) -> Brep {
    let f = Frame::new(Point3::new(-10., -10., -10.), Vec3::Z, Vec3::X).unwrap();
    let b = scx_make::block(&f, [mm(20.); 3], cx).unwrap().body;
    let turn = Motion::Rotate {
        point: Point3::new(0., 0., 0.),
        axis: Vec3::Y.normalized().unwrap(),
        angle: lean * x.x,
    };
    direct::move_faces(&b, &[facing(&b, x)], turn, cx)
        .unwrap()
        .body
}

fn blend(b: &Brep, edges: Vec<EdgeId>, size: Size, cx: &mut Cx<'_>) -> (Brep, Vec<FaceId>) {
    let section = match size {
        Size::Chamfer(_) => Section::Chord,
        _ => Section::Circle,
    };
    let ask = BlendAsk {
        edges,
        size,
        section,
    };
    let out = scx_blend::blend(b, &[ask], cx).unwrap();
    let made = out.made.iter().map(scx_blend::MadeFace::face).collect();
    (out.done.body, made)
}

fn chamfer(t: f64) -> Size {
    Size::Chamfer(Chamfer::Equal(mm(t)))
}

fn holds(b: &Brep, want: f64, cx: &mut Cx<'_>) {
    let c = scx_check::check(b, cx, scx_check::Scope::Full).unwrap();
    assert!(c.is_clean() && c.class == scx_check::Class::Solid, "{c:?}");
    let v = scx_mass::volume(
        b,
        scx_mass::RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    assert!((v - want).abs() < 1e-6, "{v} for {want}");
}

/// The one face `f` is now.
fn one(c: &Changes, f: FaceId) -> FaceId {
    let kept = c.faces.kept(f);
    let [now] = kept.as_slice() else {
        panic!("{f:?}: {kept:?}")
    };
    *now
}

const SIDES: [(Vec3, Vec3); 4] = [
    (Vec3::X, Vec3::Y),
    (Vec3::X, Vec3::new(0., -1., 0.)),
    (Vec3::new(-1., 0., 0.), Vec3::Y),
    (Vec3::new(-1., 0., 0.), Vec3::new(0., -1., 0.)),
];

/// The round on the leaning side's top edge and the chamfer on its upright edge. Main left the
/// round without a name (`NoEdge` in a direct edit), or, moving the end, gave it to the leaning
/// side as well, which had none left.
#[test]
fn a_round_beside_a_chamfer_and_their_leaning_side_keep_their_names() {
    modes(|cx| {
        for (x, y) in SIDES {
            let b = leant(x, 0.01, cx);
            let edge = between(&b, facing(&b, x), facing(&b, Vec3::Z));
            let (b, round) = blend(&b, edge, Size::Radius(mm(0.25)), cx);
            let edge = between(&b, facing(&b, x), facing(&b, y));
            let (b, _) = blend(&b, edge, chamfer(0.15), cx);
            let round = round[0];
            let named = |c: &Changes, body: &Brep| {
                assert!(matches!(
                    body.face(one(c, round)).unwrap().surface(),
                    Surface::Cylinder(_)
                ));
                for n in [x, y, Vec3::Z] {
                    assert_eq!(one(c, facing(&b, n)), facing(body, n));
                }
            };
            let lid = facing(&b, Vec3::Z);
            for (d, want) in [(-0.5, 7_798.727_326_931_9), (0.5, 8_200.726_143_455_4)] {
                let up = Motion::Translate(Vec3::Z * d);
                let out = direct::move_faces(&b, &[lid], up, cx).unwrap();
                holds(&out.body, want, cx);
                named(&out.changes, &out.body);
                let out = offset_faces(&b, &[(lid, mm(d))], Join::Extend, cx).unwrap();
                holds(&out.body, want, cx);
                named(&out.changes, &out.body);
            }
        }
    });
}

/// Two chamfers meeting on the leaning side, asked in either order: each goes on as itself.
#[test]
fn two_chamfers_of_a_leaning_side_are_told_apart_by_their_edges() {
    modes(|cx| {
        for (x, y) in SIDES {
            let b = leant(x, 0.03, cx);
            let side = facing(&b, x);
            let edges = [Vec3::Z, y].map(|n| between(&b, side, facing(&b, n))[0]);
            for swapped in [false, true] {
                let mut asked = edges.to_vec();
                if swapped {
                    asked.reverse();
                }
                let (b, bevels) = blend(&b, asked, chamfer(0.2), cx);
                let plan = direct::prepare_with_chamfers(&b, &[side], &bevels, cx).unwrap();
                let out = plan.apply(Motion::Offset(mm(0.5)), cx).unwrap();
                holds(&out.body, 8_201.093_374_994_9, cx);
                let now = [bevels[0], bevels[1]].map(|f| one(&out.changes, f));
                assert_ne!(now[0], now[1]);
                for (was, is) in bevels.iter().zip(now) {
                    let (n, m) = (normal(&b, *was).unwrap(), normal(&out.body, is).unwrap());
                    assert!((n - m).length() < 1e-9);
                }
            }
        }
    });
}

/// A pocket parts the edge, and each piece is rounded alike: two rounds between the same two
/// faces. Each keeps its own name; both went to the first of them, and a direct edit refused.
#[test]
fn alike_rounds_on_the_two_pieces_of_one_edge_keep_their_names() {
    modes(|cx| {
        let b = leant(Vec3::X, 0.01, cx);
        let f = Frame::new(Point3::new(9., -1., 5.), Vec3::Z, Vec3::X).unwrap();
        let tool = scx_make::block(&f, [mm(4.), mm(3.), mm(7.)], cx)
            .unwrap()
            .body;
        let b = scx_boolean::boolean(&b, &tool, scx_boolean::BooleanOp::Subtract, cx)
            .unwrap()
            .body;
        let side = |b: &Brep| {
            let mut on = b
                .faces()
                .filter(|f| normal(b, f.id()).is_some_and(|m| m.dot(Vec3::X) > 0.99 && m.z != 0.));
            on.next().unwrap().id()
        };
        let lid = |b: &Brep| {
            let mut on: Vec<_> = b
                .faces()
                .filter(|f| normal(b, f.id()).is_some_and(|m| m.dot(Vec3::Z) > 0.99))
                .map(scx_brep::Face::id)
                .collect();
            on.retain(|&f| b.face(f).unwrap().bounding_box().unwrap().max().z > 9.);
            on[0]
        };
        let edges = between(&b, side(&b), lid(&b));
        assert_eq!(edges.len(), 2);
        let (b, rounds) = blend(&b, edges, Size::Radius(mm(0.5)), cx);
        let middle = |b: &Brep, f: FaceId| {
            let on = b.face(f).unwrap().bounding_box().unwrap();
            0.5 * (on.min().y + on.max().y)
        };
        let named = |c: &Changes, body: &Brep| {
            for &r in &rounds {
                assert!((middle(&b, r) - middle(body, one(c, r))).abs() < 1e-6);
            }
        };
        let (top, wall) = (lid(&b), side(&b));
        for (face, d, want) in [
            (top, -0.5, 7_783.800_920_985_3),
            (top, 0.5, 8_182.509_478_008_4),
            (wall, -0.5, 7_790.624_323_387_5),
            (wall, 0.5, 8_175.643_574_189_6),
        ] {
            let out = direct::move_faces(&b, &[face], Motion::Offset(mm(d)), cx).unwrap();
            holds(&out.body, want, cx);
            named(&out.changes, &out.body);
            let out = offset_faces(&b, &[(face, mm(d))], Join::Extend, cx).unwrap();
            holds(&out.body, want, cx);
            named(&out.changes, &out.body);
        }
    });
}

/// Three chamfers meet at a corner of the leaning side and the side moves: the two on it are
/// made again and the third stands. The later chamfer cuts the earlier one's new face again, so
/// the blend's own list no longer names it; its origins do.
#[test]
fn a_chamfer_cut_again_by_the_next_at_a_corner_keeps_its_name() {
    let down = Vec3::new(0., 0., -1.);
    modes(|cx| {
        let b = leant(Vec3::X, 0.01, cx);
        let on = |n: Vec3, m: Vec3| between(&b, facing(&b, n), facing(&b, m))[0];
        let edges = vec![on(Vec3::X, down), on(Vec3::X, Vec3::Y), on(down, Vec3::Y)];
        let (b, bevels) = blend(&b, edges, chamfer(2.), cx);
        let side = facing(&b, Vec3::X);
        let near: Vec<FaceId> = bevels
            .iter()
            .copied()
            .filter(|&f| !between(&b, f, side).is_empty())
            .collect();
        assert_eq!((bevels.len(), near.len()), (3, 2));
        let plan = direct::prepare_with_chamfers(&b, &[side], &near, cx).unwrap();
        for (d, want) in [(-0.5, 7_687.375_730_671_5), (0.5, 8_085.395_631_500_7)] {
            let out = plan.apply(Motion::Offset(mm(d)), cx).unwrap();
            holds(&out.body, want, cx);
            for &f in &bevels {
                let (n, m) = (normal(&b, f), normal(&out.body, one(&out.changes, f)));
                assert!((n.unwrap() - m.unwrap()).length() < 1e-9);
            }
        }
    });
}

/// A picked toroidal rim means the same rigid translation as its cap.
/// The other end of the cylinder, including its own rim, stays fixed.
#[test]
fn a_named_rim_moves_with_its_own_cap_only() {
    use std::f64::consts::PI;
    modes(|cx| {
        let axis = Frame::new(Point3::new(1., 2., -8.), Vec3::Z, Vec3::X).unwrap();
        let stock = scx_make::cylinder(&axis, mm(10.), mm(16.), cx)
            .unwrap()
            .body;
        let ends = [Vec3::Z, -Vec3::Z].map(|n| facing(&stock, n));
        let edges = ends.map(|id| stock.face(id).unwrap().uses().next().unwrap().edge().id());
        // Make the same certified stock in both modes. A seam with an
        // outstanding point classification cannot be stretched by a slide.
        let mut maker = scx_brep::op::PlainCx::new();
        let (b, _) = blend(
            &stock,
            edges.to_vec(),
            Size::Radius(mm(1.)),
            &mut maker.cx(cx.doc),
        );
        let rim = |cap| {
            b.face(cap)
                .unwrap()
                .uses()
                .flat_map(|u| u.edge().fins())
                .map(|fin| fin.face)
                .find(|&id| id != cap)
                .unwrap()
        };
        // Each end loses the part outside a unit quarter circle
        // revolved about an axis nine units from its centre.
        let before = 1600. * PI - 4. * PI * (9. * (1. - PI / 4.) + 1. / 6.);
        holds(&b, before, cx);
        for n in [Vec3::Z, -Vec3::Z] {
            let cap = facing(&b, n);
            let own = rim(cap);
            let far = rim(facing(&b, -n));
            for ids in [[cap, own], [own, cap]] {
                let prep = direct::prepare(&b, &ids, cx).unwrap();
                assert!(prep.apply(Motion::Translate(Vec3::X), cx).is_err());
                for dz in [-2., 3.] {
                    let by = Motion::Translate(n * dz);
                    for moved in [
                        direct::move_faces(&b, &ids, by, cx).unwrap(),
                        prep.apply(by, cx).unwrap(),
                    ] {
                        holds(&moved.body, before + 100. * PI * dz, cx);
                        for f in b.faces() {
                            assert_eq!(one(&moved.changes, f.id()), f.id());
                        }
                        for (id, delta) in [(own, n * dz), (far, Vec3::ZERO)] {
                            let centre = |body: &Brep| {
                                let Surface::Torus(t) = body.face(id).unwrap().surface() else {
                                    panic!("missing rim");
                                };
                                assert_eq!(t.minor(), mm(1.));
                                t.frame().origin()
                            };
                            assert!((centre(&moved.body) - centre(&b) - delta).length() < 1e-9);
                        }
                    }
                }
            }
            for ids in [&[cap, far][..], &[cap, own, far]] {
                assert!(direct::move_faces(&b, ids, Motion::Translate(n), cx).is_err());
            }
        }
    });
}

#[test]
fn the_box_of_an_oblique_end_can_overlap_the_far_rim() {
    let doc = Document::default();
    let mut maker = scx_brep::op::PlainCx::new();
    let cx = &mut maker.cx(&doc);
    let n = Vec3::new(0.6, 0., 0.8);
    let axis = Frame::new(Point3::new(7., -2., 1.), n, Vec3::Y).unwrap();
    let stock = scx_make::cylinder(&axis, mm(10.), mm(16.), cx)
        .unwrap()
        .body;
    let edges = [n, -n].map(|v| {
        stock
            .face(facing(&stock, v))
            .unwrap()
            .uses()
            .next()
            .unwrap()
            .edge()
            .id()
    });
    let (b, _) = blend(&stock, edges.to_vec(), Size::Radius(mm(1.)), cx);
    let pi = std::f64::consts::PI;
    let before = 1600. * pi - 4. * pi * (9. * (1. - pi / 4.) + 1. / 6.);
    holds(&b, before, cx);
    for v in [n, -n] {
        let cap = facing(&b, v);
        let rim = b
            .face(cap)
            .unwrap()
            .uses()
            .flat_map(|u| u.edge().fins())
            .map(|fin| fin.face)
            .find(|&id| id != cap)
            .unwrap();
        let prep = direct::prepare(&b, &[rim, cap], cx).unwrap();
        assert!(prep.apply(Motion::Translate(v * -15.), cx).is_err());
        for dz in [-2., 3.] {
            let moved = prep.apply(Motion::Translate(v * dz), cx).unwrap();
            holds(&moved.body, before + 100. * pi * dz, cx);
            for f in b.faces() {
                assert_eq!(one(&moved.changes, f.id()), f.id());
            }
        }
    }
}

#[test]
fn a_wide_oblique_plate_slides_clear_of_its_base_and_straight_edges() {
    use std::f64::consts::PI;
    let doc = Document::default();
    let mut maker = scx_brep::op::PlainCx::new();
    let cx = &mut maker.cx(&doc);
    let n = Vec3::new(0.6, 0., 0.8);
    let x = Vec3::new(0.8, 0., -0.6);
    let frame = Frame::new(Point3::new(-40., -50., 30.), n, x).unwrap();
    let stock = scx_make::block(&frame, [mm(100.), mm(100.), mm(16.)], cx)
        .unwrap()
        .body;
    let axis = Frame::new(Point3::new(-3., 0., -4.), n, x).unwrap();
    let tool = scx_make::cylinder(&axis, mm(3.), mm(30.), cx).unwrap().body;
    let plate = scx_boolean::boolean(&stock, &tool, scx_boolean::BooleanOp::Subtract, cx)
        .unwrap()
        .body;
    let wall = plate
        .faces()
        .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .unwrap()
        .id();
    let edges = between(&plate, facing(&plate, n), wall);
    let (b, rounds) = blend(&plate, edges, Size::Radius(mm(1.)), cx);
    let [rim] = rounds.as_slice() else {
        panic!("one bore rim")
    };
    let top = facing(&b, n);
    let base = facing(&b, -n);
    let area = 10000. - 9. * PI;
    // At the mouth of the bore the missing quarter-circle complement
    // lies inside the radius-four contact circle.
    let loss = 2. * PI * (4. * (1. - PI / 4.) - 1. / 6.);
    holds(&b, 16. * area - loss, cx);
    for ids in [[top, *rim], [*rim, top]] {
        let prep = direct::prepare(&b, &ids, cx).unwrap();
        for dz in [-16., -15.] {
            assert!(prep.apply(Motion::Translate(n * dz), cx).is_err());
        }
        for dz in [-2., 0.5] {
            let by = Motion::Translate(n * dz);
            for out in [
                direct::move_faces(&b, &ids, by, cx).unwrap(),
                prep.apply(by, cx).unwrap(),
            ] {
                holds(&out.body, (16. + dz) * area - loss, cx);
                for f in b.faces() {
                    assert_eq!(one(&out.changes, f.id()), f.id());
                }
                assert_eq!(
                    b.face(base).unwrap().surface(),
                    out.body.face(base).unwrap().surface()
                );
            }
        }
    }
}

/// A cap and its round go as far on a turned body as on the straight one: down a wall that is
/// shorter than the round's tube is wide, over a pocket and a bore that lie across the plate just
/// below the round, and with straight rounds between the ring-shaped ones.
#[test]
fn a_turned_end_goes_as_far_as_the_straight_one() {
    use std::f64::consts::PI;
    let quarter = |r: f64| 2. * PI * (r * (1. - PI / 4.) - 1. / 6.);
    for (n, x) in [
        (Vec3::Z, Vec3::X),
        (Vec3::new(0.6, 0., 0.8), Vec3::new(0.8, 0., -0.6)),
        (Vec3::new(1., 2., 3.), Vec3::new(3., 0., -1.)),
    ] {
        let turned = Frame::new(Point3::new(0., 0., 0.), n, x).unwrap();
        let (x, y, n) = (
            turned.x().as_vec(),
            turned.y().as_vec(),
            turned.z().as_vec(),
        );
        let at = |u: f64, v: f64, w: f64| {
            let p = x * u + y * v + n * w;
            Point3::new(p.x + 7., p.y - 2., p.z + 1.)
        };
        let on = |u, v, w| Frame::new(at(u, v, w), n, x).unwrap();
        modes(|cx| {
            let mut maker = scx_brep::op::PlainCx::new();
            let make = &mut maker.cx(cx.doc);
            let slides = |b: &Brep, rounds: &[FaceId], area: f64, by: &[f64], cx: &mut Cx<'_>| {
                let cap = facing(b, n);
                let mut ids = vec![cap];
                let ring = |f: FaceId| matches!(b.face(f).unwrap().surface(), Surface::Torus(_));
                let own = |f: FaceId| ring(f) && !between(b, cap, f).is_empty();
                ids.extend(rounds.iter().copied().filter(|&f| own(f)));
                assert!(ids.len() > 1);
                let before = scx_mass::volume(
                    b,
                    scx_mass::RelAccuracy::new(1e-10).unwrap(),
                    &mut Scratch::new(),
                    &mut Budget::unlimited(),
                    &Stop::new(),
                )
                .unwrap()
                .value;
                for &d in by {
                    let out = direct::move_faces(b, &ids, Motion::Translate(n * d), cx)
                        .unwrap_or_else(|e| panic!("{n:?} by {d}: {e:?}"));
                    holds(&out.body, before + area * d, cx);
                    for f in b.faces() {
                        assert_eq!(one(&out.changes, f.id()), f.id());
                    }
                }
            };
            // walls two long between two rounds of 1
            let stub = scx_make::cylinder(&on(0., 0., 0.), mm(10.), mm(4.), make)
                .unwrap()
                .body;
            let rims = [n, -n].map(|m| {
                let cap = stub.face(facing(&stub, m)).unwrap();
                cap.uses().next().unwrap().edge().id()
            });
            let (b, rounds) = blend(&stub, rims.to_vec(), Size::Radius(mm(1.)), make);
            let ring = 2. * PI * (9. * (1. - PI / 4.) + 1. / 6.);
            holds(&b, 400. * PI - 2. * ring, cx);
            slides(&b, &rounds, 100. * PI, &[-1.9, -0.5, 1.], cx);

            // a pocket from below that ends at 8, a bore from side to side with its top at 8.5
            let mut b = scx_make::block(&on(-20., -20., 0.), [mm(40.), mm(40.), mm(16.)], make)
                .unwrap()
                .body;
            let across = Frame::new(at(-30., 12., 6.), x, n).unwrap();
            for (axis, r, h) in [
                (on(8., 0., -5.), 4., 13.),
                (across, 2.5, 60.),
                (on(-9., -9., -5.), 3., 30.),
            ] {
                let tool = scx_make::cylinder(&axis, mm(r), mm(h), make).unwrap().body;
                let cut = scx_boolean::BooleanOp::Subtract;
                b = scx_boolean::boolean(&b, &tool, cut, make).unwrap().body;
            }
            let wall = b
                .faces()
                .find(|f| matches!(f.surface(), Surface::Cylinder(c) if c.radius() == mm(3.)))
                .unwrap()
                .id();
            let mouth = between(&b, facing(&b, n), wall);
            let (b, rounds) = blend(&b, mouth, Size::Radius(mm(1.)), make);
            let area = 1600. - 9. * PI;
            let gone = 4. * 4. * 8. * PI + 2.5 * 2.5 * 40. * PI + quarter(4.);
            holds(&b, 16. * area - gone, cx);
            slides(&b, &rounds, area, &[-6., -2., 3.], cx);

            // a post with its four upright edges and then its top loop rounded
            let post = scx_make::block(&on(-10., -10., 0.), [mm(20.), mm(20.), mm(16.)], make)
                .unwrap()
                .body;
            let upright = |e: &scx_brep::Edge<'_>| {
                e.fins()
                    .all(|a| normal(&post, a.face).is_some_and(|m| m.dot(n).abs() < 0.5))
            };
            let sides = post
                .edges()
                .filter(upright)
                .map(scx_brep::Edge::id)
                .collect();
            let (post, _) = blend(&post, sides, Size::Radius(mm(3.)), make);
            let top = post.face(facing(&post, n)).unwrap();
            let around = top.uses().map(|u| u.edge().id()).collect();
            let (b, rounds) = blend(&post, around, Size::Radius(mm(1.)), make);
            slides(&b, &rounds, 400. - 9. * (4. - PI), &[-14.5, 2.], cx);
        });
    }
}

fn rounded_stock(cx: &mut Cx<'_>) -> (Brep, FaceId, f64) {
    let frame = Frame::new(Point3::new(-10., -10., -10.), Vec3::Z, Vec3::X).unwrap();
    let b = scx_make::block(&frame, [mm(20.); 3], cx).unwrap().body;
    let (round, made) = blend(
        &b,
        between(&b, facing(&b, Vec3::Z), facing(&b, Vec3::X)),
        Size::Radius(mm(3.)),
        cx,
    );
    let &[wall] = made.as_slice() else { panic!() };
    let want = 20. * 20. * 20. - 20. * 9. * (1. - core::f64::consts::FRAC_PI_4);
    (round, wall, want)
}

/// A bevel of the arc at a round's end leaves a triangle at either
/// end of the cone. Both disappear with it, even when only the cone
/// was picked. The restored end is the original quarter circle.
#[test]
fn healing_a_bevel_on_a_rounds_end_restores_the_arc() {
    modes(|cx| {
        let (round, wall, want) = rounded_stock(cx);
        let cap = facing(&round, Vec3::Y);
        let (cut, _) = blend(&round, between(&round, wall, cap), chamfer(0.5), cx);
        let cone = cut
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cone(_)))
            .unwrap()
            .id();
        let triangles: Vec<_> = cut
            .faces()
            .filter(|f| f.uses().count() == 3)
            .map(scx_brep::Face::id)
            .collect();
        let &[a, b] = triangles.as_slice() else {
            panic!()
        };
        for picks in [vec![cone], vec![a, cone], vec![cone, b], vec![b, a, cone]] {
            let healed = direct::delete_faces(&cut, &picks, cx).unwrap();
            holds(&healed.body, want, cx);
            assert_eq!(healed.body.faces().len(), round.faces().len());
            assert_eq!(healed.body.edges().len(), round.edges().len());
            for v in round.vertices() {
                assert!(
                    healed
                        .body
                        .vertices()
                        .any(|w| v.point().distance(w.point()) < 1e-9)
                );
            }
            for id in [cone, a, b] {
                assert!(healed.changes.faces.removed.contains(&id));
            }
        }
    });
}

#[test]
fn healing_a_bevel_leaves_the_bevel_at_the_other_end() {
    modes(|cx| {
        let (round, wall, want) = rounded_stock(cx);
        let mut tips = between(&round, wall, facing(&round, Vec3::Y));
        tips.extend(between(&round, wall, facing(&round, -Vec3::Y)));
        let (both, _) = blend(
            &round,
            tips,
            Size::Chamfer(Chamfer::Distances {
                first: mm(0.5),
                second: mm(0.75),
                along: wall,
            }),
            cx,
        );
        let cones = both
            .faces()
            .filter(|f| matches!(f.surface(), Surface::Cone(_)))
            .map(scx_brep::Face::id)
            .collect::<Vec<_>>();
        let &[a, b] = cones.as_slice() else { panic!() };
        for picks @ [first, second] in [[a, b], [b, a]] {
            let one_end = direct::delete_faces(&both, &[first], cx).unwrap();
            let other = one(&one_end.changes, second);
            assert_eq!(
                one_end
                    .body
                    .faces()
                    .filter(|f| f.uses().count() == 3)
                    .count(),
                2
            );
            let healed = direct::delete_faces(&one_end.body, &[other], cx).unwrap();
            holds(&healed.body, want, cx);
            let together = direct::delete_faces(&both, &picks, cx).unwrap();
            holds(&together.body, want, cx);
        }
    });
}

/// The faces said to be used up, each with the place, by id.
fn used_up(done: &scx_brep::op::Done<scx_local::Deleted>) -> Vec<(FaceId, Point3)> {
    let said = done.report.warnings.iter().filter_map(|w| {
        let (
            Entity::Face(f),
            WarningKind::FaceUsedUp {
                at,
                after,
                clear,
                others,
            },
        ) = (w.entity, &w.kind)
        else {
            return None;
        };
        assert!(after.is_none() && *others == 0 && clear.unwrap().mm() < 1e-12);
        let [x, y, z] = at.map(Mm::mm);
        Some((f, Point3::new(x, y, z)))
    });
    said.collect()
}

/// The bevelled round of [`rounded_stock`], its cone and the flats at the cone's ends.
fn bevelled(cx: &mut Cx<'_>) -> (Brep, FaceId, [FaceId; 2], f64) {
    let (round, wall, want) = rounded_stock(cx);
    let cap = facing(&round, Vec3::Y);
    let (cut, _) = blend(&round, between(&round, wall, cap), chamfer(0.5), cx);
    let cone = cut
        .faces()
        .find(|f| matches!(f.surface(), Surface::Cone(_)))
        .unwrap()
        .id();
    let flats: Vec<_> = cut
        .faces()
        .filter(|f| f.uses().count() == 3)
        .map(scx_brep::Face::id)
        .collect();
    let &[a, b] = flats.as_slice() else { panic!() };
    (cut, cone, [a, b], want)
}

/// A flat that goes with the bevel though it was not picked is said, at the original end point
/// of the round on its side. One that was picked is not. The body is the one before the bevel each time.
#[test]
fn a_flat_taken_with_its_bevel_is_said() {
    modes(|cx| {
        let (cut, cone, [a, b], want) = bevelled(cx);
        for (picks, said) in [
            (vec![cone], vec![a, b]),
            (vec![cone, a], vec![b]),
            (vec![a, cone], vec![b]),
            (vec![cone, b], vec![a]),
            (vec![b, cone], vec![a]),
            (vec![cone, a, b], vec![]),
            (vec![b, a, cone], vec![]),
        ] {
            let healed = direct::delete_faces(&cut, &picks, cx).unwrap();
            holds(&healed.body, want, cx);
            for f in [cone, a, b] {
                assert!(healed.changes.faces.removed.contains(&f));
            }
            let used = used_up(&healed);
            assert_eq!(used.iter().map(|u| u.0).collect::<Vec<_>>(), said);
            for (f, at) in used {
                // the round of 3 on the edge x = z = 10 touches the sides at 7; the flat's own
                // corner, and a corner of the healed body
                let rails = [Point3::new(7., 10., 10.), Point3::new(10., 10., 7.)];
                assert!(rails.iter().any(|r| r.distance(at) < 1e-9), "{at:?}");
                let mut own = cut.face(f).unwrap().uses().map(|u| u.start().point());
                assert!(own.any(|p| p.distance(at) < 1e-9), "{at:?}");
                let mut corners = healed.body.vertices();
                assert!(corners.any(|v| v.point().distance(at) < 1e-9), "{at:?}");
            }
        }
    });
}

/// The round picked with its bevel goes too, and the sharp edge comes back with no arc. The flats
/// are said as before, at the original end points, which are now on that edge's two sides.
#[test]
fn a_flat_taken_with_its_bevel_and_the_round_is_said() {
    modes(|cx| {
        let (cut, cone, [a, b], _) = bevelled(cx);
        let wall = cut
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
            .unwrap()
            .id();
        for (picks, said) in [
            (vec![cone, wall], vec![a, b]),
            (vec![wall, cone], vec![a, b]),
            (vec![cone, wall, a, b], vec![]),
        ] {
            let healed = direct::delete_faces(&cut, &picks, cx).unwrap();
            holds(&healed.body, 20. * 20. * 20., cx);
            assert_eq!(healed.body.faces().len(), 6);
            for f in [cone, wall, a, b] {
                assert!(healed.changes.faces.removed.contains(&f));
            }
            let used = used_up(&healed);
            assert_eq!(used.iter().map(|u| u.0).collect::<Vec<_>>(), said);
            for (_, at) in used {
                let ends = [Point3::new(7., 10., 10.), Point3::new(10., 10., 7.)];
                assert!(ends.iter().any(|r| r.distance(at) < 1e-9), "{at:?}");
            }
        }
    });
}

/// `body` with `tool` joined or cut, and what the faces `of` are in it.
fn with_tool<const N: usize>(
    (body, tool, op): (&Brep, &Brep, scx_boolean::BooleanOp),
    of: [FaceId; N],
    cx: &mut Cx<'_>,
) -> (Brep, [FaceId; N]) {
    let done = scx_boolean::boolean(body, tool, op, cx).unwrap();
    let now = of.map(|f| one(&done.changes, f));
    (done.body, now)
}

/// The bevel `cone` of `b` is refused by the name of `own`, alone and with the other flat `bare`.
fn stays(b: &Brep, [cone, own, bare]: [FaceId; 3], cx: &mut Cx<'_>) {
    for picks in [vec![cone], vec![bare, cone], vec![cone, bare]] {
        let error = direct::delete_faces(b, &picks, cx).unwrap_err();
        let named = DeleteUnsupported::BevelEndStays {
            face: own,
            by: cone,
        };
        assert_eq!(error, OffsetError::Local(named.into()));
    }
}

/// The flats on `x = 7` and on `z = 7`, in that order.
fn top_first(b: &Brep, flats: [FaceId; 2]) -> [FaceId; 2] {
    let [a, z] = flats;
    let on_x = normal(b, a).unwrap().x.abs() > 0.5;
    if on_x { [a, z] } else { [z, a] }
}

/// A hole in a flat is the flat's own: the bevel is refused, and the refusal names the flat.
#[test]
fn a_flat_with_a_hole_of_its_own_stops_the_bevel_and_is_named() {
    modes(|cx| {
        let (cut, cone, flats, _) = bevelled(cx);
        let [top, side] = top_first(&cut, flats);
        let at = Point3::new(8., 9.875, 9.875);
        let frame = Frame::new(at, -Vec3::X, Vec3::Y).unwrap();
        let pin = scx_make::cylinder(&frame, mm(0.05), mm(3.), cx)
            .unwrap()
            .body;
        let cut = (&cut, &pin, scx_boolean::BooleanOp::Subtract);
        let (holed, now) = with_tool(cut, [cone, top, side], cx);
        assert_eq!(holed.face(now[1]).unwrap().loops().len(), 2);
        stays(&holed, now, cx);
    });
}

/// A wedge on the top beside the flat makes it a larger triangle, still plain and on a plane
/// through the round's axis: it stands 0.2 over the round, which can't cover that part.
#[test]
fn a_plain_flat_that_reaches_past_the_round_stops_the_bevel_and_is_named() {
    modes(|cx| {
        let (cut, cone, flats, _) = bevelled(cx);
        let [top, side] = top_first(&cut, flats);
        let points: Vec<Point3> = [-10., 7.]
            .iter()
            .flat_map(|&x| [(9.5, 10.), (10., 10.), (10., 10.2)].map(|(y, z)| Point3::new(x, y, z)))
            .collect();
        let rings = [
            vec![2, 1, 0],
            vec![3, 4, 5],
            vec![0, 1, 4, 3],
            vec![1, 2, 5, 4],
            vec![2, 0, 3, 5],
        ];
        let wedge = scx_make::polyhedron(&points, &rings, cx).unwrap().body;
        let joined = (&cut, &wedge, scx_boolean::BooleanOp::Union);
        let (raised, now) = with_tool(joined, [cone, top, side], cx);
        let flat = raised.face(now[1]).unwrap();
        assert_eq!((flat.loops().len(), flat.uses().count()), (1, 3));
        stays(&raised, now, cx);
    });
}
