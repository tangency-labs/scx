// Written for solidcorex. Apache-2.0.
//! The slanted end of a notch along a block's edge, moved in past the far
//! wall of the notch: it is used up, and the notch runs through (PF9725).
//! Moved out past the block's corner it stops on the block's side (PF9727).
use super::*;
use scx_boolean::{BooleanOp, boolean};
use scx_offset::Join;

/// The block and its notch, or the notch's space standing in a tray.
const LONG: f64 = 20.;
const WIDE: f64 = 0.5;
const HIGH: f64 = 0.3;

/// A block 20 by 20 by 17 with its corner at the origin, less a notch 0.5
/// wide and 0.3 high along its lower edge `x = 0`, up to the plane
/// `y = slant x + start`; and that end. `rib` is a tray less that block:
/// the notch is a rib in the corner of its floor and wall.
fn notched(slant: f64, start: f64, rib: bool, cx: &mut Cx<'_>) -> (Brep, FaceId) {
    let mut block = |at: [f64; 3], size: [f64; 3]| {
        let at = Point3::new(at[0], at[1], at[2]);
        let on = Frame::new(at, Vec3::Z, Vec3::X).unwrap();
        scx_make::block(&on, size.map(mm), cx).unwrap().body
    };
    let stock = block([-20., -LONG, 0.], [20., LONG, 17.]);
    let tray = block([-23., -LONG - 3., -4.], [30., LONG + 9., 21.]);
    let section = [[-WIDE, -1.], [1., -1.], [1., HIGH], [-WIDE, HIGH]];
    let near = section.map(|[x, z]| Point3::new(x, -LONG - 5., z));
    let far = section.map(|[x, z]| Point3::new(x, slant * x + start, z));
    let rings = [
        [0, 1, 2, 3],
        [7, 6, 5, 4],
        [1, 0, 4, 5],
        [2, 1, 5, 6],
        [3, 2, 6, 7],
        [0, 3, 7, 4],
    ];
    let tool = scx_make::polyhedron(&[near, far].concat(), &rings, cx).unwrap();
    let mut less = |a: &Brep, b: &Brep| boolean(a, b, BooleanOp::Subtract, cx).unwrap().body;
    let mut b = less(&stock, &tool.body);
    if rib {
        b = less(&tray, &b);
    }
    let end = slanted(&b, slant);
    (b, end)
}

/// The notch's slanted end in `b`.
fn slanted(b: &Brep, slant: f64) -> FaceId {
    let n = Vec3::new(slant, -1., 0.) * (1. / scx_num::fmath::hypot(slant, 1.));
    b.faces()
        .find(|f| matches!(f.surface(), Surface::Plane(p) if p.frame().z().as_vec().dot(n).abs() > 0.999_999))
        .unwrap()
        .id()
}

/// The notch's space with its end on `y = slant x + start`, kept inside the
/// block: its section times its length, less the corner past `y = 0`.
fn space(slant: f64, start: f64) -> f64 {
    let at = |x: f64| slant * x + start;
    let area = if at(-WIDE) >= 0. {
        WIDE * LONG
    } else {
        // the slanted part of the width, up to the corner or the side
        let to = (-start / slant).min(0.);
        WIDE * LONG + (at(-WIDE) + at(to)) / 2. * (to + WIDE)
    };
    area * HIGH
}

/// The end moved `by` out of the material by each of the three entries, and
/// how often each says that it ended short of there.
fn each_way(b: &Brep, end: FaceId, by: f64, cx: &mut Cx<'_>) -> [(Brep, usize); 3] {
    let to = {
        let face = b.face(end).unwrap();
        let out = face.outward_flat().unwrap().1;
        let shift = Affine::translation(out * by);
        face.surface().transformed(&shift).unwrap().0
    };
    let gone = |w: &[Warning]| {
        let kind = |w: &&Warning| matches!(w.kind, WarningKind::EndedShort { .. });
        w.iter().filter(kind).count()
    };
    let moved = direct::move_faces(b, &[end], Motion::Offset(mm(by)), cx).unwrap();
    let put = direct::replace_faces(b, &[(end, to)], cx).unwrap();
    let offset = scx_offset::offset_faces(b, &[(end, mm(by))], Join::Extend, cx).unwrap();
    [
        (moved.body, gone(&moved.report.warnings)),
        (put.body, gone(&put.report.warnings)),
        (offset.body, gone(&offset.report.warnings)),
    ]
}

/// The move that turned the end over and left a wedge past the block: short
/// of the far wall the end stays, past it the notch runs through.
#[test]
fn a_notch_end_past_the_far_wall_is_used_up() {
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let cx = &mut plain.cx(&doc);
    for (slant, rib) in [(0.05, false), (1., false), (0.05, true)] {
        let (b, end) = notched(slant, 0., rib, cx);
        let before = valid(&b, cx);
        let way = if rib { -1. } else { 1. };
        let slope = scx_num::fmath::hypot(slant, 1.);
        for (part, used) in [(0.5, 0), (1.1, 1), (8., 1)] {
            let by = part * slant * WIDE / slope;
            let want = before - way * (space(slant, by * slope) - space(slant, 0.));
            for (body, said) in each_way(&b, end, -way * by, cx) {
                let off = valid(&body, cx) - want;
                assert!(off.abs() < 1e-7, "{slant} {rib} {part}: {off}");
                assert_eq!(said, used, "{slant} {rib} {part}");
            }
        }
    }
}

/// Moved out past the block's corner the end stops on the block's side,
/// from the corner itself or from short of it.
#[test]
fn a_notch_end_past_the_corner_stops_on_the_side() {
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let cx = &mut plain.cx(&doc);
    for (start, rib) in [(0., false), (0.06, false), (0., true), (0.06, true)] {
        let (b, end) = notched(0.3, start, rib, cx);
        let before = valid(&b, cx);
        let way = if rib { -1. } else { 1. };
        for by in [0.1, 1.] {
            let want = before
                + way
                    * (space(0.3, start) - space(0.3, start - by * scx_num::fmath::hypot(0.3, 1.)));
            for (body, said) in each_way(&b, end, way * by, cx) {
                let off = valid(&body, cx) - want;
                assert!(off.abs() < 1e-7, "{start} {rib} {by}: {off}");
                assert_eq!(said, 0);
            }
        }
    }
}

/// The end moved in with the far wall or the roof of the notch, in either
/// order: used up, the notch as wide or as high as the other goes.
#[test]
fn a_notch_end_is_used_up_beside_another_moved_face() {
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let cx = &mut plain.cx(&doc);
    let (b, end) = notched(0.05, 0., false, cx);
    for (axis, at, want) in [
        (Vec3::X, -WIDE, 6800. - 0.7 * HIGH * LONG),
        (Vec3::Z, HIGH, 6800. - WIDE * 0.5 * LONG),
    ] {
        let other = b
            .faces()
            .find(|f| {
                f.outward_flat().is_some_and(|(q, n)| {
                    n.dot(axis).abs() > 0.999_999 && (axis.dot(q.to_vec()) - at).abs() < 1e-9
                })
            })
            .unwrap()
            .id();
        for faces in [[end, other], [other, end]] {
            let made = direct::move_faces(&b, &faces, Motion::Offset(mm(-0.2)), cx).unwrap();
            let off = valid(&made.body, cx) - want;
            assert!(off.abs() < 1e-7, "{axis:?}: {off}");
        }
    }
}

/// The strict local move keeps the faces round the end, so it refuses what
/// it would run on past the corner.
#[test]
fn the_local_move_refuses_a_lip_past_the_corner() {
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let cx = &mut plain.cx(&doc);
    let (b, end) = notched(0.3, 0.06, false, cx);
    let refused = scx_local::move_faces(&b, &[end], Motion::Offset(mm(0.1)), cx);
    let e = format!("{:?}", refused.map(|d| d.body.faces().count()));
    assert!(e.contains("EdgeVanishes"), "{e}");
}

/// The block's side, along which the end draws back, with a boss on it or a
/// blind hole in it where the end goes. The boss stands past the side: the end
/// would go on into it, and no space is made that takes the side for whole. At
/// the hole nothing stands, and the end is used up as ever.
#[test]
fn a_boss_on_the_side_bars_a_notch_end_and_a_hole_does_not() {
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let cx = &mut plain.cx(&doc);
    let (plain_notch, _) = notched(0.05, 0., false, cx);
    let mut with = |from: f64, op| {
        let on = Frame::new(Point3::new(-0.45, from, 0.1), Vec3::Z, Vec3::X).unwrap();
        let tool = scx_make::block(&on, [mm(0.15), mm(2.), mm(0.1)], cx).unwrap();
        let b = boolean(&plain_notch, &tool.body, op, cx).unwrap().body;
        let end = slanted(&b, 0.05);
        (b, end)
    };
    let (boss, end) = with(0., BooleanOp::Union);
    let (hole, bottom) = with(-0.005, BooleanOp::Subtract);
    let by = mm(-0.2);
    let entries = [
        direct::move_faces(&boss, &[end], Motion::Offset(by), cx).map(|m| m.body),
        scx_offset::offset_faces(&boss, &[(end, by)], Join::Extend, cx).map(|m| m.body),
    ];
    for made in entries {
        assert!(made.is_err());
    }
    for (body, _) in each_way(&hole, bottom, -0.2, cx) {
        let off = valid(&body, cx) - (6800. - WIDE * HIGH * LONG);
        assert!(off.abs() < 1e-7, "{off}");
    }
}
