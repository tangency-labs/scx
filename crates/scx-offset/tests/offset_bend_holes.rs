// Written for solidcorex. Apache-2.0.
//! A bent sheet's face moved with holes through the bend: the bend's rounds follow the face and
//! each hole keeps its axis, its size and its walls, as if it were drilled after the move
//! (solidcore's `offset_bent_sheet.rs`, #37621; row PF9349).

#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeShape, FaceId, Origin, RegionId, ShellRecord, VertexRecord,
};
use scx_check::{Class, Scope};
use scx_curve::{Curve, Line};
use scx_local::{DeleteUnsupported, LocalCause, LocalError};
use scx_make::Turn;
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::extent1d::Extent1d;
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{BlendWhy, HoleWhy, Join, OffsetError, OffsetUnsupported, offset_faces};
use scx_planar::{Region, Segment, Sense};

use crate::sc_b12::{
    block, counts, cut, cylinder, extrude_xy, face_at, fillet, frame, mm, offset_at, p2, polygon,
    rel, union, vol, with_cx,
};

/// How wide the sheets are.
const WIDTH: f64 = 50.0;

/// A sheet `t` thick, 60 long and 30 high, bent square with the inside round `r`, the outside one
/// `r + t`.
fn bent(t: f64, r: f64) -> Brep {
    let b = union(
        &block([0.0; 3], [60.0, WIDTH, t]),
        &block([60.0 - t, 0.0, 0.0], [t, WIDTH, 30.0]),
    );
    let b = fillet(&b, &[[60.0 - t, 25.0, t]], r);
    fillet(&b, &[[60.0, 25.0, 0.0]], r + t)
}

/// An upright bore of radius `q` at `at`.
fn bore(at: [f64; 2], q: f64) -> Brep {
    cylinder([at[0], at[1], -5.0], [0.0, 0.0, 1.0], q, 60.0)
}

/// An upright slot of half width `q` whose ends turn about `a` and `b`.
fn slot(a: [f64; 2], b: [f64; 2], q: f64) -> Brep {
    let (dx, dy) = (b[0] - a[0], b[1] - a[1]);
    let by = q / scx_num::fmath::hypot(dx, dy);
    let (nx, ny) = (-dy * by, dx * by);
    let [al, ar] = [1.0, -1.0].map(|s| p2(a[0] + s * nx, a[1] + s * ny));
    let [bl, br] = [1.0, -1.0].map(|s| p2(b[0] + s * nx, b[1] + s * ny));
    let sides = vec![
        Segment::line(ar, br),
        Segment::arc(p2(b[0], b[1]), br, bl, Sense::Forward),
        Segment::line(bl, al),
        Segment::arc(p2(a[0], a[1]), al, ar, Sense::Forward),
    ];
    extrude_xy(sides, -5.0, 60.0)
}

/// A drill about the upright line through `at`, its section `(radius, height)`.
fn turned(at: [f64; 2], section: &[[f64; 2]]) -> Brep {
    with_cx(|cx| {
        let region = Region::new(polygon(section), Vec::new(), cx.doc.resolution()).unwrap();
        let f = frame([at[0], at[1], 0.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
        scx_make::revolve(&region, &f, Turn::Full, cx).unwrap().body
    })
}

/// `f` run under `proofs`.
fn under<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let settings = Settings::new().with_proofs(proofs);
    let (doc, mut scratch, stop) = (Document::default(), Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// `b` with its face at `at` moved `d`, proved and sampled, against the volume `want` and `b`'s
/// number of faces: what is wrong.
fn moved(b: &Brep, at: [f64; 3], d: f64, want: f64) -> Option<String> {
    let asks = [(face_at(b, at), mm(d))];
    [Proofs::Prove, Proofs::Sample]
        .into_iter()
        .find_map(|proofs| {
            let made = match under(proofs, |cx| offset_faces(b, &asks, Join::Extend, cx)) {
                Ok(done) => done.body,
                Err(e) => return Some(format!("{proofs:?}: {e:?}")),
            };
            let report = with_cx(|cx| scx_check::check(&made, cx, Scope::Full).unwrap());
            if !(report.is_clean() && report.class == Class::Solid) {
                return Some(format!("{proofs:?}: {report:?}"));
            }
            let faces = (counts(&made)[0], counts(b)[0]);
            (rel(vol(&made), want) > 1e-9 || faces.0 != faces.1)
                .then(|| format!("{proofs:?}: {} against {want}, faces {faces:?}", vol(&made)))
        })
}

/// Each hole lies within the inside length `60 - t`, so each upright line of it loses the same
/// `d` as the sheet beside it: `(50 (60 - t) - the holes' section) d` is added.
#[test]
fn a_bent_sheets_face_moves_with_upright_holes_through_the_bend() {
    let round = |q: f64| PI * q * q;
    let long = |q: f64, l: f64| PI * q * q + 2.0 * q * l;
    let cases: Vec<(&str, f64, f64, Vec<Brep>, f64)> = vec![
        (
            "across the line",
            3.0,
            3.0,
            vec![bore([54.6, 20.0], 1.2)],
            round(1.2),
        ),
        (
            "touching the line",
            3.0,
            3.0,
            vec![bore([55.0, 20.0], 1.0)],
            round(1.0),
        ),
        (
            "in the round",
            2.0,
            6.0,
            vec![bore([55.0, 25.0], 1.0)],
            round(1.0),
        ),
        (
            "two",
            2.5,
            5.0,
            vec![bore([53.0, 12.0], 1.5), bore([55.2, 31.0], 1.5)],
            2.0 * round(1.5),
        ),
        (
            "wider than the round",
            4.0,
            1.0,
            vec![bore([53.9, 30.0], 2.0)],
            round(2.0),
        ),
        (
            "a slot along the line",
            2.0,
            6.0,
            vec![slot([52.0, 15.0], [52.0, 30.0], 1.0)],
            long(1.0, 15.0),
        ),
        (
            "a slot out into the flat",
            2.0,
            6.0,
            vec![slot([44.0, 20.0], [54.0, 20.0], 1.0)],
            long(1.0, 10.0),
        ),
        (
            "a square hole",
            2.0,
            6.0,
            vec![block([51.0, 18.0, -5.0], [3.0, 4.0, 60.0])],
            12.0,
        ),
        (
            "a countersink underneath",
            2.0,
            6.0,
            vec![turned(
                [51.0, 20.0],
                &[
                    [0.0, -1.0],
                    [2.5, -1.0],
                    [1.0, 0.5],
                    [1.0, 60.0],
                    [0.0, 60.0],
                ],
            )],
            round(1.0),
        ),
        (
            "a stepped hole",
            2.0,
            6.0,
            vec![turned(
                [51.0, 20.0],
                &[
                    [0.0, -1.0],
                    [1.8, -1.0],
                    [1.8, 0.3],
                    [1.0, 0.3],
                    [1.0, 60.0],
                    [0.0, 60.0],
                ],
            )],
            round(1.0),
        ),
    ];
    let mut wrong = Vec::new();
    for (name, t, r, tools, section) in cases {
        let b = tools.iter().fold(bent(t, r), |b, tool| cut(&b, tool));
        for share in [-0.6, 0.3] {
            let d = share * t;
            let want = vol(&b) + (WIDTH * (60.0 - t) - section) * d;
            if let Some(e) = moved(&b, [10.0, 25.0, t], d, want) {
                wrong.push(format!("{name}, by {d}: {e}"));
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// Volumes integrated apart from the kernel: the sheet's section less the hole's chords. The
/// countersink's cone (radius `1 + 0.3 (z - 1)` from `z = 1` up, about `x = 52`) stands still and
/// opens on the moved top; the level hole (radius 0.4 at `z = 5.4`) goes in through the inside
/// round, or through the flange's flat side once the round has moved down past it.
#[test]
fn a_countersink_and_a_level_hole_keep_their_place_as_the_top_moves() {
    let cone = turned(
        [52.0, 20.0],
        &[[0.0, -1.0], [1.0, -1.0], [1.0, 1.0], [2.5, 6.0], [0.0, 6.0]],
    );
    let level = cylinder([54.0, 20.0, 5.4], [1.0, 0.0, 0.0], 0.4, 20.0);
    let mut wrong = Vec::new();
    for (t, r, tool, want) in [
        (
            2.0,
            6.0,
            &cone,
            [(-0.5, 7_044.562_069_828), (0.5, 9_939.134_940_079)],
        ),
        (
            3.0,
            3.0,
            &level,
            [(-0.9, 10_193.796_361_553), (0.9, 15_323.589_145_734)],
        ),
    ] {
        let b = cut(&bent(t, r), tool);
        for (d, want) in want {
            if let Some(e) = moved(&b, [10.0, 25.0, t], d, want) {
                wrong.push(format!("{t} thick, by {d}: {e}"));
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// The faces on the bend's outside, and the flange's inside: the bottom adds `(50 60 - the hole's
/// section) d`; the flange's inside takes the inside round along `x`, and what the hole loses to
/// it is integrated apart from the kernel.
#[test]
fn every_face_beside_the_bend_moves_with_a_hole_through_it() {
    let b = cut(&bent(2.0, 6.0), &bore([55.0, 25.0], 1.0));
    let mut wrong = Vec::new();
    for d in [-0.6, 0.6] {
        let want = vol(&b) + (WIDTH * 60.0 - PI) * d;
        wrong.extend(moved(&b, [10.0, 25.0, 0.0], d, want).map(|e| format!("bottom {d}: {e}")));
    }
    for (d, want) in [(-0.6, 7_653.510_814_906), (0.6, 9_331.269_638_702)] {
        wrong.extend(moved(&b, [58.0, 25.0, 25.0], d, want).map(|e| format!("flange {d}: {e}")));
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// A hole that ends in the sheet keeps its floor: the sheet's own thickness is added or taken off
/// round it, `(50 (60 - t) - the hole's section) d`.
#[test]
fn a_blind_hole_in_the_bend_keeps_its_floor() {
    let b = cut(
        &bent(2.0, 6.0),
        &cylinder([52.0, 20.0, 1.0], [0.0, 0.0, 1.0], 1.0, 60.0),
    );
    for d in [-0.5, 0.6] {
        let want = vol(&b) + (WIDTH * 58.0 - PI) * d;
        assert_eq!(moved(&b, [10.0, 25.0, 2.0], d, want), None, "by {d}");
    }
}

/// The same sheet with every face on NURBS.
#[test]
fn a_nurbs_sheet_keeps_its_hole_through_the_bend() {
    let b = cut(&bent(3.0, 3.0), &bore([54.6, 20.0], 1.2));
    let twin = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
    for d in [-0.9, 0.9] {
        let want = vol(&b) + (WIDTH * 57.0 - PI * 1.44) * d;
        assert_eq!(moved(&twin, [10.0, 25.0, 3.0], d, want), None, "by {d}");
    }
}

/// The top moved up past the flange's end leaves the round no flange to run into: refused as the
/// sheet without the hole is.
#[test]
fn a_flange_moved_away_whole_is_refused() {
    let sheet = bent(3.0, 3.0);
    let holed = cut(&sheet, &bore([54.6, 20.0], 1.2));
    for (b, drilled) in [(holed, true), (sheet, false)] {
        let made = offset_at(&b, &[([10.0, 25.0, 3.0], 28.0)]);
        assert!(
            matches!(
                made,
                Err(OffsetError::Unsupported(
                    OffsetUnsupported::TopologyChanges { .. }
                ))
            ),
            "{:?}",
            made.err()
        );
        // The direct move takes the inner round off first, which names it: the one the hole runs through as
        // no blend to delete, the whole one as left with no edge to go back on.
        let top = face_at(&b, [10.0, 25.0, 3.0]);
        let by = scx_local::Motion::Offset(mm(28.0));
        let pulled = with_cx(|cx| scx_offset::direct::move_faces(&b, &[top], by, cx));
        let named = pulled.map(|done| vol(&done.body)).unwrap_err();
        // The middle of the round, turned about x 54, z 6.
        let mid = 3.0 * core::f64::consts::FRAC_1_SQRT_2;
        let round = face_at(&b, [54.0 + mid, 25.0, 6.0 - mid]);
        let as_known = match &named {
            OffsetError::Local(LocalError::Unsupported(LocalCause::Delete(
                DeleteUnsupported::NeighbourCount { faces, count: 6 },
            ))) => drilled && *faces == [round],
            OffsetError::Unsupported(OffsetUnsupported::Blend {
                face,
                why: BlendWhy::NoEdge,
            }) => !drilled && *face == round,
            _ => false,
        };
        assert!(as_known, "{drilled}: {named:?}");
    }
}

/// Off every coordinate plane, the hole's wall in the moved sheet comes from its wall before.
#[test]
fn a_hole_through_a_turned_sheets_bend_keeps_its_wall() {
    let turn = Affine::rotation(Point3::ORIGIN, Vec3::new(1.0, 2.0, 3.0), 0.7).unwrap();
    let doc = Document::default();
    let mut draft = cut(&bent(3.0, 3.0), &bore([54.6, 20.0], 1.2)).edit();
    draft.transform(&turn, &doc).unwrap();
    let b = draft.finish(&doc).unwrap().0;
    let at = |x: f64, y: f64, z: f64| {
        let p = turn.apply(Point3::new(x, y, z));
        [p.x, p.y, p.z]
    };
    let top = at(10.0, 25.0, 3.0);
    let wall: FaceId = face_at(&b, at(53.4, 20.0, 1.5));
    for d in [-1.5, 0.9] {
        let want = vol(&b) + (WIDTH * 57.0 - PI * 1.44) * d;
        assert_eq!(moved(&b, top, d, want), None, "by {d}");
        let done =
            with_cx(|cx| offset_faces(&b, &[(face_at(&b, top), mm(d))], Join::Extend, cx)).unwrap();
        let now = face_at(&done.body, at(53.4, 20.0, 1.0));
        let of = done
            .changes
            .faces
            .origins(now)
            .map(|o| o.as_slice().to_vec());
        assert_eq!(of, Some(vec![Origin::Face(wall)]), "by {d}");
    }
}

/// A block's round with a hole through it follows the side beside it: the block drawn at its new
/// width, rounded and drilled the same way.
#[test]
fn a_rounded_edge_with_a_hole_through_it_is_not_left_behind() {
    let s = 0.5_f64.sqrt();
    let part = |y: f64| {
        let b = fillet(&block([0.0; 3], [30.0, y, 12.0]), &[[30.0, y, 6.0]], 4.0);
        cut(&b, &cylinder([20.0, 15.0, 6.0], [s, s, 0.0], 0.5, 60.0))
    };
    for d in [-1.0, 1.0] {
        let b = part(25.0);
        assert_eq!(
            moved(&b, [5.0, 25.0, 9.0], d, vol(&part(25.0 + d))),
            None,
            "by {d}"
        );
    }
}

/// A plate hangs from the flange close over the hole: the drill, run on past the bend by the move
/// and the hole's half width, reaches it. The refusal names the hole.
#[test]
fn a_hole_under_a_plate_close_to_the_bend_is_named() {
    let b = cut(&bent(3.0, 3.0), &bore([54.6, 20.0], 0.8));
    let arm = union(
        &block([53.5, 15.0, 4.0], [2.2, 10.0, 4.0]),
        &block([53.5, 15.0, 7.0], [3.5, 10.0, 1.0]),
    );
    let b = union(&b, &arm);
    let wall = face_at(&b, [53.8, 20.0, 1.5]);
    let made = offset_at(&b, &[([10.0, 25.0, 3.0], -0.6)]);
    assert!(
        matches!(
            &made,
            Err(OffsetError::Unsupported(OffsetUnsupported::Hole { faces, why: HoleWhy::Short }))
                if faces.contains(&wall)
        ),
        "{:?}",
        made.err()
    );
}

/// Another solid over the hole, in the way of the drill as it runs on past the bend, stays as it
/// is: a cube smaller than the bore, one with a hollow, and a plate wider than the bore. Each
/// face of it comes from the face it was.
#[test]
fn another_solid_over_the_hole_stays() {
    let b = cut(&bent(3.0, 3.0), &bore([54.6, 20.0], 0.8));
    let cube = |z: f64| block([54.5, 19.9, z], [0.2; 3]);
    let hollow = cut(&cube(3.7), &block([54.55, 19.95, 3.75], [0.1; 3]));
    let plate = block([50.0, 15.0, 4.0], [5.5, 10.0, 0.5]);
    let ask = ([10.0, 25.0, 3.0], -0.6);
    let alone = offset_at(&b, &[ask]).unwrap();
    for (name, other, size) in [
        ("near", cube(3.7), 0.008),
        ("over", cube(4.0), 0.008),
        ("clear", cube(7.0), 0.008),
        ("hollow", hollow, 0.007),
        ("plate", plate, 27.5),
    ] {
        let both = union(&b, &other);
        assert_eq!(
            moved(&both, ask.0, ask.1, vol(&alone) + size),
            None,
            "{name}"
        );
        let asks = [(face_at(&both, ask.0), mm(ask.1))];
        let done = with_cx(|cx| offset_faces(&both, &asks, Join::Extend, cx)).unwrap();
        for f in both
            .faces()
            .filter(|f| other.faces().any(|g| g.surface() == f.surface()))
        {
            let now = done.changes.faces.kept(f.id());
            assert!(
                matches!(now.as_slice(), &[n] if done.body.face(n).unwrap().surface() == f.surface()),
                "{name}: {:?} is now {now:?}",
                f.id()
            );
        }
    }
}

/// A bore stored as a net in an analytic sheet is read as the cylinder it is only where the
/// operation promotes geometry.
#[test]
fn a_net_bore_is_read_as_a_cylinder_only_where_geometry_is_promoted() {
    let b = cut(&bent(3.0, 3.0), &bore([54.6, 20.0], 1.2));
    let wall = face_at(&b, [53.4, 20.0, 1.5]);
    let net = scx_bodyq::nurbs_twin_of(&b, &[wall]).unwrap().body;
    let want = vol(&b) - (WIDTH * 57.0 - PI * 1.44) * 0.9;
    assert_eq!(moved(&net, [10.0, 25.0, 3.0], -0.9, want), None);
    let settings = Settings::new().with_geometry_promotion_disabled(true);
    let (doc, mut scratch, stop) = (Document::default(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let asks = [(face_at(&net, [10.0, 25.0, 3.0]), mm(-0.9))];
    let made = offset_faces(&net, &asks, Join::Extend, &mut cx);
    assert!(
        matches!(&made, Err(e) if !matches!(e, OffsetError::Unsupported(OffsetUnsupported::Hole { .. }))),
        "{:?}",
        made.map(|d| vol(&d.body))
    );
}

/// A bridge of the same solid over the hole, with a hollow the drill would take whole as it runs
/// on past the bend: the move is refused, and the hole named.
#[test]
fn a_hollow_in_the_drills_way_refuses_the_move() {
    // from the sheet's side, under the moved top, up and over
    let foot = block([45.0, -2.0, 0.5], [2.0, 2.0, 1.5]);
    let post = block([45.0, -2.0, 0.5], [2.0, 1.0, 3.6]);
    let over = block([45.0, -2.0, 3.7], [10.8, 23.0, 0.4]);
    let bridge = union(&union(&foot, &post), &over);
    let bridge = cut(&bridge, &block([54.55, 19.95, 3.85], [0.1; 3]));
    let b = union(&cut(&bent(3.0, 3.0), &bore([54.6, 20.0], 0.8)), &bridge);
    let wall = face_at(&b, [53.8, 20.0, 1.5]);
    let made = offset_at(&b, &[([10.0, 25.0, 3.0], -0.6)]);
    assert!(
        matches!(
            &made,
            Err(OffsetError::Unsupported(OffsetUnsupported::Hole { faces, why: HoleWhy::Swallows }))
                if *faces == [wall]
        ),
        "{:?}",
        made.map(|b| vol(&b))
    );
}

/// A vertex, a wire or a sheet in space, far from the drill, is not lost where another solid is set
/// aside for it: the move is refused and the hole named. A vertex or a wire already keeps the hole
/// from closing.
#[test]
fn what_is_in_space_is_not_lost_when_a_solid_is_set_aside() {
    let doc = Document::default();
    let at = |x: f64| Point3::new(x, 5.0, 20.0);
    let loose = |ends: &[f64]| {
        let mut d = Draft::new();
        let vs: Vec<_> = ends
            .iter()
            .map(|&x| d.add_vertex(VertexRecord::new(at(x))).unwrap())
            .collect();
        let mut shell = ShellRecord::new(RegionId::OUTSIDE);
        match vs[..] {
            [a, b] => {
                let shape = EdgeShape::Curve {
                    curve: Curve::Line(Line::new(at(ends[0]), Vec3::X).unwrap()),
                    interval: Extent1d::new(0.0, ends[1] - ends[0]).unwrap(),
                };
                shell
                    .wires
                    .push(d.add_edge(EdgeGeom::new(shape, [a, b])).unwrap());
            }
            _ => shell.lone_vertices.extend(vs),
        }
        d.add_shell(shell).unwrap();
        d.finish(&doc).unwrap().0
    };
    let slab = block([5.0, 5.0, 20.0], [2.0; 3]);
    let gone: Vec<FaceId> = slab.faces().skip(1).map(scx_brep::Face::id).collect();
    let sheet = slab.without_faces(&gone, &doc).unwrap();
    let b = cut(&bent(3.0, 3.0), &bore([54.6, 20.0], 0.8));
    let both = union(&b, &block([54.5, 19.9, 3.7], [0.2; 3]));
    let wall = face_at(&both, [53.8, 20.0, 1.5]);
    for (name, loose, want) in [
        ("vertex", loose(&[5.0]), HoleWhy::Fill),
        ("wire", loose(&[5.0, 7.0]), HoleWhy::Fill),
        ("sheet", sheet, HoleWhy::OtherSolid),
    ] {
        let body = scx_brep::compound(&[&both, &loose], &doc).unwrap().0;
        let made = offset_at(&body, &[([10.0, 25.0, 3.0], -0.6)]);
        assert!(
            matches!(
                &made,
                Err(OffsetError::Unsupported(OffsetUnsupported::Hole { faces, why }))
                    if *faces == [wall] && *why == want
            ),
            "{name}: {:?}",
            made.map(|b| vol(&b))
        );
    }
}

/// A loose sheet over the hole of a single solid, in the drill's way whole or in part, refuses the
/// move by name. Clear of the drill it stays, and the move builds.
#[test]
fn a_loose_sheet_is_not_drilled_away() {
    let doc = Document::default();
    // the face of a cube that looks up, at height `z`
    let sheet = |[x, y, z]: [f64; 3], size: f64| {
        let cube = block([x, y, z - size], [size; 3]);
        let top = face_at(&cube, [x + size / 2.0, y + size / 2.0, z]);
        let gone: Vec<FaceId> = cube
            .faces()
            .map(scx_brep::Face::id)
            .filter(|&f| f != top)
            .collect();
        cube.without_faces(&gone, &doc).unwrap()
    };
    let b = cut(&bent(3.0, 3.0), &bore([54.6, 20.0], 0.8));
    let wall = face_at(&b, [53.8, 20.0, 1.5]);
    for (at, size, stays) in [
        ([54.5, 19.9, 3.9], 0.2, false),
        ([55.0, 19.9, 3.9], 1.0, false),
        ([5.0, 5.0, 3.9], 0.2, true),
        ([54.5, 19.9, 9.2], 0.2, true),
    ] {
        let loose = sheet(at, size);
        let body = scx_brep::compound(&[&b, &loose], &doc).unwrap().0;
        let asks = [(face_at(&body, [10.0, 25.0, 3.0]), mm(-0.6))];
        for proofs in [Proofs::Prove, Proofs::Sample] {
            match under(proofs, |cx| offset_faces(&body, &asks, Join::Extend, cx)) {
                Ok(done) => {
                    assert!(stays, "{at:?} {proofs:?}: built");
                    assert_eq!(counts(&done.body), counts(&body), "{at:?} {proofs:?}");
                    let has = |v: scx_brep::Vertex<'_>| {
                        done.body.vertices().any(|w| w.point() == v.point())
                    };
                    assert!(loose.vertices().all(has), "{at:?} {proofs:?}");
                }
                Err(OffsetError::Unsupported(OffsetUnsupported::Hole { faces, why })) => {
                    assert!(!stays, "{at:?} {proofs:?}: {why:?}");
                    assert_eq!((faces, why), (vec![wall], HoleWhy::OtherSolid));
                }
                Err(e) => panic!("{at:?} {proofs:?}: {e:?}"),
            }
        }
    }
}

/// A finite rational half-cylinder at each end must not limit the lift
/// or block a new intersection with the opposite end of the plate.
#[test]
fn circular_slot_walls_on_short_nets_turn_and_grow() {
    use scx_local::Motion;
    use scx_surface::Surface;
    let plate = block([-50., -50., 0.], [100., 100., 20.]);
    let tool = slot([-10., 0.], [10., 0.], 10.);
    let b = cut(&plate, &tool);
    let ids: Vec<_> = b
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(ids.len(), 2);
    let top = face_at(&b, [35., 0., 20.]);
    let first = scx_bodyq::nurbs_twin_of(&b, &ids).unwrap().body;
    assert!(
        first
            .faces()
            .any(|f| matches!(f.surface(), Surface::Nurbs(_)))
    );
    with_cx(|cx| {
        for &wall in &ids {
            assert!(
                first
                    .circular_wall(wall, &mut cx.budget(), cx.stop)
                    .is_some()
            );
        }
        let spin = |axis: Vec3| Motion::Rotate {
            point: Point3::new(0., 0., 20.),
            axis: axis.normalized().unwrap(),
            angle: 40_f64.to_radians(),
        };
        for m in [Motion::Offset(mm(12.)), spin(Vec3::X), spin(Vec3::Y)] {
            let expected = scx_offset::direct::move_faces(&b, &[top], m, cx).unwrap();
            let moved = scx_offset::direct::move_faces(&first, &[top], m, cx).unwrap();
            assert_eq!(counts(&moved.body), counts(&expected.body));
            assert!(rel(vol(&moved.body), vol(&expected.body)) < 1e-10);
            assert!(
                scx_check::check(&moved.body, cx, Scope::Full)
                    .unwrap()
                    .is_clean()
            );
            assert!(!moved.changes.faces.kept(top).is_empty());
        }
    });
}

/// Where the carried round reaches the base, its lower half must
/// terminate on the original plane. Keep both caps and the remaining
/// curved skin, with their origins, through the cut.
#[test]
fn round_on_a_slot_is_clipped_at_the_fixed_end() {
    use scx_local::Motion;
    use scx_surface::Surface;
    let plate = block([-50., -50., 0.], [100., 100., 20.]);
    let b = cut(&plate, &slot([-10., 0.], [10., 0.], 10.));
    let b = fillet(&b, &[[0., 10., 20.]], 7.1);
    let top = face_at(&b, [35., 0., 20.]);
    let fixed = face_at(&b, [35., 0., 0.]);
    with_cx(|cx| {
        for (dir, angle) in [
            (Vec3::X, 40_f64),
            (Vec3::X, -40.),
            (Vec3::X, 65.),
            (Vec3::X, 70.),
            (Vec3::Y, 75.),
        ] {
            let m = Motion::Rotate {
                point: Point3::new(0., 0., 20.),
                axis: dir.normalized().unwrap(),
                angle: angle.to_radians(),
            };
            let moved = scx_offset::direct::move_faces(&b, &[top], m, cx).unwrap();
            assert!(
                scx_check::check(&moved.body, cx, Scope::Full)
                    .unwrap()
                    .is_clean()
            );
            let kept = moved.changes.faces.kept(fixed);
            assert!(!kept.is_empty());
            assert!(kept.iter().all(|&id| scx_surface::same_surface(
                moved.body.face(id).unwrap().surface(),
                b.face(fixed).unwrap().surface(),
                &moved.body.bounding_box().unwrap(),
                cx.doc.resolution()
            )));
            assert!(!moved.changes.faces.kept(top).is_empty());
            assert!(
                moved
                    .body
                    .faces()
                    .any(|f| !matches!(f.surface(), Surface::Plane(_) | Surface::Cylinder(_)))
            );
            if dir == Vec3::X {
                assert_floor(&moved.body, &kept, angle.to_radians(), 7.1);
            }
            if angle >= 65. {
                // Both the low wall and the patch it used to carry
                // have left the half-space. The opposite wall stays.
                let (low, high) = if dir == Vec3::X {
                    ([0., -10., 5.], [0., 10., 5.])
                } else {
                    ([20., 0., 5.], [-20., 0., 5.])
                };
                assert!(moved.changes.faces.kept(face_at(&b, low)).is_empty());
                assert!(!moved.changes.faces.kept(face_at(&b, high)).is_empty());
            }
            assert!(vol(&moved.body) > 0.);
        }
    });
}

/// Read the surviving lower section across the middle of the opening.
/// The centre of the descending roll is one radius behind its wall,
/// one radius (measured normally) under the tilted plane. Once even
/// the upper contact is below the base, the hole is open on this side.
fn assert_floor(body: &Brep, base: &[FaceId], angle: f64, r: f64) {
    use scx_num::fmath;
    let zone = body.resolution().zone().mm();
    assert!(body.vertices().all(|v| v.point().z >= -zone));
    let y = 10. + r;
    let h = 20. - y * fmath::tan(angle.abs()) - r / fmath::cos(angle);
    let mut crossings = Vec::new();
    for &id in base {
        for u in body.face(id).unwrap().uses() {
            let e = u.edge();
            let [a, b] = [e.start().point(), e.end().point()];
            if a.x * b.x < 0. && a.y * angle < 0. && b.y * angle < 0. {
                let EdgeShape::Curve {
                    curve: Curve::Line(_),
                    ..
                } = e.shape()
                else {
                    panic!("the middle of the straight run is not straight");
                };
                crossings.push((a.y + (b.y - a.y) * a.x / (a.x - b.x)).abs());
            }
        }
    }
    if h + r * fmath::cos(angle) < 0. {
        assert!(crossings.is_empty(), "{crossings:?}");
    } else {
        assert!(h < 0.);
        let at = y - (r * r - h * h).sqrt();
        assert!(
            crossings.iter().any(|v| (v - at).abs() <= zone),
            "{crossings:?} vs {at}"
        );
        assert!(crossings.iter().all(|v| *v >= at - zone));
    }
}

#[test]
fn mitred_hole_rounds_are_clipped_even_when_a_whole_rail_is_lost() {
    use scx_local::Motion;
    use scx_num::fmath;
    let r = 7.;
    let plate = block([-50., -50., 0.], [100., 100., 20.]);
    let b = cut(&plate, &block([-10., -10., -5.], [20., 20., 30.]));
    let b = fillet(
        &b,
        &[
            [0., -10., 20.],
            [10., 0., 20.],
            [0., 10., 20.],
            [-10., 0., 20.],
        ],
        r,
    );
    let top = face_at(&b, [35., 0., 20.]);
    let fixed = face_at(&b, [35., 0., 0.]);
    with_cx(|cx| {
        let prepared = scx_offset::direct::prepare(&b, &[top], cx).unwrap();
        for (dir, deg) in [
            (Vec3::X, 40_f64),
            (Vec3::X, 65.),
            (Vec3::new(0.8, 0.6, 0.), 60.),
        ] {
            let angle = deg.to_radians();
            let axis = dir.normalized().unwrap();
            let by = Motion::TurnThenShift {
                point: Point3::ORIGIN,
                axis,
                angle,
                shift: Vec3::new(
                    -dir.y * fmath::sin(angle),
                    dir.x * fmath::sin(angle),
                    1. - fmath::cos(angle),
                ) * 20.,
            };
            let moved = scx_offset::direct::move_faces(&b, &[top], by, cx).unwrap();
            assert!(
                scx_check::check(&moved.body, cx, Scope::Full)
                    .unwrap()
                    .is_clean()
            );
            let repeated = prepared.apply(by, cx).unwrap();
            assert_eq!(counts(&moved.body), counts(&repeated.body));
            assert_eq!(vol(&moved.body), vol(&repeated.body));
            let lower = moved.changes.faces.kept(fixed);
            assert_eq!(lower, repeated.changes.faces.kept(fixed));
            assert!(!lower.is_empty());
            assert!(!moved.changes.faces.kept(top).is_empty());
            if dir == Vec3::X {
                assert_floor(&moved.body, &lower, angle, r);
            }
            assert!(vol(&moved.body) > 0.);
        }
    });
}

/// The existence of a hole alone does not licence losing the outside
/// belt. A prepared sample keeps every support or refuses it.
#[test]
fn an_opening_does_not_relax_a_prepared_outer_rim() {
    use scx_local::Motion;
    use scx_surface::Surface;
    let plate = block([-20., -20., 0.], [40., 40., 20.]);
    let b = cut(&plate, &block([-4., -4., -5.], [8., 8., 30.]));
    let picks: Vec<_> = [4., 20.]
        .into_iter()
        .flat_map(|x| [[0., -x, 20.], [x, 0., 20.], [0., x, 20.], [-x, 0., 20.]])
        .collect();
    let b = fillet(&b, &picks, 2.);
    let top = face_at(&b, [12., 0., 20.]);
    with_cx(|cx| {
        let prepared = scx_offset::direct::prepare(&b, &[top], cx).unwrap();
        let about = |d: f64| Motion::Rotate {
            point: Point3::new(0., 0., 20.),
            axis: Vec3::X.normalized().unwrap(),
            angle: d.to_radians(),
        };
        assert!(matches!(
            prepared.apply(about(70.), cx),
            Err(OffsetError::Unsupported(_))
        ));
        let next = prepared.apply(about(10.), cx).unwrap();
        let mut count = 0;
        for f in b
            .faces()
            .filter(|f| matches!(f.surface(), Surface::Cylinder(_)))
        {
            count += 1;
            assert_eq!(next.changes.faces.kept(f.id()).len(), 1);
        }
        assert_eq!(count, 8);
        assert!(
            scx_check::check(&next.body, cx, Scope::Full)
                .unwrap()
                .is_clean()
        );
    });
}

/// The low arc of the rolling centre folds below the floor. The
/// exposed portion of that same cylinder must retain its contacts.
#[test]
fn a_fold_beyond_the_floor_keeps_the_visible_part_of_the_round() {
    use scx_local::Motion;
    use scx_num::fmath;
    let plate = block([-50., -50., 0.], [100., 100., 20.]);
    let b = cut(&plate, &slot([-10., 0.], [10., 0.], 10.));
    let r = 7.1;
    let b = fillet(&b, &[[0., 10., 20.]], r);
    let top = face_at(&b, [35., 0., 20.]);
    let bottom = face_at(&b, [35., 0., 0.]);
    with_cx(|cx| {
        // Include a shortened tangent flat and a mitre that would
        // run outside the plate if its reach were not bounded.
        for (x, y, degrees, sign) in [
            (0.8, 0.6, 75_f64, 1.),
            (0.8, 0.6, 75., -1.),
            (
                fmath::cos(15_f64.to_radians()),
                fmath::sin(15_f64.to_radians()),
                75.,
                1.,
            ),
            (
                fmath::cos(55_f64.to_radians()),
                fmath::sin(55_f64.to_radians()),
                68.,
                1.,
            ),
            (
                fmath::cos(20_f64.to_radians()),
                fmath::sin(20_f64.to_radians()),
                68.,
                1.,
            ),
        ] {
            let angle = degrees.to_radians();
            let (sin, cos) = (fmath::sin(angle), fmath::cos(angle));
            let axis = Vec3::new(x, y, 0.).normalized().unwrap();
            let m = Motion::Rotate {
                point: Point3::new(0., 0., 20.),
                axis,
                angle: angle * sign,
            };
            let moved = scx_offset::direct::move_faces(&b, &[top], m, cx).unwrap();
            let wall = face_at(&b, [sign * 20., 0., 5.]);
            if (x - y) * 10. * sin > 20. * cos {
                let flat = face_at(&b, [0., -sign * 10., 5.]);
                assert!(moved.changes.faces.kept(flat).is_empty());
            }
            let ids = moved.changes.faces.kept(wall);
            assert_eq!(ids.len(), 1);
            let kept = moved.body.face(ids[0]).unwrap();
            assert!(scx_surface::same_surface(
                kept.surface(),
                b.face(wall).unwrap().surface(),
                &moved.body.bounding_box().unwrap(),
                cx.doc.resolution()
            ));
            let floor = moved.changes.faces.kept(bottom);
            assert_eq!(floor.len(), 1);
            let base = moved.body.face(floor[0]).unwrap();
            assert!(scx_surface::same_surface(
                base.surface(),
                b.face(bottom).unwrap().surface(),
                &moved.body.bounding_box().unwrap(),
                cx.doc.resolution()
            ));
            assert!(
                scx_check::check(&moved.body, cx, Scope::Full)
                    .unwrap()
                    .is_clean()
            );
            let tol = moved.body.resolution().zone().mm();
            // The ball centre is on the bore offset and one radius
            // under the moving plane. At contact on the wall its
            // height is zero, at contact on the lid it is -r cos.
            for (height, reach, shift) in [(0., 10., 0.), (-r * cos, 10. + r, r * sin)] {
                let d = ((20. - height) * cos - r - 10. * y * sin) / ((10. + r) * sin);
                let a = reach * d + shift;
                let b = reach * (1. - d * d).sqrt();
                let p = Point3::new(sign * (10. + y * a + x * b), sign * (-x * a + y * b), 0.);
                let error = base
                    .uses()
                    .map(|u| {
                        (u.edge().start().point() - p)
                            .length()
                            .min((u.edge().end().point() - p).length())
                    })
                    .fold(f64::INFINITY, f64::min);
                assert!(error <= tol, "{error} > {tol} at {p:?}");
            }
            assert!(moved.body.vertices().all(|v| v.point().z >= -tol));
            assert!(vol(&moved.body) > 0.);
        }
    });
}

/// A large tilted ball fits the available stock with its true axial
/// reach. The temporary mitre must neither cut into the outer wall
/// nor leave the low cylinder or its auxiliary roll in the result.
#[test]
fn the_projection_of_a_large_slot_round_fits_the_stock() {
    use scx_local::Motion;
    use scx_num::fmath;
    let plate = block([-50., -50., 0.], [100., 100., 20.]);
    let b = cut(&plate, &slot([-16., 0.], [16., 0.], 6.));
    let b = fillet(&b, &[[0., 6., 20.]], 8.);
    let top = face_at(&b, [35., 0., 20.]);
    let bottom = face_at(&b, [35., 0., 0.]);
    let low = face_at(&b, [22., 0., 4.]);
    let high = face_at(&b, [-22., 0., 4.]);
    with_cx(|cx| {
        let azimuth = 60_f64.to_radians();
        let m = Motion::Rotate {
            point: Point3::new(0., 0., 20.),
            axis: Vec3::new(fmath::cos(azimuth), fmath::sin(azimuth), 0.)
                .normalized()
                .unwrap(),
            angle: 68_f64.to_radians(),
        };
        let out = scx_offset::direct::move_faces(&b, &[top], m, cx).unwrap();
        assert!(out.changes.faces.kept(low).is_empty());
        for f in [top, bottom, high] {
            assert!(!out.changes.faces.kept(f).is_empty());
        }
        let zone = out.body.resolution().zone().mm();
        assert!(out.body.vertices().all(|v| v.point().z >= -zone));
        assert!(
            scx_check::check(&out.body, cx, Scope::Full)
                .unwrap()
                .is_clean()
        );
        assert!(vol(&out.body) > 0.);
    });
}
