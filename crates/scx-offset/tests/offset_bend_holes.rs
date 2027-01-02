// Written for solidcorex. Apache-2.0.
//! A bent sheet's face moved with holes through the bend: the bend's rounds follow the face and
//! each hole keeps its axis, its size and its walls, as if it were drilled after the move
//! (solidcore's `offset_bent_sheet.rs`, #37621; row PF9349).

#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;

use scx_brep::op::{Cx, Done, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeShape, FaceId, Origin, RegionId, ShellRecord, VertexRecord,
};
use scx_check::{Class, Scope};
use scx_curve::{Curve, Line};
use scx_local::{DeleteUnsupported, LocalCause, LocalError};
use scx_make::Turn;
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{BlendWhy, HoleWhy, Join, OffsetError, OffsetUnsupported, offset_faces};
use scx_planar::{Region, Segment, Sense};

use crate::sc_b12::{
    block, counts, cut, cylinder, extrude_in, extrude_xy, face_at, fillet, frame, mm, offset_at,
    p2, polygon, rel, solid_shells, union, vol, with_cx,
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

/// The work that move says is the least limit that makes it: the nets the hole is found on are in it, and a
/// net left unread for want of budget is no answer about the hole.
#[test]
fn a_net_bore_moves_on_the_work_it_says() {
    let b = cut(&bent(3.0, 3.0), &bore([54.6, 20.0], 1.2));
    let wall = face_at(&b, [53.4, 20.0, 1.5]);
    let net = scx_bodyq::nurbs_twin_of(&b, &[wall]).unwrap().body;
    let asks = [(face_at(&net, [10.0, 25.0, 3.0]), mm(-0.9))];
    let doc = Document::default();
    let run = |grant: u64| {
        let mut own = PlainCx::with_budget(grant);
        let made = offset_faces(&net, &asks, Join::Extend, &mut own.cx(&doc));
        // counted only: nothing is made of the report here
        made.map(|Done { body, report, .. }| (vol(&body).to_bits(), report.work))
            .map_err(|e| e.kind())
    };
    let (whole, work) = run(u64::MAX).unwrap();
    assert_eq!(run(work), Ok((whole, work)));
    assert_eq!(run(work - 1), Err(ErrorKind::Exhausted));
}

/// A bridge of the same solid over the hole, with a hollow the drill would take whole as it runs
/// on past the bend: the move is refused, and the hole named.
#[test]
fn a_hollow_in_the_drills_way_refuses_the_move() {
    // from the sheet's side, under the moved top, up and over
    let bridge = bridge_over_the_hole(3.7, 0.4);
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

/// A bridge of the sheet's solid from its near side up and over the hole, its underside at `z`,
/// `t` thick.
fn bridge_over_the_hole(z: f64, t: f64) -> Brep {
    let foot = block([45.0, -2.0, 0.5], [2.0, 2.0, 1.5]);
    let post = block([45.0, -2.0, 0.5], [2.0, 1.0, z + t - 0.5]);
    let over = block([45.0, -2.0, z], [10.8, 23.0, t]);
    union(&union(&foot, &post), &over)
}

/// A strip of the section `pts` (x, z) from y = 15 to 25.
fn strip(pts: &[[f64; 2]]) -> Brep {
    let f = frame([0.0, 25.0, 0.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    extrude_in(&f, polygon(pts), Vec::new(), 0.0, 10.0)
}

/// A strip `t` thick that comes out of the sheet's top at x = 45 and rises by `slope` over the hole.
fn ramp_over_the_hole(slope: f64, t: f64) -> Brep {
    let z = |x: f64| 3.0 + slope * (x - 45.0);
    let low = 45.0 - 2.0 / slope;
    strip(&[
        [low, z(low)],
        [55.9, z(55.9)],
        [55.9, z(55.9) + t],
        [low, z(low) + t],
    ])
}

/// The drill, run on past the bend, would open a second wall of the same solid: the move is refused
/// and the hole named. A bridge from the sheet's side, over the hole or under it, is told by its
/// faces, none of them beside the hole's mouths, and by its walls being a second piece; a ramp out of
/// the top, on faces beside a mouth, by its walls alone; and the top of a low flange, which the
/// bore breaks out of as the flange's inside moves out over the hole, by that face alone: the walls
/// are one piece.
#[test]
fn a_second_wall_in_the_drills_way_refuses_the_move() {
    let drilled = cut(&bent(3.0, 3.0), &bore([54.6, 20.0], 0.8));
    let under = union(
        &union(
            &block([45.0, -2.0, 1.0], [2.0, 2.0, 1.0]),
            &block([45.0, -2.0, -0.9], [2.0, 1.0, 2.9]),
        ),
        &block([45.0, -2.0, -0.9], [10.8, 23.0, 0.2]),
    );
    let low = cut(
        &bent(3.0, 3.0),
        &block([50.0, -1.0, 6.6], [20.0, 60.0, 30.0]),
    );
    let (top, hole) = (([10.0, 25.0, 3.0], -0.6), [53.8, 20.0, 1.5]);
    let mut wrong = Vec::new();
    for (name, b, ask, hole) in [
        (
            "bridge",
            union(&drilled, &bridge_over_the_hole(3.7, 0.2)),
            top,
            hole,
        ),
        ("bridge under", union(&drilled, &under), top, hole),
        (
            "ramp",
            union(&drilled, &ramp_over_the_hole(0.1, 0.15)),
            top,
            hole,
        ),
        (
            "low flange",
            cut(&low, &bore([55.6, 20.0], 1.2)),
            ([57.0, 25.0, 6.3], 1.0),
            [54.4, 20.0, 1.5],
        ),
    ] {
        assert_eq!(solid_shells(&b), 1, "{name}");
        let wall = face_at(&b, hole);
        let made = offset_at(&b, &[ask]);
        if !matches!(
            &made,
            Err(OffsetError::Unsupported(OffsetUnsupported::Hole { faces, why: HoleWhy::SecondWall }))
                if *faces == [wall]
        ) {
            wrong.push(format!("{name}: {:?}", made.map(|m| vol(&m) - vol(&b))));
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// A bridge and a ramp out of the drill's reach, which ends 4.75 up: the hole is drilled in the sheet
/// alone.
#[test]
fn a_second_wall_past_the_drills_reach_stays_whole() {
    let drilled = cut(&bent(3.0, 3.0), &bore([54.6, 20.0], 0.8));
    let (at, d) = ([10.0, 25.0, 3.0], -0.6);
    // the top lowered by 0.6 lays 0.6 / 0.4 more of the ramp's length bare, 0.3 thick and 10 wide
    for (name, over, more) in [
        ("bridge", bridge_over_the_hole(5.0, 0.4), 0.0),
        ("ramp", ramp_over_the_hole(0.4, 0.3), 4.5),
    ] {
        let b = union(&drilled, &over);
        let want = vol(&b) + (WIDTH * 57.0 - PI * 0.64) * d + more;
        assert_eq!(moved(&b, at, d, want), None, "{name}");
    }
}
