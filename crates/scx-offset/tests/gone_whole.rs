// Written for solidcorex. Apache-2.0.
//! What an operation leaves of a lump, and what the lumps beside it have to do with it: an end
//! pushed right through its own body leaves nothing and is refused by name, never a body of no
//! faces (row PF8394), and a lump's drafted sides close over it whatever else the body holds
//! (row PF8395).
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Removal, Removed, Scratch, Settings, WarningKind};
use scx_brep::{
    Brep, Document, EdgeGeom, EdgeId, EdgeShape, FaceId, RegionId, ShellRecord, VertexId,
    VertexRecord, compound,
};
use scx_curve::{Curve, Line};
use scx_local::{LocalError, LocalRefusal, Motion, MoveRefusal};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, OffsetError, direct, offset_faces};
use scx_planar::{Region, Segment};
use scx_surface::{Plane, Surface};

fn mm(v: f64) -> Length {
    Length::from_mm(v)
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
fn at(p: [f64; 3]) -> Frame {
    Frame::new(Point3::new(p[0], p[1], p[2]), Vec3::Z, Vec3::X).unwrap()
}
fn block(lo: [f64; 3], size: [f64; 3]) -> Brep {
    made(|cx| scx_make::block(&at(lo), size.map(mm), cx).unwrap().body)
}
fn rod(p: [f64; 3], r: f64, h: f64) -> Brep {
    made(|cx| scx_make::cylinder(&at(p), mm(r), mm(h), cx).unwrap().body)
}
fn both(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    made(|cx| boolean(a, b, op, cx).unwrap().body)
}
fn split_rod() -> Brep {
    // the union of two halves keeps the wall in two faces
    let left = both(
        &rod([0.0; 3], 5.0, 20.0),
        &block([0.0, -9.0, -1.0], [9.0, 18.0, 22.0]),
        BooleanOp::Subtract,
    );
    let right = both(
        &rod([0.0; 3], 5.0, 20.0),
        &block([-9.0, -9.0, -1.0], [9.0, 18.0, 22.0]),
        BooleanOp::Subtract,
    );
    both(&left, &right, BooleanOp::Union)
}
fn nets(b: &Brep) -> Brep {
    scx_bodyq::nurbs_twin(b, &[]).unwrap().body
}
fn vol(b: &Brep) -> f64 {
    let accuracy = RelAccuracy::new(1e-9).unwrap();
    let (budget, stop) = (&mut Budget::new(1 << 40), Stop::new());
    volume(b, accuracy, &mut Scratch::new(), budget, &stop)
        .unwrap()
        .value
}

/// Asserts `b` is clean and holds `want` in `faces` faces.
fn holds(b: &Brep, want: f64, faces: usize, what: &str) {
    let v = vol(b);
    assert!((v - want).abs() < 1e-7 * want, "{what}: {v} for {want}");
    assert_eq!(b.faces().len(), faces, "{what}");
    let full = made(|cx| scx_check::check(b, cx, scx_check::Scope::Full)).unwrap();
    assert!(full.is_clean(), "{what}: {full:?}");
}

/// The end at z 20 of the lump that stands about the origin.
fn end(b: &Brep) -> FaceId {
    let at_end = |p: Point3| p.z > 20.0 - 1e-6 && p.x < 25.0;
    b.faces()
        .find(|f| f.uses().all(|u| at_end(u.start().point())))
        .unwrap()
        .id()
}

/// `end` pushed in by `by` through each public way, under each kind of proof.
fn pushed(b: &Brep, by: f64) -> Vec<(String, Result<Brep, String>)> {
    let f = end(b);
    let shift = Motion::Translate(Vec3::new(0.0, 0.0, -by));
    let level = Motion::Offset(mm(-by));
    let mut out = Vec::new();
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for (name, by) in [("shift", shift), ("level", level)] {
            let r = with(proofs, |cx| direct::move_faces(b, &[f], by, cx));
            let r = r.map(|d| d.body).map_err(|e| match e {
                OffsetError::NoSolid => "gone".to_owned(),
                e => format!("{e:?}"),
            });
            out.push((format!("direct {name} {proofs:?}"), r));
            let r = with(proofs, |cx| scx_local::move_faces(b, &[f], by, cx));
            let r = r.map(|d| d.body).map_err(|e| match e {
                LocalError::Refused(LocalRefusal::Move(MoveRefusal::NoSolid { faces })) => {
                    assert_eq!(faces, [f]);
                    "gone".to_owned()
                }
                e => format!("{e:?}"),
            });
            out.push((format!("local {name} {proofs:?}"), r));
        }
        let asks = [(f, mm(-by))];
        let r = with(proofs, |cx| offset_faces(b, &asks, Join::Extend, cx));
        let r = r.map(|d| d.body).map_err(|e| match e {
            // The offset names the room there is where it can.
            OffsetError::NoSolid | OffsetError::NoRoom { .. } => "gone".to_owned(),
            e => format!("{e:?}"),
        });
        out.push((format!("offset {proofs:?}"), r));
    }
    out
}

/// The body's own length, the resolution's tenth either side of it, and past it.
const THROUGH: [f64; 4] = [20.0 - 1e-6, 20.0, 20.0 + 1e-6, 24.0];

#[test]
fn an_end_pushed_through_its_own_body_is_no_solid() {
    let cone = |r: [f64; 2]| {
        made(|cx| scx_make::cone(&at([0.0; 3]), r.map(mm), mm(20.0), cx))
            .unwrap()
            .body
    };
    // 20 x 20 on the floor, 12 x 12 at z 20
    let lying = Frame::new(Point3::ORIGIN, Vec3::X, Vec3::Y).unwrap();
    let span = [mm(4.0), mm(16.0)];
    let tapered = made(|cx| scx_make::wedge(&lying, [mm(20.0); 3], span, span, cx)).unwrap();
    let plain = rod([0.0; 3], 5.0, 20.0);
    let bore = rod([0.0, 0.0, -1.0], 2.0, 22.0);
    let bored = both(&plain, &bore, BooleanOp::Subtract);
    for (name, b) in [
        ("rod", plain),
        ("rod of two walls", split_rod()),
        ("bored rod", bored),
        ("cone", cone([5.0, 3.0])),
        ("flaring cone", cone([3.0, 5.0])),
        ("tapered block", tapered.body),
    ] {
        for (kind, b) in [("", &b), (" of nets", &nets(&b))] {
            for by in THROUGH {
                for (way, r) in pushed(b, by) {
                    let r = r.map(|b| b.faces().len());
                    assert_eq!(r, Err("gone".to_owned()), "{name}{kind} {by} {way}");
                }
            }
        }
    }
}

#[test]
fn a_lump_pushed_through_itself_leaves_the_other() {
    let near = rod([0.0; 3], 5.0, 20.0);
    let far = rod([30.0, 0.0, 0.0], 5.0, 30.0);
    let b = both(&near, &far, BooleanOp::Union);
    for (kind, b) in [("", &b), (" of nets", &nets(&b))] {
        for by in THROUGH {
            for (way, r) in pushed(b, by) {
                holds(&r.unwrap(), 750.0 * PI, 3, &format!("{by}{kind} {way}"));
            }
        }
    }
}

/// The upright plane sides standing between `x` of `from`.
fn sides(b: &Brep, from: core::ops::Range<f64>) -> Vec<FaceId> {
    b.faces()
        .filter(|f| matches!(f.surface(), Surface::Plane(p) if p.frame().z().z.abs() < 1e-9))
        .filter(|f| f.uses().all(|u| from.contains(&u.start().point().x)))
        .map(scx_brep::Face::id)
        .collect()
}

/// `a` by `b` on the floor and `h` tall, its sides leaning in by `angle` till they meet.
fn leant([a, b, h]: [f64; 3], angle: f64) -> f64 {
    let t = fmath::tan(angle);
    let h = h.min(0.5 * a.min(b) / t);
    a * b * h - (a + b) * t * h * h + 4.0 / 3.0 * t * t * h * h * h
}

#[test]
fn a_lumps_sides_close_over_it_beside_another_as_alone() {
    let size = [10.0, 20.0, 30.0];
    let one = block([0.0; 3], size);
    let floor = Plane::new(at([0.0; 3]));
    let z = Vec3::Z.normalized().unwrap();
    // The other lump, its volume and faces.
    let others = [
        ("none", None),
        ("small", Some((block([50.0, 0.0, 0.0], [5.0; 3]), 125.0, 6))),
        ("near", Some((block([11.0, 0.0, 0.0], [5.0; 3]), 125.0, 6))),
        ("over", Some((block([0.0, 0.0, 70.0], [5.0; 3]), 125.0, 6))),
        (
            "rod",
            Some((rod([60.0, 0.0, 0.0], 5.0, 20.0), 500.0 * PI, 3)),
        ),
    ];
    for angle in [0.1, 0.5] {
        // Leant by 0.5 they meet in a ridge under the top, which goes.
        let faces = if angle > 0.3 { 5 } else { 6 };
        let mut alone = None;
        for (name, other) in &others {
            let (b, v, n) = match other {
                Some((o, v, n)) => (both(&one, o, BooleanOp::Union), *v, *n),
                None => (one.clone(), 0.0, 0),
            };
            let f: Vec<_> = sides(&b, -1.0..10.5)
                .into_iter()
                .filter(|&f| {
                    b.face(f)
                        .unwrap()
                        .uses()
                        .all(|u| u.start().point().z < 60.0)
                })
                .collect();
            assert_eq!(f.len(), 4);
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let what = format!("{name} {angle} {proofs:?}");
                let offset = with(proofs, |cx| {
                    scx_offset::draft_faces(
                        &b,
                        &f,
                        &floor,
                        z,
                        scx_local::DraftAngle::FromPull(angle),
                        cx,
                    )
                })
                .unwrap();
                let local = with(proofs, |cx| {
                    scx_local::draft_faces(
                        &b,
                        &f,
                        &floor,
                        z,
                        scx_local::DraftAngle::FromPull(angle),
                        cx,
                    )
                })
                .unwrap();
                let want = leant(size, angle) + v;
                holds(&offset.body, want, faces + n, &what);
                holds(&local.body, want, faces + n, &what);
                // What is said of the lost top is what is said of it alone.
                let said = local.report.warnings.iter().filter_map(|w| match w.kind {
                    WarningKind::EndedShort {
                        at, reached, what, ..
                    } => Some((at, reached, what)),
                    _ => None,
                });
                let said: Vec<_> = said.collect();
                assert_eq!(said.len(), usize::from(angle > 0.3), "{what}");
                assert_eq!(*alone.get_or_insert_with(|| said.clone()), said, "{what}");
            }
        }
    }
}

#[test]
fn each_lump_drafted_closes_or_keeps_its_top_by_itself() {
    let (thin, wide) = ([10.0, 20.0, 30.0], [40.0, 40.0, 10.0]);
    let floor = Plane::new(at([0.0; 3]));
    let z = Vec3::Z.normalized().unwrap();
    for (second, faces) in [(wide, 11), (thin, 10)] {
        let b = both(
            &block([0.0; 3], thin),
            &block([50.0, 0.0, 0.0], second),
            BooleanOp::Union,
        );
        let f = sides(&b, -1.0..99.0);
        assert_eq!(f.len(), 8);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let done = with(proofs, |cx| {
                scx_offset::draft_faces(&b, &f, &floor, z, scx_local::DraftAngle::FromPull(0.5), cx)
            })
            .unwrap();
            let want = leant(thin, 0.5) + leant(second, 0.5);
            holds(&done.body, want, faces, &format!("{second:?} {proofs:?}"));
        }
    }
}

/// The bar's flat leans out by 0.3 rad about its foot and leaves the bar on the way up, so the
/// round wall comes back over it.
#[test]
fn a_bars_flat_runs_out_past_its_rim_beside_another_lump_as_alone() {
    let bar = flat_bar();
    let floor = Plane::new(at([0.0; 3]));
    let z = Vec3::Z.normalized().unwrap();
    // The bar less the segment past x = 3 + z tan 0.3, integrated over z until x = 5.
    let (r, tan) = (5.0_f64, fmath::tan(0.3));
    // The first moment past a chord at x is 2/3 h^3 with h its half length, and the area is
    // r^2 acos(x / r) - x h; the wedge is (moment - 3 area) / tan.
    let h = (r * r - 9.0).sqrt();
    let area = r * r * fmath::acos(3.0 / r) - 3.0 * h;
    let want = PI * r * r * 20.0 - (2.0 / 3.0 * h * h * h - 3.0 * area) / tan;
    let small = block([50.0, 0.0, 0.0], [5.0; 3]);
    // In front of the leaning plane, where the cut would take it off with the bar's own.
    let front = block([20.0, 0.0, 0.0], [5.0; 3]);
    for (name, other) in [
        ("none", None),
        ("aside", Some(small)),
        ("front", Some(front)),
    ] {
        let b = other
            .as_ref()
            .map_or_else(|| bar.clone(), |o| both(&bar, o, BooleanOp::Union));
        let (v, n) = if other.is_some() {
            (125.0, 6)
        } else {
            (0.0, 0)
        };
        let f = sides(&b, 2.9..3.1);
        assert_eq!(f.len(), 1);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let done = with(proofs, |cx| {
                scx_offset::draft_faces(
                    &b,
                    &f,
                    &floor,
                    z,
                    scx_local::DraftAngle::FromPull(-0.3),
                    cx,
                )
            })
            .unwrap();
            holds(&done.body, want + v, 4 + n, &format!("{name} {proofs:?}"));
            for g in b.faces().map(scx_brep::Face::id) {
                let kept = done.changes.faces.kept(g);
                assert_eq!(kept.len(), 1, "{name} {proofs:?} {g:?}: {kept:?}");
                assert!(done.body.face(kept[0]).is_some(), "{name} {proofs:?} {g:?}");
            }
        }
    }
}

/// A bar of radius 5 and 20 tall, cut flat at x 3.
fn flat_bar() -> Brep {
    let away = block([3.0, -9.0, -1.0], [9.0, 18.0, 40.0]);
    both(&rod([0.0; 3], 5.0, 20.0), &away, BooleanOp::Subtract)
}

/// `b` and a 1 x 1 sheet at x 70, on its own.
fn and_sheet(b: &Brep) -> (Brep, FaceId) {
    let doc = Document::default();
    let p = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];
    let side = |i: usize| {
        let at = |i: usize| Point2::new(p[i % 4][0], p[i % 4][1]);
        Segment::line(at(i), at(i + 1))
    };
    let square = Region::new((0..4).map(side).collect(), vec![], doc.resolution()).unwrap();
    let sheet = made(|cx| scx_make::sheet(&[square], &at([70.0, 0.0, 0.0]), cx)).unwrap();
    let was: Vec<_> = b.faces().map(scx_brep::Face::id).collect();
    let all = compound(&[b, &sheet.body], &doc).unwrap().0;
    let f = all.faces().map(scx_brep::Face::id);
    let f = f.into_iter().find(|f| !was.contains(f)).unwrap();
    (all, f)
}

/// `b` with a wire of one 1 mm edge at x 70.
fn and_wire(b: &Brep) -> (Brep, EdgeId) {
    let mut d = b.edit();
    let ends = [70.0, 71.0].map(|x| {
        d.add_vertex(VertexRecord::new(Point3::new(x, 0.0, 0.0)))
            .unwrap()
    });
    let line = Line::new(Point3::new(70.0, 0.0, 0.0), Vec3::X).unwrap();
    let shape = EdgeShape::Curve {
        curve: Curve::Line(line),
        interval: Extent1d::new(0.0, 1.0).unwrap(),
    };
    let e = d.add_edge(EdgeGeom::new(shape, ends)).unwrap();
    let mut shell = ShellRecord::new(RegionId::OUTSIDE);
    shell.wires.push(e);
    d.add_shell(shell).unwrap();
    (d.finish(&Document::default()).unwrap().0, e)
}

/// `b` with a vertex alone at x 70.
fn and_vertex(b: &Brep) -> (Brep, VertexId) {
    let mut d = b.edit();
    let v = d
        .add_vertex(VertexRecord::new(Point3::new(70.0, 0.0, 0.0)))
        .unwrap();
    let mut shell = ShellRecord::new(RegionId::OUTSIDE);
    shell.lone_vertices.push(v);
    d.add_shell(shell).unwrap();
    (d.finish(&Document::default()).unwrap().0, v)
}

/// A loose sheet, wire or vertex in the drafted body is never lost: it is in the result, as its
/// history says, or the draft is refused.
#[test]
fn a_draft_keeps_what_lies_loose_in_the_body_or_is_refused() {
    let floor = Plane::new(at([0.0; 3]));
    let z = Vec3::Z.normalized().unwrap();
    let far = block([50.0, 0.0, 0.0], [5.0; 3]);
    let tall = block([0.0; 3], [10.0, 20.0, 30.0]);
    // The bar's flat runs out past its rim, the block's sides close under its top.
    for (name, lump, x, count, angle, builds) in [
        ("bar", flat_bar(), 2.9..3.1, 1, -0.3, false),
        ("block", tall, -1.0..10.5, 4, 0.5, true),
    ] {
        let two = both(&lump, &far, BooleanOp::Union);
        for (beside, b) in [("alone", &lump), ("beside a lump", &two)] {
            let f = sides(b, x.clone());
            assert_eq!(f.len(), count);
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let draft = |b: &Brep| {
                    with(proofs, |cx| {
                        scx_local::draft_faces(
                            b,
                            &f,
                            &floor,
                            z,
                            scx_local::DraftAngle::FromPull(angle),
                            cx,
                        )
                    })
                };
                let what = format!("{name} {beside} {proofs:?}");
                let clean = draft(b).unwrap().body;
                let (with_sheet, sheet) = and_sheet(b);
                let (with_wire, wire) = and_wire(b);
                let (with_vertex, vertex) = and_vertex(b);
                let sheet = draft(&with_sheet).map(|d| {
                    let kept = d.changes.faces.kept(sheet);
                    assert!(
                        matches!(kept[..], [g] if d.body.face(g).is_some()),
                        "{what}"
                    );
                    d.body
                });
                let wire = draft(&with_wire).map(|d| {
                    let kept = d.changes.edges.kept(wire);
                    assert!(
                        matches!(kept[..], [e] if d.body.edge(e).is_some()),
                        "{what}"
                    );
                    d.body
                });
                let vertex = draft(&with_vertex).map(|d| {
                    let kept = d.changes.vertices.kept(vertex);
                    assert!(
                        matches!(kept[..], [v] if d.body.vertex(v).is_some()),
                        "{what}"
                    );
                    d.body
                });
                for (loose, r, faces) in [
                    ("sheet", sheet, 1),
                    ("wire", wire, 0),
                    ("vertex", vertex, 0),
                ] {
                    assert_eq!(r.is_ok(), builds, "{what} {loose}: {:?}", r.err());
                    if let Ok(r) = r {
                        assert_eq!(r.faces().len(), clean.faces().len() + faces, "{what}");
                    }
                }
            }
        }
    }
}

/// A feature the body left out before is on the result's list once, though the bar and the lump
/// beside it are parted and joined again.
#[test]
fn a_bar_drafted_beside_a_lump_lists_an_older_removal_once() {
    let small = block([50.0, 0.0, 0.0], [5.0; 3]);
    let mut d = both(&flat_bar(), &small, BooleanOp::Union).edit();
    let noted = Removed {
        how: Removal::Collapsed,
        area: 2.0,
        bound: 3e-6,
        owed: None,
    };
    d.note_removed(noted);
    let b = d.finish(&Document::default()).unwrap().0;
    let f = sides(&b, 2.9..3.1);
    let floor = Plane::new(at([0.0; 3]));
    let z = Vec3::Z.normalized().unwrap();
    let done = made(|cx| {
        scx_local::draft_faces(&b, &f, &floor, z, scx_local::DraftAngle::FromPull(-0.3), cx)
    })
    .unwrap();
    assert_eq!(done.body.removed(), [noted]);
}
