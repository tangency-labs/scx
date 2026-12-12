// Written for solidcorex. Apache-2.0.
//! SolidCraft's kernel `surface_trim.rs`, `splitface.rs` and `surfaces.rs` trim, split and
//! face-removal tests (PF3018, batch B23), restated on [`trim`], [`trim_by`], [`split`] and
//! [`remove_faces`] with the sheets made by `scx-make` (here, since `scx-boolean` cannot reach
//! the makers). SolidCraft keeps a side by a point; scx keeps the regions points pick, so a side
//! of several regions is picked by a point in each. Every expected value is a closed form.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use crate::common;

use core::f64::consts::PI;

use common::{class, doc, mm, plain, rel, total_area, with_cx};
use scx_boolean::{BooleanError, BooleanRefusal, NoItems, Tool, TrimRefusal, split, trim, trim_by};
use scx_brep::op::{Done, PlainCx};
use scx_brep::{Brep, FaceId};
use scx_check::Class;
use scx_local::{LocalError, LocalRefusal, remove_faces};
use scx_make::{Span, block, extrude_sheet, sheet};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Polycurve, Region, Segment};
use scx_surface::{Plane, Surface};

fn p2(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn line(a: [f64; 2], b: [f64; 2]) -> Segment {
    Segment::line(p2(a[0], a[1]), p2(b[0], b[1]))
}

fn pt(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

/// The frame whose x, y plane is SolidCraft's `Plane::new(origin, u, v)`: x along `u`, y along
/// `v`, its normal `u x v`.
fn frame_uv(u: [f64; 3], v: [f64; 3]) -> Frame {
    let (u, v) = (Vec3::new(u[0], u[1], u[2]), Vec3::new(v[0], v[1], v[2]));
    Frame::new(Point3::ORIGIN, u.cross(v), u).unwrap()
}

/// The xz plane: x along x, y along z (normal -y).
fn xz() -> Frame {
    frame_uv([1.0, 0.0, 0.0], [0.0, 0.0, 1.0])
}

/// The rectangle sheet `[u0, u1] x [v0, v1]` in `frame`'s x, y plane.
fn rect(frame: &Frame, u0: f64, v0: f64, u1: f64, v1: f64) -> Brep {
    let outer = vec![
        line([u0, v0], [u1, v0]),
        line([u1, v0], [u1, v1]),
        line([u1, v1], [u0, v1]),
        line([u0, v1], [u0, v0]),
    ];
    let r = Region::new(outer, vec![], doc().resolution()).unwrap();
    sheet(&[r], frame, &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

/// `chain` in `frame`'s x, y plane swept along its normal from `a` to `b`.
fn walls_in(frame: &Frame, chain: Vec<Segment>, a: f64, b: f64) -> Brep {
    let profile = Polycurve::new(chain, doc().resolution()).unwrap();
    extrude_sheet(
        &profile,
        frame,
        Span::new(mm(a), mm(b)),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body
}

/// The plane through `at` with normal `n`.
fn plane(at: [f64; 3], n: [f64; 3]) -> Surface {
    let n = Vec3::new(n[0], n[1], n[2]);
    let x = if n.z.abs() > 0.5 {
        Vec3::new(1.0, 0.0, 0.0)
    } else {
        Vec3::new(0.0, 0.0, 1.0)
    };
    let x = x - n * (x.dot(n) / n.dot(n));
    Surface::Plane(Plane::new(
        Frame::new(pt(at[0], at[1], at[2]), n, x).unwrap(),
    ))
}

fn kept(target: &Brep, tool: &Brep, keep: &[Point3]) -> Brep {
    with_cx(|cx| trim(target, tool, keep, cx))
        .unwrap_or_else(|e| panic!("{keep:?}: {e}"))
        .body
}

fn kept_by(target: &Brep, s: &Surface, keep: &[Point3]) -> Result<Done<NoItems>, BooleanError> {
    with_cx(|cx| trim_by(target, Tool::Surface(s), keep, cx))
}

fn trim_refusal(e: BooleanError) -> TrimRefusal {
    match e {
        BooleanError::Refused(BooleanRefusal::Trim(r)) => r,
        other => panic!("not a trim refusal: {other:?}"),
    }
}

/// The box of the vertices, `[x0, y0, z0, x1, y1, z1]`.
fn vbox(b: &Brep) -> [f64; 6] {
    let mut o = [
        f64::INFINITY,
        f64::INFINITY,
        f64::INFINITY,
        f64::NEG_INFINITY,
        f64::NEG_INFINITY,
        f64::NEG_INFINITY,
    ];
    for v in b.vertices() {
        let q = v.point();
        for (i, c) in [q.x, q.y, q.z].into_iter().enumerate() {
            o[i] = o[i].min(c);
            o[i + 3] = o[i + 3].max(c);
        }
    }
    o
}

/// SolidCraft's `regions_keep_what_the_points_pick` (`crates/kernel-solidcore/src/surface_trim.rs`):
/// a U sheet (legs x = 0 and x = 10, 10 high in y, a base along y = 0, 10 deep in z) cut by
/// the plane y = 5. One leg's top picked keeps 50, both legs' tops (SolidCraft's side above
/// the cut) 100, and the base side is one region of three faces, 200.
#[test]
fn regions_keep_what_the_points_pick() {
    let u = walls_in(
        &plain(),
        vec![
            line([0.0, 10.0], [0.0, 0.0]),
            line([0.0, 0.0], [10.0, 0.0]),
            line([10.0, 0.0], [10.0, 10.0]),
        ],
        0.0,
        10.0,
    );
    let cut = plane([0.0, 5.0, 0.0], [0.0, 1.0, 0.0]);
    let area = |keep: &[Point3]| {
        let b = kept_by(&u, &cut, keep).unwrap().body;
        (total_area(&b), b.faces().count())
    };
    let (one, n) = area(&[pt(0.0, 8.0, 5.0)]);
    assert!(rel(one, 50.0) < 1e-12 && n == 1, "{one} {n}");
    let (both, n) = area(&[pt(0.0, 8.0, 5.0), pt(10.0, 9.0, 2.0)]);
    assert!(rel(both, 100.0) < 1e-12 && n == 2, "{both} {n}");
    let (base, n) = area(&[pt(5.0, 0.0, 5.0)]);
    assert!(rel(base, 200.0) < 1e-12 && n == 3, "{base} {n}");
}

/// A bent cutter: y = 3 for x -5..5, then up 0.4 per unit of x to (15, 7), swept z -5..5.
fn bent_cutter() -> Brep {
    walls_in(
        &plain(),
        vec![line([-5.0, 3.0], [5.0, 3.0]), line([5.0, 3.0], [15.0, 7.0])],
        -5.0,
        5.0,
    )
}

/// SolidCraft's `whole_sheet_trim_uses_every_face_with_its_boundaries` (`surface_trim.rs`): the
/// bent cutter crosses the 10 square along y = 3 to x = 5, then y = 3 + 0.4 (x - 5): below,
/// 5 3 + 5 (3 + 5) / 2 = 35; above, 65. In reverse, the square z = 0 halves the cutter: both
/// its faces kept above z = 0, 5 (10 + sqrt 116).
#[test]
fn whole_sheet_trim_uses_every_face_with_its_boundaries() {
    let square = rect(&plain(), 0.0, 0.0, 10.0, 10.0);
    let cutter = bent_cutter();
    assert_eq!(cutter.faces().count(), 2);
    for (at, want) in [(pt(2.0, 1.0, 0.0), 35.0), (pt(2.0, 9.0, 0.0), 65.0)] {
        let t = kept(&square, &cutter, &[at]);
        assert!(
            rel(total_area(&t), want) < 1e-12,
            "{} vs {want}",
            total_area(&t)
        );
        assert_eq!(t.faces().count(), 1);
    }
    let across = rect(&plain(), -10.0, -10.0, 20.0, 20.0);
    let top = kept(&cutter, &across, &[pt(2.0, 3.0, 2.0), pt(10.0, 5.0, 2.0)]);
    assert_eq!(top.faces().count(), 2);
    let want = 5.0 * (10.0 + 116.0_f64.sqrt());
    assert!(
        rel(total_area(&top), want) < 1e-12,
        "{} vs {want}",
        total_area(&top)
    );
}

/// SolidCraft's `whole_sheet_trim_keeps_regions_across_a_closed_targets_seams`
/// (`surface_trim.rs`): the four walls of the square 0..10 (z 0..10) under a roof of two faces
/// (z = 5 for x up to 5, then up 0.2 per unit of x): the y walls 2 (5 5 + 5 (5 + 6) / 2), the x
/// walls 10 5 + 10 6, 215 below; 185 above; four faces either way. A pick on one wall keeps the
/// whole band round the closed walls.
#[test]
fn whole_sheet_trim_keeps_regions_across_a_closed_targets_seams() {
    let walls = walls_in(
        &plain(),
        vec![
            line([0.0, 0.0], [10.0, 0.0]),
            line([10.0, 0.0], [10.0, 10.0]),
            line([10.0, 10.0], [0.0, 10.0]),
            line([0.0, 10.0], [0.0, 0.0]),
        ],
        0.0,
        10.0,
    );
    let roof = walls_in(
        &xz(),
        vec![line([-5.0, 5.0], [5.0, 5.0]), line([5.0, 5.0], [15.0, 7.0])],
        -15.0,
        5.0,
    );
    assert_eq!((walls.faces().count(), roof.faces().count()), (4, 2));
    for (at, want) in [(pt(0.0, 5.0, 2.0), 215.0), (pt(0.0, 5.0, 8.0), 185.0)] {
        let t = kept(&walls, &roof, &[at]);
        assert_eq!(t.faces().count(), 4);
        assert!(
            rel(total_area(&t), want) < 1e-12,
            "{} vs {want}",
            total_area(&t)
        );
    }
}

/// SolidCraft's `whole_sheet_trim_follows_a_spline_and_its_tangent_line` (`surface_trim.rs`):
/// the line y = 3 to x = 4, then the cubic x = 4 + 12 u, y = 3 + 12 u^2 - 8 u^3 tangent to it,
/// swept z -5..5, across the 10 square: x = 10 at u = 1/2, so the part below is 4 3 + 12 [3 u +
/// 4 u^3 - 2 u^4] from 0 to 1/2 = 34.5, the rest 65.5. In reverse z = 0 halves the cutter (5 L
/// of 10 L, L the generatrix's length), both faces kept, z 0..5.
#[test]
fn whole_sheet_trim_follows_a_spline_and_its_tangent_line() {
    let square = rect(&plain(), 0.0, 0.0, 10.0, 10.0);
    let cutter = walls_in(
        &plain(),
        vec![
            line([-5.0, 3.0], [4.0, 3.0]),
            Segment::cubic(p2(4.0, 3.0), p2(8.0, 3.0), p2(12.0, 7.0), p2(16.0, 7.0)),
        ],
        -5.0,
        5.0,
    );
    assert_eq!(cutter.faces().count(), 2);
    for (at, want) in [(pt(2.0, 1.0, 0.0), 34.5), (pt(2.0, 9.0, 0.0), 65.5)] {
        let t = kept(&square, &cutter, &[at]);
        assert_eq!(t.faces().count(), 1);
        // The cut follows the cubic to the document's resolution: 1e-8 of the area.
        assert!(
            rel(total_area(&t), want) < 1e-8,
            "{} vs {want}",
            total_area(&t)
        );
    }
    let across = rect(&plain(), -10.0, -10.0, 20.0, 20.0);
    let top = kept(&cutter, &across, &[pt(0.0, 3.0, 2.0), pt(10.0, 4.0, 2.0)]);
    assert_eq!(top.faces().count(), 2);
    assert!(rel(total_area(&top), total_area(&cutter) / 2.0) < 1e-9);
    let bb = vbox(&top);
    assert!(bb[2].abs() < 1e-9 && (bb[5] - 5.0).abs() < 1e-9, "{bb:?}");
}

/// SolidCraft's `a_tool_face_that_stops_inside_the_surface_is_refused_for_not_reaching_across`
/// (`surface_trim.rs`, #19927): the cubic (20, -10), (23, -3), (23, 3), (20, 10) in the xz plane
/// swept y -10..10 runs 10 into the 40 square and stops: refused, it does not cut across (scx
/// never extends a tool sheet; `DoesNotCut`). Swept on to y = 50 it trims the square along
/// x = 22.25, where the cubic crosses z = 0 ((20 + 3 23 + 3 23 + 20) / 8), keeping 890.
#[test]
fn a_tool_face_that_stops_inside_the_surface_is_refused_for_not_reaching_across() {
    let square = rect(&plain(), 0.0, 0.0, 40.0, 40.0);
    let cubic = || {
        vec![Segment::cubic(
            p2(20.0, -10.0),
            p2(23.0, -3.0),
            p2(23.0, 3.0),
            p2(20.0, 10.0),
        )]
    };
    let keep = [pt(5.0, 20.0, 0.0)];
    // xz()'s normal is -y: y from -10 to 10, then to 50.
    let short = walls_in(&xz(), cubic(), -10.0, 10.0);
    let e = with_cx(|cx| trim(&square, &short, &keep, cx)).unwrap_err();
    assert_eq!(trim_refusal(e), TrimRefusal::DoesNotCut);
    let long = walls_in(&xz(), cubic(), -50.0, 10.0);
    let t = kept(&square, &long, &keep);
    assert!(rel(total_area(&t), 890.0) < 1e-9, "{}", total_area(&t));
}

/// SolidCraft's `curves_swept_aslant` (`surface_trim.rs`): the line x = 5 sketched at z = 10
/// above the 20 square and swept along (1, 0, -1) is the plane x + z = 15, which meets the
/// square at x = 15: the side of x = 0 keeps 15 20 = 300. Swept along x it stays in z = 10 and
/// cuts nothing: refused.
#[test]
fn curves_swept_aslant() {
    let square = rect(&plain(), 0.0, 0.0, 20.0, 20.0);
    let keep = [pt(1.0, 5.0, 0.0)];
    let aslant = plane([5.0, 0.0, 10.0], [1.0, 0.0, 1.0]);
    let t = kept_by(&square, &aslant, &keep).unwrap().body;
    assert!(rel(total_area(&t), 300.0) < 1e-12, "{}", total_area(&t));
    let flat = plane([5.0, 0.0, 10.0], [0.0, 0.0, 1.0]);
    let e = kept_by(&square, &flat, &keep).unwrap_err();
    assert_eq!(trim_refusal(e), TrimRefusal::DoesNotCut);
}

/// SolidCraft's `a_sheet_crossed_only_inside_is_trimmed` (`surface_trim.rs`): the tube of
/// radius 5 (z -8..8) through the middle of the 20 square trims it to the disc (25 pi) or the
/// ring (400 - 25 pi) picked; the tube kept above the square is 2 pi 5 8 = 80 pi. A half-round
/// arch of radius 5 about (y, z = -1) across the 20 x 10 sheet trims it to the strip under it,
/// |x| < sqrt 24: 10 2 sqrt 24.
#[test]
fn a_sheet_crossed_only_inside_is_trimmed() {
    let p = rect(&plain(), -10.0, -10.0, 10.0, 10.0);
    let tube = walls_in(
        &plain(),
        vec![Segment::circle(p2(0.0, 0.0), 5.0, Sense::Forward)],
        -8.0,
        8.0,
    );
    for (at, want) in [
        (pt(0.0, 0.0, 0.0), 25.0 * PI),
        (pt(8.0, 8.0, 0.0), 400.0 - 25.0 * PI),
    ] {
        let t = kept(&p, &tube, &[at]);
        assert!(
            rel(total_area(&t), want) < 1e-12,
            "{} vs {want}",
            total_area(&t)
        );
    }
    let up = kept(&tube, &p, &[pt(5.0, 0.0, 5.0)]);
    assert!(
        rel(total_area(&up), 80.0 * PI) < 1e-12,
        "{}",
        total_area(&up)
    );

    let arch = walls_in(
        &xz(),
        vec![Segment::arc(
            p2(0.0, -1.0),
            p2(5.0, -1.0),
            p2(-5.0, -1.0),
            Sense::Forward,
        )],
        -12.0,
        12.0,
    );
    let top = rect(&plain(), -10.0, -5.0, 10.0, 5.0);
    let strip = kept(&top, &arch, &[pt(0.0, 0.0, 0.0)]);
    let want = 10.0 * 2.0 * 24.0_f64.sqrt();
    assert!(
        rel(total_area(&strip), want) < 1e-12,
        "{} vs {want}",
        total_area(&strip)
    );
}

/// The normal of a plane face as the body uses it.
fn normal(b: &Brep, f: FaceId) -> Vec3 {
    let Surface::Plane(p) = b.face(f).unwrap().surface() else {
        panic!("a plane")
    };
    *p.frame().z()
}

/// SolidCraft's `a_turned_wall_trims_and_keeps_its_side` (`surface_trim.rs`, #13640): the wall
/// y = 0, x 0..10, z 0..10 turned over (its normal the other way along y) and trimmed at x = 5
/// keeps half its 100, facing as the turned wall did, every corner at x <= 5.
#[test]
fn a_turned_wall_trims_and_keeps_its_side() {
    let wall = walls_in(&plain(), vec![line([0.0, 0.0], [10.0, 0.0])], 0.0, 10.0);
    let mut d = wall.edit();
    d.reverse_sheet(&doc()).unwrap();
    let turned = d.finish(&doc()).unwrap().0;
    let f = wall.faces().next().unwrap().id();
    let g = turned.faces().next().unwrap().id();
    let (m, n) = (normal(&wall, f), normal(&turned, g));
    assert!(
        n.dot(m) < -1.0 + 1e-12 && n.y.abs() > 1.0 - 1e-12,
        "{n:?} vs {m:?}"
    );
    let cut = plane([5.0, 0.0, 0.0], [1.0, 0.0, 0.0]);
    let half = kept_by(&turned, &cut, &[pt(1.0, 0.0, 5.0)]).unwrap().body;
    assert!(
        rel(total_area(&half), 50.0) < 1e-12,
        "{}",
        total_area(&half)
    );
    for h in half.faces() {
        assert!(normal(&half, h.id()).dot(n) > 1.0 - 1e-12);
    }
    assert!(vbox(&half)[3] < 5.0 + 1e-9);
}

/// The volume of the solid regions of `b` listed.
fn volume_of(b: &Brep, regions: &[scx_brep::RegionId]) -> f64 {
    regions
        .iter()
        .flat_map(|&r| {
            b.region(r)
                .unwrap()
                .shells()
                .map(scx_brep::Shell::id)
                .collect::<Vec<_>>()
        })
        .map(|s| {
            let e = scx_mass::enclose_shell(b, s, 1e-6, &mut Budget::unlimited(), &Stop::new())
                .unwrap();
            0.5 * (e.lo + e.hi)
        })
        .sum()
}

fn cube() -> Brep {
    block(
        &plain(),
        [mm(10.0), mm(10.0), mm(10.0)],
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body
}

/// SolidCraft's `picked_faces_of_a_bent_sheet_split_as_they_are_not_extended`
/// (`crates/kernel-solidcore/src/splitface.rs`, #9305): the sheet y = 5 from x = -3 to 5, then
/// up 1 in 2 to (13, 9), z -5..15, across the cube 0..10. Its first face's plane halves the
/// cube (500 each); the sheet as it is leaves 10 (5 5 + int (5 + (x - 5) / 2) over 5..10) =
/// 562.5 under it and 437.5 above, whichever face names its sides. The first face alone ends
/// inside the cube at x = 5 and does not cut it through: refused.
#[test]
fn picked_faces_of_a_bent_sheet_split_as_they_are_not_extended() {
    let cube = cube();
    let bent = walls_in(
        &plain(),
        vec![line([-3.0, 5.0], [5.0, 5.0]), line([5.0, 5.0], [13.0, 9.0])],
        -5.0,
        15.0,
    );
    assert_eq!(bent.faces().count(), 2);
    let halves = with_cx(|cx| {
        split(
            &cube,
            &Tool::Surface(&plane([0.0, 5.0, 0.0], [0.0, 1.0, 0.0])),
            cx,
        )
    })
    .unwrap();
    for side in [&halves.front, &halves.back] {
        let v = volume_of(&halves.done.body, side);
        assert!(rel(v, 500.0) < 1e-9, "{v}");
    }
    for facing in bent.faces().map(scx_brep::Face::id) {
        let s = with_cx(|cx| {
            split(
                &cube,
                &Tool::Sheet {
                    sheet: &bent,
                    facing,
                },
                cx,
            )
        })
        .unwrap();
        let mut v = [
            volume_of(&s.done.body, &s.front),
            volume_of(&s.done.body, &s.back),
        ];
        v.sort_by(f64::total_cmp);
        assert!(rel(v[0], 437.5) < 1e-9 && rel(v[1], 562.5) < 1e-9, "{v:?}");
        assert_eq!((s.front.len(), s.back.len()), (1, 1));
    }
    let first = walls_in(&plain(), vec![line([-3.0, 5.0], [5.0, 5.0])], -5.0, 15.0);
    let facing = first.faces().next().unwrap().id();
    assert!(
        with_cx(|cx| split(
            &cube,
            &Tool::Sheet {
                sheet: &first,
                facing
            },
            cx
        ))
        .is_err()
    );
}

/// SolidCraft's `remove_faces_leaves_the_gap_open` (`crates/kernel-solidcore/src/surfaces.rs`):
/// the box's top taken away leaves a sheet of five faces, 500; the opening closed by the 10
/// square at z = 10 (SolidCraft patches it; the square is that patch) stitches back to the box,
/// 1000. Every face, or none, is refused.
#[test]
fn remove_faces_leaves_the_gap_open() {
    let m = block(
        &plain(),
        [mm(10.0), mm(10.0), mm(10.0)],
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    let (b, top) = (m.body, m.faces.top);
    let open = with_cx(|cx| remove_faces(&b, &[top], cx))
        .unwrap()
        .done
        .body;
    assert_eq!(class(&open), Class::Sheet);
    assert_eq!(open.faces().count(), 5);
    assert!(rel(total_area(&open), 500.0) < 1e-12);
    let lid = rect(
        &Frame::new(
            pt(0.0, 0.0, 10.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap(),
        0.0,
        0.0,
        10.0,
        10.0,
    );
    let back = with_cx(|cx| scx_stitch::stitch(&[&open, &lid], scx_stitch::Want::Solid, cx))
        .unwrap()
        .done
        .body;
    assert_eq!(class(&back), Class::Solid);
    let v = scx_mass::volume(
        &back,
        scx_mass::RelAccuracy::new(1e-12).unwrap(),
        &mut scx_brep::op::Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    assert!(rel(v, 1000.0) < 1e-12, "{v}");
    let all: Vec<FaceId> = b.faces().map(scx_brep::Face::id).collect();
    assert_eq!(
        with_cx(|cx| remove_faces(&b, &all, cx)).unwrap_err(),
        LocalError::Refused(LocalRefusal::EveryFace)
    );
    assert_eq!(
        with_cx(|cx| remove_faces(&b, &[], cx)).unwrap_err(),
        LocalError::Refused(LocalRefusal::NoFaces)
    );
}
