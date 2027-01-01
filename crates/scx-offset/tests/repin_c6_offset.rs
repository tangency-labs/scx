// Written for solidcorex. Apache-2.0.
//! The pin's offset, move-face, shell and thicken cases from the repin-c6 test run (row
//! `PF4590`), each built in scx from plain values and held to the pin test's closed form. The
//! cases scx does not build yet are `#[ignore]`d naming the follow-up; the rest pass.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Chamfer, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_local::{Motion, move_faces};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, offset_faces, shell};
use scx_surface::Surface;
use scx_surface::blend::Section;

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

/// A frame at `o` with z up, its x turned `turn` about z.
fn turned_at(o: [f64; 3], turn: f64) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(fmath::cos(turn), fmath::sin(turn), 0.0),
    )
    .unwrap()
}

fn up(o: [f64; 3]) -> Frame {
    turned_at(o, 0.0)
}

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn op(a: &Brep, b: &Brep, o: BooleanOp) -> Brep {
    with_cx(|cx| boolean(a, b, o, cx)).unwrap().body
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn class(b: &Brep) -> Class {
    with_cx(|cx| scx_check::check(b, cx, Scope::Full).unwrap().class)
}

fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs()
}

fn block_on(f: &Frame, size: [f64; 3]) -> Brep {
    let d = Document::default();
    scx_make::block(f, size.map(mm), &mut PlainCx::new().cx(&d))
        .unwrap()
        .body
}

fn block(at: [f64; 3], size: [f64; 3]) -> Brep {
    block_on(&up(at), size)
}

fn cylinder(at: [f64; 3], r: f64, h: f64) -> Brep {
    cylinder_on(&up(at), r, h)
}

fn cylinder_on(f: &Frame, r: f64, h: f64) -> Brep {
    let d = Document::default();
    scx_make::cylinder(f, mm(r), mm(h), &mut PlainCx::new().cx(&d))
        .unwrap()
        .body
}

fn sphere(at: [f64; 3], r: f64) -> Brep {
    let d = Document::default();
    scx_make::sphere(&up(at), mm(r), &mut PlainCx::new().cx(&d))
        .unwrap()
        .body
}

fn torus(at: [f64; 3], major: f64, minor: f64) -> Brep {
    let d = Document::default();
    scx_make::torus(&up(at), mm(major), mm(minor), &mut PlainCx::new().cx(&d))
        .unwrap()
        .body
}

fn counts(b: &Brep) -> [usize; 3] {
    [b.faces().count(), b.edges().count(), b.vertices().count()]
}

/// The one face of `b` whose box is `[lo, hi]` (within 1e-3, the box being grown by the
/// face's accuracy).
fn face_in_box(b: &Brep, lo: [f64; 3], hi: [f64; 3]) -> FaceId {
    let found: Vec<FaceId> = b
        .faces()
        .filter(|f| {
            f.bounding_box().is_some_and(|bx| {
                let (a, z) = (bx.min(), bx.max());
                [
                    a.x - lo[0],
                    a.y - lo[1],
                    a.z - lo[2],
                    z.x - hi[0],
                    z.y - hi[1],
                    z.z - hi[2],
                ]
                .iter()
                .all(|g| g.abs() < 1e-3)
            })
        })
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(found.len(), 1, "faces in the box {lo:?} {hi:?}: {found:?}");
    found[0]
}

/// The one plane face of `b` through `p` with its normal along `n` either way.
fn flat_through(b: &Brep, p: [f64; 3], n: [f64; 3]) -> FaceId {
    let found: Vec<FaceId> = b
        .faces()
        .filter(|f| match f.surface() {
            Surface::Plane(pl) => {
                let z = pl.frame().z().as_vec();
                let o = pl.frame().origin();
                let along = (z.x * n[0] + z.y * n[1] + z.z * n[2]).abs();
                let off = (p[0] - o.x) * z.x + (p[1] - o.y) * z.y + (p[2] - o.z) * z.z;
                along > 1.0 - 1e-9
                    && off.abs() < 1e-9 * (1.0 + p.iter().map(|c| c.abs()).sum::<f64>())
            }
            _ => false,
        })
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(found.len(), 1, "flat faces through {p:?}: {found:?}");
    found[0]
}

/// `b`'s faces on a cylinder of radius `r`.
fn walls(b: &Brep, r: f64) -> Vec<FaceId> {
    b.faces()
        .filter(|f| matches!(f.surface(), Surface::Cylinder(c) if (c.radius().mm() - r).abs() < 1e-9 * r))
        .map(scx_brep::Face::id)
        .collect()
}

fn offset(b: &Brep, faces: &[FaceId], d: f64) -> Result<Brep, scx_offset::OffsetError> {
    let asks: Vec<(FaceId, Length)> = faces.iter().map(|&f| (f, mm(d))).collect();
    with_cx(|cx| offset_faces(b, &asks, Join::Extend, cx)).map(|done| done.body)
}

fn moved(b: &Brep, faces: &[FaceId], by: [f64; 3]) -> Result<Brep, scx_local::LocalError> {
    with_cx(|cx| {
        move_faces(
            b,
            faces,
            Motion::Translate(Vec3::new(by[0], by[1], by[2])),
            cx,
        )
    })
    .map(|done| done.body)
}

/// The pin's poses for the bored block: at the origin, and turned 30 degrees about z and moved
/// `far` off it.
fn poses(far: [f64; 3]) -> [(f64, [f64; 3]); 2] {
    [(0.0, [0.0; 3]), (PI / 6.0, far)]
}

/// A block `60k x 40k x 25k` less a through bore of radius `5k` about `(30k, 20k)`, in the pose
/// `(turn, far)`: the whole bored block turned and moved, as the pin's test transforms it, so
/// that the bore's seam stays on the block's `+x` side.
fn bored_block(k: f64, turn: f64, far: [f64; 3]) -> Brep {
    bored_block_with_seam(k, turn, far, turn)
}

fn bored_block_with_seam(k: f64, turn: f64, far: [f64; 3], seam: f64) -> Brep {
    let (c, s) = (fmath::cos(turn), fmath::sin(turn));
    let placed = |[x, y, z]: [f64; 3]| [c * x - s * y + far[0], s * x + c * y + far[1], z + far[2]];
    let b = block_on(&turned_at(far, turn), [60.0 * k, 40.0 * k, 25.0 * k]);
    let got = op(
        &b,
        &cylinder_on(
            &turned_at(placed([30.0 * k, 20.0 * k, 0.0]), seam),
            5.0 * k,
            25.0 * k,
        ),
        BooleanOp::Subtract,
    );
    assert_eq!(counts(&got), [7, 15, 10]);
    got
}

/// #32711 (`a_large_bores_wall_moved_sideways_keeps_its_seam`): the bored block at scale 1000,
/// its wall moved `m` along -x and staying inside the block. Only the bore's place changes, so
/// the body is the block less the bore, `6e13 - 25000 pi 5000^2`, with the bored block's counts.
#[test]
fn a_large_bores_wall_moved_sideways_keeps_its_seam() {
    let mut wrong = Vec::new();
    for (turn, far) in poses([1.0e6, -7.0e5, 3.0e5]) {
        let (c, s) = (fmath::cos(turn), fmath::sin(turn));
        for m in [6000.0, 8000.0, 10000.0, 24999.99998] {
            let b = bored_block(1000.0, turn, far);
            let wall = walls(&b, 5000.0);
            let got = match moved(&b, &wall, [-m * c, -m * s, 0.0]) {
                Ok(got) => got,
                Err(e) => {
                    wrong.push(format!("turn {turn} m {m}: {e:?}"));
                    continue;
                }
            };
            let want = 60000.0 * 40000.0 * 25000.0 - 25000.0 * PI * 5000.0 * 5000.0;
            let (v, k, n) = (vol(&got), class(&got), counts(&got));
            if k != Class::Solid || rel(v, want) > 1e-9 || n != [7, 15, 10] {
                wrong.push(format!("turn {turn} m {m}: {k:?} {v} vs {want}, {n:?}"));
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// #32203 (`a_bores_wall_moved_through_a_side_leaves_a_slot`): the bored block at scale 1, its
/// wall moved through the side x = 0 (or x = 60) to `g` short of the bore's full width past it:
/// the bore's axis `d = 5 - g` inside the side, the body the block less the part of the bore's
/// disc inside the block, `25 (25 pi - (25 acos(d / 5) - d h))`, `h = sqrt(25 - d^2)`.
#[test]
fn a_bores_wall_moved_through_a_side_leaves_a_slot() {
    let mut wrong = Vec::new();
    // Also leave the bore seam on world +x while turning the plate.
    let [plain, turned] = poses([1000.0, -700.0, 300.0]);
    for ((turn, far), seam) in [(plain, plain.0), (turned, turned.0), (turned, 0.)] {
        let (c, s) = (fmath::cos(turn), fmath::sin(turn));
        for (g, dir) in [(2.0_f64, -1.0), (0.01, -1.0), (2.0, 1.0), (0.01, 1.0)] {
            let d = 5.0 - g;
            let h = (25.0 - d * d).sqrt();
            let b = bored_block_with_seam(1.0, turn, far, seam);
            let wall = walls(&b, 5.0);
            let dx = dir * (30.0 - d);
            let got = match moved(&b, &wall, [dx * c, dx * s, 0.0]) {
                Ok(got) => got,
                Err(e) => {
                    wrong.push(format!("turn {turn} seam {seam} g {g} dir {dir}: {e:?}"));
                    continue;
                }
            };
            let disc = 25.0 * PI - (25.0 * fmath::acos(d / 5.0) - d * h);
            let want = 60.0 * 40.0 * 25.0 - 25.0 * disc;
            // Full clean: a solid, nothing found and nothing left undecided.
            let full = with_cx(|cx| scx_check::check(&got, cx, Scope::Full).unwrap());
            let clean = full.is_clean() && full.class == Class::Solid && full.undecided.is_empty();
            let (v, n) = (vol(&got), counts(&got));
            // A seam still inside the plate divides the surviving arc.
            let kept = dir * 5.0 * fmath::cos(turn - seam) < d;
            let n_want = if kept { [9, 21, 14] } else { [8, 18, 12] };
            if !clean || rel(v, want) > 1e-9 || n != n_want {
                wrong.push(format!(
                    "turn {turn} seam {seam} g {g} dir {dir}: {:?} clean {clean} {v} vs {want}, {n:?} vs \
                     {n_want:?}",
                    full.class
                ));
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// A 40 x 40 x 20 block with a closed 30 x 30 x 10 cavity, `tool` joined to it inside.
fn in_a_cavity(tool: &Brep) -> Brep {
    let hollow = op(
        &block([-20.0, -20.0, 0.0], [40.0, 40.0, 20.0]),
        &block([-15.0, -15.0, 5.0], [30.0, 30.0, 10.0]),
        BooleanOp::Subtract,
    );
    op(&hollow, tool, BooleanOp::Union)
}

/// #32756 (`what_stands_in_a_closed_cavity_moves_its_own_way`): a pin, block, ball or column
/// standing on a closed cavity's floor, or the cavity's floor or wall, offset 0.5 (or -0.5):
/// the face moves into the cavity's empty space, never into the material around it. The part
/// is `23000` (the hollow block) plus what stands in it, in closed form.
#[test]
fn what_stands_in_a_closed_cavity_moves_its_own_way() {
    type Row<'a> = (&'a str, &'a dyn Fn() -> Brep, [[f64; 3]; 2], f64, f64);
    let pin = || in_a_cavity(&cylinder([0.0, 0.0, 4.0], 4.0, 6.0));
    let cube = || in_a_cavity(&block([-4.0, -4.0, 4.0], [8.0, 8.0, 6.0]));
    let ball = || in_a_cavity(&sphere([0.0, 0.0, 5.0], 4.0));
    let column = || in_a_cavity(&cylinder([0.0, 0.0, 4.0], 4.0, 12.0));
    let disk = |r: f64| PI * r * r;
    let half_ball = |r: f64| 2.0 / 3.0 * PI * r * r * r;
    let rows: [Row<'_>; 9] = [
        (
            "the pin's side out",
            &pin,
            [[-4.0, -4.0, 5.0], [4.0, 4.0, 10.0]],
            0.5,
            23000.0 + disk(4.5) * 5.0,
        ),
        (
            "the pin's side in",
            &pin,
            [[-4.0, -4.0, 5.0], [4.0, 4.0, 10.0]],
            -0.5,
            23000.0 + disk(3.5) * 5.0,
        ),
        (
            "the pin's top",
            &pin,
            [[-4.0, -4.0, 10.0], [4.0, 4.0, 10.0]],
            0.5,
            23000.0 + disk(4.0) * 5.5,
        ),
        (
            "the block's side",
            &cube,
            [[4.0, -4.0, 5.0], [4.0, 4.0, 10.0]],
            0.5,
            23000.0 + 8.5 * 8.0 * 5.0,
        ),
        (
            "the block's top",
            &cube,
            [[-4.0, -4.0, 10.0], [4.0, 4.0, 10.0]],
            0.5,
            23000.0 + 8.0 * 8.0 * 5.5,
        ),
        (
            "the ball",
            &ball,
            [[-4.0, -4.0, 5.0], [4.0, 4.0, 9.0]],
            0.5,
            23000.0 + half_ball(4.5),
        ),
        (
            "the column's side",
            &column,
            [[-4.0, -4.0, 5.0], [4.0, 4.0, 15.0]],
            0.5,
            23000.0 + disk(4.5) * 10.0,
        ),
        (
            "the cavity's floor",
            &pin,
            [[-15.0, -15.0, 5.0], [15.0, 15.0, 5.0]],
            0.5,
            23000.0 + 900.0 * 0.5 + disk(4.0) * 4.5,
        ),
        (
            "the cavity's wall",
            &pin,
            [[15.0, -15.0, 5.0], [15.0, 15.0, 15.0]],
            0.5,
            23000.0 + 300.0 * 0.5 + disk(4.0) * 5.0,
        ),
    ];
    let mut wrong = Vec::new();
    for (what, body, [lo, hi], d, want) in rows {
        let b = body();
        let face = face_in_box(&b, lo, hi);
        match offset(&b, &[face], d) {
            Ok(got) => {
                let (v, k) = (vol(&got), class(&got));
                if k != Class::Solid || rel(v, want) > 1e-9 {
                    wrong.push(format!("{what}: {k:?} {v}, not {want}"));
                }
            }
            Err(e) => wrong.push(format!("{what}: {e:?}")),
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// A ball of radius `r` about `c` less the half space `axis * sign >= h` (a 40-cube).
fn cut_ball(c: [f64; 3], r: f64, axis: usize, sign: f64, h: f64) -> Brep {
    let mut corner = [c[0] - 20.0, c[1] - 20.0, c[2] - 20.0];
    corner[axis] = c[axis] + if sign > 0.0 { h } else { -h - 40.0 };
    op(
        &sphere(c, r),
        &block(corner, [40.0; 3]),
        BooleanOp::Subtract,
    )
}

/// #32547 (`issue_32528_offset_flat_face_of_cut_ball_every_orientation`): a ball r 10 cut flat
/// `h` from its centre along each of the six axis directions, its flat face moved out or in by
/// 1: the cap's volume `pi (2 r^3 / 3 + r^2 h' - h'^3 / 3)` at `h' = h + d`, the face count
/// kept. A ball r 7.5 off the origin likewise; moves that take the flat past the ball's pole
/// are refused.
#[test]
fn the_flat_face_of_a_cut_ball_moves_in_every_orientation() {
    let cap = |r: f64, h: f64| PI * (2.0 * r * r * r / 3.0 + r * r * h - h * h * h / 3.0);
    let mut wrong = Vec::new();
    let mut case = |label: String, c: [f64; 3], r: f64, axis: usize, sign: f64, h: f64, d: f64| {
        let b = cut_ball(c, r, axis, sign, h);
        let mut p = c;
        p[axis] += sign * h;
        let mut n = [0.0; 3];
        n[axis] = 1.0;
        let flat = flat_through(&b, p, n);
        let before = counts(&b)[0];
        match offset(&b, &[flat], d) {
            Ok(got) => {
                let (v, k, f) = (vol(&got), class(&got), counts(&got)[0]);
                let want = cap(r, h + d);
                if k != Class::Solid || rel(v, want) > 1e-6 || f != before {
                    wrong.push(format!(
                        "{label}: {k:?} {v} vs {want}, faces {f} vs {before}"
                    ));
                }
            }
            Err(e) => wrong.push(format!("{label}: {e:?}")),
        }
    };
    for (axis, sign) in [
        (0, 1.0),
        (0, -1.0),
        (1, 1.0),
        (1, -1.0),
        (2, 1.0),
        (2, -1.0),
    ] {
        for h in [-3.0, 0.0, 3.0, 5.0] {
            for d in [1.0, -1.0] {
                case(
                    format!("axis {axis} sign {sign} h {h} d {d}"),
                    [0.0; 3],
                    10.0,
                    axis,
                    sign,
                    h,
                    d,
                );
            }
        }
    }
    case(
        "off the origin".into(),
        [17.0, -23.0, 9.0],
        7.5,
        1,
        1.0,
        2.5,
        1.0,
    );
    for (label, h, d) in [("past the top", 5.0, 6.0), ("past the bottom", -3.0, -8.0)] {
        let b = cut_ball([0.0; 3], 10.0, 1, 1.0, h);
        let flat = flat_through(&b, [0.0, h, 0.0], [0.0, 1.0, 0.0]);
        if let Ok(got) = offset(&b, &[flat], d) {
            wrong.push(format!("{label}: built, {:?} {}", class(&got), vol(&got)));
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// #32498 (`issue_32413_offset_face_beside_tangent_torus_groove`): a 40 x 40 x 14 plate less
/// a bore of radius `R` and a ring groove (`R`, `r`) tangent to its top, the top moved down by
/// `d`: the block less the bore and the outer half of the ring below the new top, in closed
/// form, the face count kept.
#[test]
fn a_top_moves_down_beside_a_tangent_ring_groove() {
    let exact = |big: f64, small: f64, zc: f64, d: f64| {
        let top = 14.0 - d;
        let u = (top - zc).min(small);
        let theta = fmath::asin(u / small);
        let int_sqrt =
            0.5 * small * small * (theta + 0.5 * PI) + 0.5 * u * (small * small - u * u).sqrt();
        let int_quad = small * small * (u + small) - (u * u * u + small * small * small) / 3.0;
        1600.0 * top - PI * big * big * top - PI * (2.0 * big * int_sqrt + int_quad)
    };
    let mut wrong = Vec::new();
    for (big, small, d) in [
        (4.5, 1.0, 0.5),
        (6.0, 1.0, 0.5),
        (6.0, 2.0, 1.0),
        (6.0, 2.0, 0.5),
        (10.0, 4.0, 1.5),
    ] {
        let zc = 14.0 - small;
        let plate = op(
            &block([-20.0, -20.0, 0.0], [40.0, 40.0, 14.0]),
            &cylinder([0.0, 0.0, -1.0], big, 40.0),
            BooleanOp::Subtract,
        );
        let b = op(
            &plate,
            &torus([0.0, 0.0, zc], big, small),
            BooleanOp::Subtract,
        );
        let top = flat_through(&b, [18.0, 18.0, 14.0], [0.0, 0.0, 1.0]);
        let before = counts(&b)[0];
        match offset(&b, &[top], -d) {
            Ok(got) => {
                let (v, k, f) = (vol(&got), class(&got), counts(&got)[0]);
                let want = exact(big, small, zc, d);
                if k != Class::Solid || rel(v, want) > 1e-5 || f != before {
                    wrong.push(format!(
                        "R {big} r {small} d {d}: {k:?} {v} vs {want}, faces {f} vs {before}"
                    ));
                }
            }
            Err(e) => wrong.push(format!("R {big} r {small} d {d}: {e:?}")),
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// The edge of `b` nearest `q` (the nearest of 1000 points along each; `q` lies on one edge,
/// the pin's pick).
fn edge_at(b: &Brep, q: [f64; 3]) -> EdgeId {
    let q = Point3::new(q[0], q[1], q[2]);
    let mut best = (f64::INFINITY, None);
    for e in b.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            let d = (0..=1000)
                .map(|i| {
                    let t = interval.min() + interval.length() * f64::from(i) / 1000.0;
                    (curve.point(t) - q).length()
                })
                .fold(f64::INFINITY, f64::min);
            if d < best.0 {
                best = (d, Some(e.id()));
            }
        }
    }
    assert!(
        best.0 < 1e-6 * (1.0 + q.x.abs() + q.y.abs() + q.z.abs()),
        "no edge through {q:?}: {}",
        best.0
    );
    best.1.unwrap()
}

fn blended(b: &Brep, edges: Vec<EdgeId>, size: Size, section: Section) -> Result<Brep, String> {
    let asks = [BlendAsk {
        edges,
        size,
        section,
    }];
    with_cx(|cx| blend(b, &asks, cx))
        .map(|done| done.done.body)
        .map_err(|e| format!("{e:?}"))
}

fn round(b: &Brep, edges: Vec<EdgeId>, r: f64) -> Brep {
    blended(b, edges, Size::Radius(mm(r)), Section::Circle).unwrap()
}

/// Whether `b` was made by a route taken on another's refusal.
fn fell_back(b: &Brep) -> bool {
    b.noted().iter().any(|n| n.owed() == Some(Owed::ScxRetry))
}

fn shelled(b: &Brep, open: &[FaceId], t: f64) -> Result<Brep, scx_offset::OffsetError> {
    with_cx(|cx| shell(b, open, mm(-t), Join::Extend, cx)).map(|done| done.body)
}

/// #32663 (`a_block_rounded_by_a_ball_shells_open_at_its_top_past_the_wall_its_sides_meet_at`,
/// solidcraft#31742): the 60 x 40 x 25 block with its upright edges rounded off by a ball about
/// its centre, shelled inward open at its top; the pin's volumes (Simpson's rule over 200 000
/// slices of the block and ball each moved in by the wall).
#[test]
fn a_block_rounded_by_a_ball_shells_open_at_its_top() {
    let mut wrong = Vec::new();
    for (radius, wall, want) in [
        (35.95, 1.0, 7036.602915),
        (36.0, 0.5, 3588.964138),
        (36.0, 1.0, 7040.771951),
        (36.0, 2.0, 13536.816912),
    ] {
        let b = op(
            &block([-30.0, -20.0, 0.0], [60.0, 40.0, 25.0]),
            &sphere([0.0, 0.0, 12.5], radius),
            BooleanOp::Intersect,
        );
        let top = flat_through(&b, [0.0, 0.0, 25.0], [0.0, 0.0, 1.0]);
        match shelled(&b, &[top], wall) {
            Ok(got) => {
                let (v, k) = (vol(&got), class(&got));
                if k != Class::Solid || rel(v, want) > 1e-8 {
                    wrong.push(format!("ball {radius} wall {wall}: {k:?} {v} vs {want}"));
                }
            }
            Err(e) => wrong.push(format!("ball {radius} wall {wall}: {e:?}")),
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// A `l x w x h` box about the z axis, its uprights rounded `r` and its bottom loop chamfered
/// `d` (the pin's `chamfered_tray`).
fn chamfered_tray(l: f64, w: f64, h: f64, r: f64, d: f64) -> Result<Brep, String> {
    let (x, y) = (l / 2.0, w / 2.0);
    let b = block([-x, -y, 0.0], [l, w, h]);
    let uprights = [[-x, -y], [x, -y], [x, y], [-x, y]].map(|[a, c]| edge_at(&b, [a, c, h / 2.0]));
    let b = blended(&b, uprights.to_vec(), Size::Radius(mm(r)), Section::Circle)?;
    let bottom: Vec<EdgeId> = b
        .edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => [interval.min(), interval.max()]
                .iter()
                .all(|&t| curve.point(t).z.abs() < 1e-9),
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(bottom.len(), 8, "the bottom's four lines and four arcs");
    blended(
        &b,
        bottom,
        Size::Chamfer(Chamfer::Equal(mm(d))),
        Section::Chord,
    )
}

/// The volume of [`chamfered_tray`] (the pin's `chamfered_tray_volume`).
fn chamfered_tray_volume(l: f64, w: f64, h: f64, r: f64, d: f64) -> f64 {
    let k = 4.0 - PI;
    let rim = r - r.min(d);
    (l * w - k * r * r) * (h - d) + l * w * d - (l + w) * d * d + 4.0 / 3.0 * d * d * d
        - k * (r * r * r - rim * rim * rim) / 3.0
}

/// #32420 (`a_tray_shells_where_its_corner_cones_rim_moves_past_the_axis`, solidcraft#31521):
/// the 60 x 40 x 20 tray whose bottom chamfer nearly reaches its corner radius, shelled `t`
/// inward open at its top or closed: the hollow is the tray of the walls moved in by `t`.
#[test]
fn a_chamfered_tray_shells_where_its_corner_cones_rim_moves_past_the_axis() {
    let (l, w, h) = (60.0, 40.0, 20.0);
    let cases = [
        (4.0, 3.0, 1.0),
        (4.0, 3.0, 1.5),
        (4.0, 3.0, 1.7),
        (4.0, 3.0, 1.9),
        (4.0, 3.0, 2.0),
        (4.0, 3.0, 2.3),
        (4.0, 3.3, 0.5),
        (4.0, 3.3, 1.0),
        (4.0, 3.3, 1.6),
        (4.0, 3.5, 0.5),
        (4.0, 3.5, 0.8),
        (4.0, 3.5, 1.0),
        (4.0, 3.5, 1.1),
        (4.0, 3.9, 0.1),
        (4.0, 3.9, 0.2),
        (2.0, 1.5, 0.5),
        (2.0, 1.5, 1.0),
    ];
    let mut wrong = Vec::new();
    for (r, d, t) in cases {
        let b = match chamfered_tray(l, w, h, r, d) {
            Ok(b) => b,
            Err(e) => {
                wrong.push(format!("r {r} d {d}: tray: {e}"));
                continue;
            }
        };
        let outer = chamfered_tray_volume(l, w, h, r, d);
        assert!(
            rel(vol(&b), outer) < 1e-9,
            "r {r} d {d}: {} vs {outer}",
            vol(&b)
        );
        let top = flat_through(&b, [0.0, 0.0, h], [0.0, 0.0, 1.0]);
        for open in [true, false] {
            let floor = if open { t } else { 2.0 * t };
            let cavity = chamfered_tray_volume(
                l - 2.0 * t,
                w - 2.0 * t,
                h - floor,
                r - t,
                d - (2.0 - core::f64::consts::SQRT_2) * t,
            );
            let opened = if open { vec![top] } else { Vec::new() };
            match shelled(&b, &opened, t) {
                Ok(got) => {
                    let (v, k) = (vol(&got), class(&got));
                    if k != Class::Solid || rel(v, outer - cavity) >= 1e-9 {
                        wrong.push(format!(
                            "r {r} d {d} t {t} open {open}: {k:?} {v} vs {}",
                            outer - cavity
                        ));
                    }
                }
                Err(e) => wrong.push(format!("r {r} d {d} t {t} open {open}: {e:?}")),
            }
        }
    }
    assert!(
        wrong.is_empty(),
        "{} of {}: {wrong:#?}",
        wrong.len(),
        2 * cases.len()
    );
}

/// #32419 (`issue_32347_shell_chamfered_cylinder_far_from_origin`): a cylinder r 20s, h 30s,
/// its top rim chamfered 3s across the top and 4s down the side, shelled `t` inward open at its
/// bottom, at the origin and far from it, at scales 0.01, 1 and 1000; the closed form is the
/// chamfered cylinder less its inset by `t` (the inner chamfer gone once `t >= 6s`).
fn chamfered_cylinder_misses(cases: &[(&str, [f64; 3], f64, &[f64])]) -> (Vec<String>, usize) {
    let exact = |s: f64, t: f64| {
        let (r, h, d1, d2) = (20.0 * s, 30.0 * s, 3.0 * s, 4.0 * s);
        let top = r - d1;
        let outer = PI * r * r * (h - d2) + (PI * d2 / 3.0) * (r * r + r * top + top * top);
        let (ri, zi) = (r - t, h - t);
        let inner = if t >= 6.0 * s {
            PI * ri * ri * zi
        } else {
            let hyp = fmath::hypot(d1, d2);
            let top_in = r - d1 + (d1 - hyp) * t / d2;
            let side_in = h - d2 + (d2 - hyp) * t / d1;
            let d2_in = zi - side_in;
            PI * ri * ri * side_in + (PI * d2_in / 3.0) * (ri * ri + ri * top_in + top_in * top_in)
        };
        outer - inner
    };
    assert!((exact(1.0, 6.0) - 7068.0 * PI).abs() < 1e-10);
    let mut wrong = Vec::new();
    let mut n = 0;
    for &(label, base, s, ts) in cases {
        let (r, h, d1, d2) = (20.0 * s, 30.0 * s, 3.0 * s, 4.0 * s);
        let c = cylinder(base, r, h);
        let rim = edge_at(&c, [base[0], base[1] + r, base[2] + h]);
        let top = flat_through(&c, [base[0], base[1], base[2] + h], [0.0, 0.0, 1.0]);
        let size = Size::Chamfer(Chamfer::Distances {
            first: mm(d1),
            second: mm(d2),
            along: top,
        });
        let b = match blended(&c, vec![rim], size, Section::Chord) {
            Ok(b) => b,
            Err(e) => {
                wrong.push(format!("{label}: chamfer: {e}"));
                continue;
            }
        };
        let bottom = flat_through(&b, base, [0.0, 0.0, 1.0]);
        for &t in ts {
            n += 1;
            let want = exact(s, t);
            match shelled(&b, &[bottom], t) {
                Ok(got) => {
                    let (v, k) = (vol(&got), class(&got));
                    if k != Class::Solid || rel(v, want) > 1e-6 {
                        wrong.push(format!("{label} t {t}: {k:?} {v} vs {want}"));
                    }
                }
                Err(e) => wrong.push(format!("{label} t {t}: {e:?}")),
            }
        }
    }
    (wrong, n)
}

const FAR: [f64; 3] = [100_000.0, -200_000.0, 50_000.0];

#[test]
fn a_chamfered_cylinder_shells_far_from_the_origin() {
    let (wrong, n) = chamfered_cylinder_misses(&[
        ("s=1 origin", [0.0; 3], 1.0, &[5.99998, 6.0, 6.00002, 6.5]),
        (
            "s=1 far",
            FAR,
            1.0,
            &[5.99, 5.9999, 5.99998, 6.0, 6.00002, 6.5],
        ),
        (
            "s=0.01 origin",
            [0.0; 3],
            0.01,
            &[0.0599998, 0.06, 0.0600002, 0.065],
        ),
        (
            "s=0.01 far",
            FAR,
            0.01,
            &[
                0.05, 0.0599, 0.05998, 0.0599998, 0.06, 0.0600002, 0.06002, 0.065,
            ],
        ),
        (
            "s=1000 far",
            FAR,
            1000.0,
            &[
                5999.98, 5999.99998, 6000.0, 6000.00002, 6000.01, 6010.0, 6500.0,
            ],
        ),
    ]);
    assert!(wrong.is_empty(), "{} of {n}: {wrong:#?}", wrong.len());
}

/// #34153 (`issue_34135_shell_thin_chamfer_far_from_origin`): at scale 1000 a wall of 5999.99,
/// just under the inner chamfer's collapse at 6000, leaves a conical band (6000 - 5999.99) / 2
/// = 0.005 wide. The band is far above the part's resolution, so it stays: seven faces (outer
/// side, chamfer and top; the cavity's side, band and top; no bottom, the shell is open there),
/// at the origin and far from it, with the closed-form volume.
#[test]
fn a_chamfered_cylinder_shelled_just_short_of_its_inner_chamfer_keeps_the_band_far_away() {
    let cases: &[(&str, [f64; 3], f64, &[f64])] = &[
        ("s=1000 origin", [0.0; 3], 1000.0, &[5999.99]),
        ("s=1000 far", FAR, 1000.0, &[5999.99]),
    ];
    let (wrong, n) = chamfered_cylinder_misses(cases);
    assert!(wrong.is_empty(), "{} of {n}: {wrong:#?}", wrong.len());
    for &(label, base, s, ts) in cases {
        let (r, h) = (20.0 * s, 30.0 * s);
        let c = cylinder(base, r, h);
        let rim = edge_at(&c, [base[0], base[1] + r, base[2] + h]);
        let top = flat_through(&c, [base[0], base[1], base[2] + h], [0.0, 0.0, 1.0]);
        let size = Size::Chamfer(Chamfer::Distances {
            first: mm(3.0 * s),
            second: mm(4.0 * s),
            along: top,
        });
        let b = blended(&c, vec![rim], size, Section::Chord).unwrap();
        let bottom = flat_through(&b, base, [0.0, 0.0, 1.0]);
        let got = shelled(&b, &[bottom], ts[0]).unwrap();
        assert_eq!(got.faces().count(), 7, "{label}: the 0.005 band stays");
    }
}

/// The pin's wall 0.05999 at scale 0.01 far from the origin (and the same at the origin), the
/// inner chamfer left 5e-6 wide, under the tolerance: the band goes and the cavity's side and
/// top meet each at its own inset, as the pin builds it (row `PF5724`). Before, scx's offset
/// refused the hair and its plane section closed it by moving the top halfway down the hair,
/// 9.2e-6 (relative) over the closed form, 0.0222022551 for 0.0222020498.
#[test]
fn a_chamfered_cylinder_shells_far_from_the_origin_past_a_hair_chamfer() {
    let (wrong, n) = chamfered_cylinder_misses(&[
        ("s=0.01 far", FAR, 0.01, &[0.05999]),
        ("s=0.01 origin", [0.0; 3], 0.01, &[0.05998, 0.05999]),
    ]);
    assert!(wrong.is_empty(), "{} of {n}: {wrong:#?}", wrong.len());
    // The cavity's top is the top moved in by the wall, not moved on down the hair, and its
    // side the side moved in: at the origin, where 1e-9 tells them apart from the hair's
    // 3.3e-6 rise (`flat_through` finds exactly one such plane).
    let (s, t) = (0.01, 0.05999);
    let c = cylinder([0.0; 3], 20.0 * s, 30.0 * s);
    let rim = edge_at(&c, [0.0, 20.0 * s, 30.0 * s]);
    let top = flat_through(&c, [0.0, 0.0, 30.0 * s], [0.0, 0.0, 1.0]);
    let size = Size::Chamfer(Chamfer::Distances {
        first: mm(3.0 * s),
        second: mm(4.0 * s),
        along: top,
    });
    let b = blended(&c, vec![rim], size, Section::Chord).unwrap();
    let bottom = flat_through(&b, [0.0; 3], [0.0, 0.0, 1.0]);
    let got = shelled(&b, &[bottom], t).unwrap();
    flat_through(&got, [0.0, 0.0, 30.0 * s - t], [0.0, 0.0, 1.0]);
    let side = got
        .faces()
        .filter(|f| match f.surface() {
            Surface::Cylinder(cy) => (cy.radius().mm() - (20.0 * s - t)).abs() < 1e-12,
            _ => false,
        })
        .count();
    assert_eq!(side, 1, "the cavity's side on the cylinder r - t");
}

/// A 60 x 40 x 12 plate, its uprights rounded 8 and its bottom loop rounded `r`, a 15 wide
/// slot cut down to `h` at its front, shelled `t` inward open at its top, for each
/// `(r, h, walls)`: the misses against the pin's closed form (#32837's, which reads #32726's
/// where the moved round and slot floor are both there), and the count of cases.
fn slotted_plate_misses(cases: &[(f64, f64, &[f64])]) -> (Vec<String>, usize) {
    let (l, w, hb, rc) = (60.0, 40.0, 12.0_f64, 8.0);
    let exact = |r: f64, h: f64, t: f64| {
        let loop_round = |len: f64, wid: f64, c: f64, b: f64| {
            if b <= 0.0 {
                return 0.0;
            }
            let straight = 2.0 * (len - 2.0 * c) + 2.0 * (wid - 2.0 * c);
            (1.0 - 0.25 * PI) * b * b * straight
                + PI * b * b * ((2.0 - 0.5 * PI) * c - (5.0 / 3.0 - 0.5 * PI) * b)
        };
        let outer = l * w * hb
            - (4.0 - PI) * rc * rc * hb
            - loop_round(l, w, rc, r)
            - 15.0 * 8.0 * (hb - h);
        let (li, wi, hi, rci, ri) = (l - 2.0 * t, w - 2.0 * t, hb - t, rc - t, (r - t).max(0.0));
        let z_slot = (h - t).max(t);
        let dz = (r - z_slot).clamp(0.0, ri);
        let overlap = if dz > 0.0 && ri > 0.0 {
            let sq = (ri * ri - dz * dz).max(0.0).sqrt();
            ri * dz - 0.5 * (dz * sq + ri * ri * fmath::asin((dz / ri).min(1.0)))
        } else {
            0.0
        };
        let slot_in = (15.0 + 2.0 * t) * 8.0 * (hb - z_slot) - overlap * (15.0 + 2.0 * t);
        outer - (li * wi * hi - (4.0 - PI) * rci * rci * hi - loop_round(li, wi, rci, ri) - slot_in)
    };
    assert!((exact(4.0, 6.0, 2.01) - 8350.6714).abs() < 1e-3);
    let k = rc * (1.0 - core::f64::consts::FRAC_1_SQRT_2);
    let mut wrong = Vec::new();
    let mut n = 0;
    for &(r, h, walls) in cases {
        let plate = block([-30.0, -20.0, 0.0], [l, w, hb]);
        let uprights = [[-30.0, -20.0], [-30.0, 20.0], [30.0, -20.0], [30.0, 20.0]]
            .map(|[x, y]| edge_at(&plate, [x, y, 6.0]));
        let plate = round(&plate, uprights.to_vec(), rc);
        let bottom = [
            [0.0, -20.0],
            [0.0, 20.0],
            [-30.0, 0.0],
            [30.0, 0.0],
            [-30.0 + k, -20.0 + k],
            [30.0 - k, -20.0 + k],
            [-30.0 + k, 20.0 - k],
            [30.0 - k, 20.0 - k],
        ]
        .map(|[x, y]| edge_at(&plate, [x, y, 0.0]));
        let plate = round(&plate, bottom.to_vec(), r);
        let b = op(
            &plate,
            &block([-7.5, -24.0, h], [15.0, 12.0, 7.0]),
            BooleanOp::Subtract,
        );
        let top = flat_through(&b, [20.0, 10.0, 12.0], [0.0, 0.0, 1.0]);
        for &t in walls {
            n += 1;
            let want = exact(r, h, t);
            match shelled(&b, &[top], t) {
                Ok(got) => {
                    let (v, c) = (vol(&got), class(&got));
                    if c != Class::Solid || rel(v, want) > 1e-5 {
                        wrong.push(format!("r {r} h {h} t {t}: {c:?} {v} vs {want}"));
                    }
                    // A landed slot's route is chosen up front, never on a refusal.
                    if h - t <= if t < r { r } else { t } && fell_back(&got) {
                        wrong.push(format!("r {r} h {h} t {t}: ScxRetry"));
                    }
                }
                Err(e) => wrong.push(format!("r {r} h {h} t {t}: {e:?}")),
            }
        }
    }
    (wrong, n)
}

/// #32726 (`issue_32553_shell_slot_floor_just_past_round_inset`): walls just past
/// `h - t = r`, where the moved slot floor cuts into the moved bottom round.
#[test]
fn a_slotted_rounded_plate_shells_just_past_the_round_inset() {
    let (wrong, n) = slotted_plate_misses(&[
        (3.5, 5.5, &[2.008, 2.009, 2.012]),
        (4.0, 6.0, &[2.009, 2.0095, 2.01, 2.0105, 2.011]),
        (4.5, 6.5, &[2.0105, 2.011, 2.012, 2.014]),
        (5.0, 7.0, &[2.011, 2.012, 2.014]),
    ]);
    assert!(wrong.is_empty(), "{} of {n}: {wrong:#?}", wrong.len());
}

/// Row `PF5723`: the walls where the moved slot floor (at `h - t`) lands exactly on the moved
/// bottom round's top (at `t + (r - t) = r`), `h - t = r`: the front wall between them has no
/// height left, and the floor meets the round.
#[test]
fn a_slotted_rounded_plate_shells_where_its_slot_floor_meets_the_rounds_top() {
    let (wrong, n) = slotted_plate_misses(&[
        (3.5, 5.5, &[2.0]),
        (4.0, 6.0, &[2.0]),
        (4.5, 6.5, &[2.0]),
        (5.0, 7.0, &[2.0]),
        (3.0, 5.0, &[2.0]),
        (3.5, 5.0, &[1.5]),
    ]);
    assert!(wrong.is_empty(), "{} of {n}: {wrong:#?}", wrong.len());
}

/// Row `PF5723`: the same landing from both sides, the floor above the round's top by up to
/// 0.01 (`h - t > r`, a strip of the wall stays between them) and below it by as much (the
/// floor cuts the round), through the resolution on the way.
#[test]
fn a_slotted_rounded_plate_shells_on_both_sides_of_the_landing() {
    let off = [1e-2, 1e-3, 1e-4, 3e-5, 1e-5, 3e-6, 1e-6, 1e-7, 1e-9];
    let walls: Vec<f64> = off
        .iter()
        .map(|d| 2.0 - d)
        .chain([2.0])
        .chain(off.iter().rev().map(|d| 2.0 + d))
        .collect();
    let (wrong, n) = slotted_plate_misses(&[(4.0, 6.0, &walls), (3.0, 5.0, &walls)]);
    assert!(wrong.is_empty(), "{} of {n}: {wrong:#?}", wrong.len());
}

/// Row `PF5723`: the walls at and past the bottom round's radius, which drop the round from the
/// cavity's source; the slot's moved floor lands on the moved bottom (2.5) or passes it, and
/// the slot runs through the cavity's floor.
#[test]
fn a_slot_through_a_plates_rounded_bottom_edge_shells_past_the_rounds_radius() {
    let (wrong, n) = slotted_plate_misses(&[
        (2.5, 5.0, &[2.5, 2.8, 3.2]),
        (3.0, 5.0, &[3.2]),
        (3.0, 6.0, &[3.2]),
    ]);
    assert!(wrong.is_empty(), "{} of {n}: {wrong:#?}", wrong.len());
}

/// Row `PF5723`: the landing on the moved bottom itself, `h - t = t`, from both sides, past the
/// bottom round's radius.
#[test]
fn a_slotted_plate_shells_on_both_sides_of_its_slot_floors_landing_on_the_bottom() {
    let off = [1e-2, 1e-3, 1e-4, 1e-5, 1e-6, 1e-9];
    let walls: Vec<f64> = off
        .iter()
        .map(|d| 3.0 - d)
        .chain([3.0])
        .chain(off.iter().rev().map(|d| 3.0 + d))
        .collect();
    let (wrong, n) = slotted_plate_misses(&[(2.5, 6.0, &walls)]);
    assert!(wrong.is_empty(), "{} of {n}: {wrong:#?}", wrong.len());
}

/// A 40 x 40 x 10 block with a notch 6 wide through its front, its end a half round of radius 3
/// reaching y = 36.
fn round_ended_notch() -> Brep {
    op(
        &op(
            &block([0.0; 3], [40.0, 40.0, 10.0]),
            &block([17.0, -1.0, -1.0], [6.0, 34.0, 12.0]),
            BooleanOp::Subtract,
        ),
        &cylinder([20.0, 33.0, -1.0], 3.0, 12.0),
        BooleanOp::Subtract,
    )
}

/// [`round_ended_notch`] shelled closed by 2: the round's offset is tangent to the back wall's
/// at (20, 38), where the cavity would pinch along a line, so it is refused, though the face
/// has one loop; 1.9 builds.
#[test]
fn a_round_ended_notch_tangent_to_the_back_once_shelled_stays_refused() {
    let b = round_ended_notch();
    let s = shelled(&b, &[], 1.9).unwrap_or_else(|e| panic!("{e:?}"));
    assert_eq!(class(&s), Class::Solid);
    let e = shelled(&b, &[], 2.0).unwrap_err();
    assert!(
        matches!(e, scx_offset::OffsetError::WallsTouch { .. }),
        "{e:?}"
    );
}

/// A 40 x 30 x 10 block with a hole of radius 5 through it, `y` from its front, its walls rounded
/// outward and 2 thick, open at the top. The cavity is the inset rectangle less a disc of radius 7:
/// at 9 the disc touches the rectangle's side, and the planar Boolean that makes the section pinches
/// it there, so the shell is refused; a little to either side it is built.
#[test]
fn a_hole_whose_wall_touches_the_front_walls_inside_is_refused() {
    let made = |y: f64| {
        let b = op(
            &block([0.0; 3], [40.0, 30.0, 10.0]),
            &cylinder([20.0, y, -1.0], 5.0, 12.0),
            BooleanOp::Subtract,
        );
        let top = face_in_box(&b, [0.0, 0.0, 10.0], [40.0, 30.0, 10.0]);
        with_cx(|cx| shell(&b, &[top], mm(-2.0), Join::Round, cx)).map(|done| done.body)
    };
    // The disc of radius 7 about (20, y) past the line y = 2.
    let past = |y: f64| {
        let h = y - 2.0;
        if h >= 7.0 {
            0.0
        } else {
            49.0 * fmath::acos(h / 7.0) - h * f64::sqrt(49.0 - h * h)
        }
    };
    for y in [8.9, 9.1] {
        let s = made(y).unwrap_or_else(|e| panic!("{y}: {e:?}"));
        assert_eq!(class(&s), Class::Solid, "{y}");
        let cavity = 8.0 * (36.0 * 26.0 - 49.0 * PI + past(y));
        let want = 10.0 * (1200.0 - 25.0 * PI) - cavity;
        assert!((vol(&s) - want).abs() < 1e-6 * want, "{y}: {}", vol(&s));
    }
    let e = made(9.0).unwrap_err();
    assert!(
        matches!(e, scx_offset::OffsetError::WallsTouch { .. }),
        "{e:?}"
    );
}

/// Row `PF6814`: [`round_ended_notch`] shelled closed by `t` past 2: the round's offset passes the
/// back wall's, so the cavity comes apart in two, one each side of the notch. It is the inset
/// square less the notch grown by `t`: a strip of half width `3 + t` up to the round's axis at
/// `y = 33`, and the round of that radius above it, cut off by the back wall's offset.
#[test]
fn a_round_ended_notch_shelled_past_the_back_leaves_two_cavities() {
    for t in [2.001, 2.1, 2.5] {
        let s = shelled(&round_ended_notch(), &[], t).unwrap_or_else(|e| panic!("{t}: {e:?}"));
        assert_eq!(class(&s), Class::Solid, "{t}");
        let empty = s.regions().filter(|r| !r.is_solid()).count();
        assert_eq!(empty, 3, "{t}: the outside and two cavities");
        let (r, top) = (3.0 + t, 7.0 - t);
        let cap = top * (r * r - top * top).sqrt() + r * r * fmath::asin(top / r);
        let side = 40.0 - 2.0 * t;
        let cavity = (side * side - 2.0 * r * (33.0 - t) - cap) * (10.0 - 2.0 * t);
        let notch = (6.0 * 33.0 + 4.5 * PI) * 10.0;
        let want = 16000.0 - notch - cavity;
        assert!(rel(vol(&s), want) < 1e-9, "{t}: {} vs {want}", vol(&s));
    }
}

/// A cut in a frame's coordinates: a box by its corner and size, an upright cylinder by its
/// foot, radius and height, or a cylinder along y by a point of its axis, its radius and length.
enum Cut {
    Box([f64; 3], [f64; 3]),
    Round([f64; 3], f64, f64),
    Bore([f64; 3], f64, f64),
}

/// The block 80 x 40 x 10 (its corner at the origin of `f`) less `cuts`, in the order given.
fn cut_block(f: &Frame, cuts: &[&Cut]) -> Brep {
    let at = |p: [f64; 3]| {
        let o = f.origin() + f.x().as_vec() * p[0] + f.y().as_vec() * p[1] + f.z().as_vec() * p[2];
        Frame::new(o, f.z().as_vec(), f.x().as_vec()).unwrap()
    };
    cuts.iter().fold(block_on(f, [80.0, 40.0, 10.0]), |b, c| {
        let tool = match c {
            Cut::Box(p, size) => block_on(&at(*p), *size),
            Cut::Round(p, r, h) => cylinder_on(&at(*p), *r, *h),
            Cut::Bore(p, r, l) => {
                let along = Frame::new(at(*p).origin(), f.y().as_vec(), f.x().as_vec());
                cylinder_on(&along.unwrap(), *r, *l)
            }
        };
        op(&b, &tool, BooleanOp::Subtract)
    })
}

/// A notch 6 wide through the block at `x`, its flat end at `y`.
fn flat_notch(x: f64, y: f64) -> Cut {
    Cut::Box([x - 3.0, -1.0, -1.0], [6.0, y + 1.0, 12.0])
}

/// A slot 10 wide and 12 long into the block's front at `x`, its floor at `h`.
fn front_slot(x: f64, h: f64) -> Cut {
    Cut::Box([x - 5.0, -1.0, h], [10.0, 13.0, 12.0])
}

/// Row `PF5723`: a flat notch or a slot alone, its end moved exactly onto the moved face
/// behind it (4 = 2 + 2) and past it, shelled closed by 2, square to the axes and turned. The
/// cavity is the block's inset 76 x 36 x 6 less the grown cut inside it: 10 x 36 x 6 for the
/// notch, 14 x 12 x 6 for the slot.
#[test]
fn a_cut_whose_end_lands_on_the_wall_behind_it_shells() {
    for f in [up([0.0; 3]), turned_at([12.0, -7.0, 3.0], 0.3)] {
        for (cut, taken, grown) in [
            (flat_notch(60.0, 36.0), 6.0 * 36.0 * 10.0, 10.0 * 36.0 * 6.0),
            (flat_notch(60.0, 36.5), 6.0 * 36.5 * 10.0, 10.0 * 36.0 * 6.0),
            (front_slot(60.0, 4.0), 10.0 * 12.0 * 6.0, 14.0 * 12.0 * 6.0),
            (front_slot(60.0, 3.5), 10.0 * 12.0 * 6.5, 14.0 * 12.0 * 6.0),
        ] {
            let b = cut_block(&f, &[&cut]);
            let s = shelled(&b, &[], 2.0).unwrap_or_else(|e| panic!("{e:?}"));
            assert_eq!(class(&s), Class::Solid);
            assert!(!fell_back(&s), "chosen up front");
            let want = 32000.0 - taken - (76.0 * 36.0 * 6.0 - grown);
            assert!(rel(vol(&s), want) < 1e-9, "{} vs {want}", vol(&s));
        }
    }
}

/// Row `PF5723` (review 1222fO): the same cuts beside a pinch of the cavity they have no part
/// in, a round-ended notch tangent to the back once shelled, a hole tangent to the front or
/// a bore tangent to the top and bottom.
/// The pinch is refused whichever cut comes first, on whichever side it stands, and on
/// whichever face: the notches share the top and bottom, the slot's strip is on the front.
#[test]
fn a_pinch_beside_a_cut_that_lands_stays_refused() {
    let mut wrong = Vec::new();
    for (pinch, land) in [(20.0, 60.0), (60.0, 20.0)] {
        let round_end = [
            Cut::Box([pinch - 3.0, -1.0, -1.0], [6.0, 34.0, 12.0]),
            Cut::Round([pinch, 33.0, -1.0], 3.0, 12.0),
        ];
        let hole = [Cut::Round([pinch, 7.0, -1.0], 3.0, 12.0)];
        // Tangent to the top and bottom: its loops touch the front's and back's, not the faces a
        // notch's strip is on, and it is a feature the split could take off by itself.
        let bore = [Cut::Bore([pinch, -1.0, 5.0], 1.0, 42.0)];
        for pinched in [round_end.as_slice(), hole.as_slice(), bore.as_slice()] {
            for cut in [
                flat_notch(land, 36.0),
                flat_notch(land, 36.5),
                front_slot(land, 4.0),
                front_slot(land, 3.5),
            ] {
                let mut cuts: Vec<&Cut> = pinched.iter().collect();
                cuts.push(&cut);
                for turn in 0..2 {
                    let e = shelled(&cut_block(&up([0.0; 3]), &cuts), &[], 2.0);
                    if !matches!(e, Err(scx_offset::OffsetError::WallsTouch { .. })) {
                        wrong.push(format!(
                            "pinch at {pinch}, {} cuts, order {turn}: {:?}",
                            cuts.len(),
                            e.map(|b| vol(&b))
                        ));
                    }
                    cuts.rotate_right(1);
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}: {wrong:#?}", wrong.len());
}

/// Row `PF5723`: a cut that lands, in a drilled block with another feature the wall breaks through
/// (a blind hole near a corner, a flange thinner than two walls, a pocket whose floor is),
/// shelled closed by 2. The shell is the one with no cut there, less what the cut takes, plus
/// what the grown cut takes off the cavity; and it owes what that shell owes.
#[test]
fn a_cut_that_lands_beside_a_feature_the_wall_breaks_through_shells() {
    let whole = block([0.0; 3], [80.0, 40.0, 10.0]);
    let drilled = op(
        &whole,
        &cylinder([30.0, 20.0, -1.0], 3.0, 12.0),
        BooleanOp::Subtract,
    );
    let flange = block([-10.0, 0.0, 0.0], [11.0, 40.0, 3.0]);
    let blind = cylinder([6.5, 6.5, 5.0], 5.0, 20.0);
    let pocket = block([10.0, 10.0, 3.0], [10.0, 10.0, 12.0]);
    let rib = block([10.0, 0.0, 9.0], [3.0, 40.0, 9.0]);
    let edge = block([0.0, 0.0, 9.0], [3.0, 40.0, 9.0]);
    let mut wrong = Vec::new();
    for (name, b) in [
        ("rib", op(&drilled, &rib, BooleanOp::Union)),
        ("edge rib", op(&drilled, &edge, BooleanOp::Union)),
        ("flange", op(&drilled, &flange, BooleanOp::Union)),
        ("blind", op(&drilled, &blind, BooleanOp::Subtract)),
        ("pocket", op(&drilled, &pocket, BooleanOp::Subtract)),
    ] {
        let plain = shelled(&b, &[], 2.0).unwrap_or_else(|e| panic!("{name}: {e:?}"));
        // The wall closes a flange or a rib, so it holds no cavity, and the cavity beside a landed
        // cut is chosen from the planes, with no retry.
        let closed = ["flange", "rib", "edge rib"].contains(&name);
        if closed {
            // The block's inset less the drilled hole grown.
            let cavity = 76.0 * 36.0 * 6.0 - 25.0 * PI * 6.0;
            assert!(rel(vol(&plain), vol(&b) - cavity) < 1e-9);
        }
        for (at, size, taken, grown) in [
            ([57.0, -1.0, -1.0], [6.0, 37.0, 12.0], 2160.0, 2160.0),
            ([57.0, -1.0, -1.0], [6.0, 37.5, 12.0], 2190.0, 2160.0),
            ([55.0, -1.0, 4.0], [10.0, 13.0, 12.0], 720.0, 1008.0),
            ([55.0, -1.0, 3.5], [10.0, 13.0, 12.0], 780.0, 1008.0),
        ] {
            let want = vol(&plain) - taken + grown;
            match shelled(&op(&b, &block(at, size), BooleanOp::Subtract), &[], 2.0) {
                Ok(s) => {
                    let (c, v) = (class(&s), vol(&s));
                    if c != Class::Solid
                        || rel(v, want) > 1e-9
                        || fell_back(&s) != (!closed && fell_back(&plain))
                    {
                        wrong.push(format!("{name} {at:?} {size:?}: {c:?} {v} vs {want}"));
                    }
                }
                Err(e) => wrong.push(format!("{name} {at:?} {size:?}: {e:?}")),
            }
        }
    }
    assert!(wrong.is_empty(), "{}: {wrong:#?}", wrong.len());
}

/// #32837 (`issue_32555_shell_open_plate_slot_through_rounded_bottom_edge`): the slot down
/// through the bottom round, walls on both sides of the round's inset.
#[test]
fn a_slot_through_a_plates_rounded_bottom_edge_shells_open() {
    let w5: &[f64] = &[1.5, 2.2, 2.5, 2.8, 3.2];
    let w3: &[f64] = &[1.5, 2.5, 3.2];
    let (wrong, n) = slotted_plate_misses(&[
        (2.5, 5.0, &[1.5, 2.2]),
        (3.0, 5.0, &[1.5, 2.001, 2.2, 2.5, 2.8]),
        (3.25, 5.0, w5),
        (3.5, 5.0, &[2.2, 2.5, 2.8, 3.2]),
        (4.0, 5.0, w5),
        (4.0, 6.0, w5),
        (4.0, 7.0, w5),
        (3.0, 6.0, &[1.5, 2.5]),
        (5.0, 7.0, w3),
        (6.0, 8.0, w3),
    ]);
    assert!(wrong.is_empty(), "{} of {n}: {wrong:#?}", wrong.len());
}

/// The area of the disc of radius `r` on the near side of a line `h` from its centre.
fn disc_below(r: f64, h: f64) -> f64 {
    if h >= r {
        return PI * r * r;
    }
    PI * r * r - (r * r * fmath::acos(h / r) - h * (r * r - h * h).sqrt())
}

fn shell_misses(
    b: &Brep,
    open: &[FaceId],
    t: f64,
    want: f64,
    what: &str,
    tol: f64,
) -> Option<String> {
    match shelled(b, open, t) {
        Ok(got) => {
            let (v, k) = (vol(&got), class(&got));
            (k != Class::Solid || rel(v, want) > tol)
                .then(|| format!("{what}, wall {t}: {k:?} {v} vs {want}"))
        }
        Err(e) => Some(format!("{what}, wall {t}: {e:?}")),
    }
}

/// #32183 (`a_cylinder_wall_split_beside_a_flat_shells_alike_modelled_and_read_back`, #27815):
/// a cylinder wall its seam splits in two, a short face beside a flat and the rest: a D plate
/// R 25 cut at y = 15 (its seam turned 0.6131 rad, as SolidCraft's are) shelled open at its top,
/// and a block with a round groove r 5 along its top, closed. The shell is the body less the
/// cavity in closed form. The pin's read-back variant rewrites its own record's NURBS form and
/// has no scx counterpart; the modelled bodies are the same faces on the same surfaces.
#[test]
fn a_cylinder_wall_split_beside_a_flat_shells() {
    let mut wrong = Vec::new();
    for wall in [1.0, 1.45, 2.0, 3.0] {
        let c = {
            let d = Document::default();
            scx_make::cylinder(
                &turned_at([0.0; 3], 0.6131),
                mm(25.0),
                mm(10.0),
                &mut PlainCx::new().cx(&d),
            )
            .unwrap()
            .body
        };
        let b = op(
            &c,
            &block([-30.0, 15.0, -5.0], [60.0, 20.0, 20.0]),
            BooleanOp::Subtract,
        );
        let want =
            disc_below(25.0, 15.0) * 10.0 - disc_below(25.0 - wall, 15.0 - wall) * (10.0 - wall);
        let top = flat_through(&b, [0.0, 0.0, 10.0], [0.0, 0.0, 1.0]);
        wrong.extend(shell_misses(&b, &[top], wall, want, "D plate", 1e-9));
    }
    let (s, c) = fmath::sin_cos(0.6131_f64);
    for arc in [252.0_f64, 272.0, 300.0, 340.0] {
        let depth = 5.0 * fmath::cos((180.0 - arc / 2.0).to_radians());
        let groove = {
            let d = Document::default();
            let f = Frame::new(
                Point3::new(0.0, -30.0, 20.0 - depth),
                Vec3::new(0.0, 1.0, 0.0),
                Vec3::new(c, 0.0, s),
            )
            .unwrap();
            scx_make::cylinder(&f, mm(5.0), mm(60.0), &mut PlainCx::new().cx(&d))
                .unwrap()
                .body
        };
        let b = op(
            &block([-25.0, -25.0, 0.0], [50.0, 50.0, 20.0]),
            &groove,
            BooleanOp::Subtract,
        );
        for wall in [0.5, 1.0, 2.0] {
            let want = (1000.0 - disc_below(5.0, depth)) * 50.0
                - ((50.0 - 2.0 * wall) * (20.0 - 2.0 * wall)
                    - disc_below(5.0 + wall, depth - wall))
                    * (50.0 - 2.0 * wall);
            wrong.extend(shell_misses(
                &b,
                &[],
                wall,
                want,
                &format!("groove of {arc} degrees"),
                1e-9,
            ));
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// Gauss-Legendre, 8 points on each of 8 equal pieces of `[a, b]` (the pin test's rule).
fn gauss(a: f64, b: f64, f: &dyn Fn(f64) -> f64) -> f64 {
    const X: [(f64, f64); 4] = [
        (0.183_434_642_495_649_8, 0.362_683_783_378_362),
        (0.525_532_409_916_329, 0.313_706_645_877_887_3),
        (0.796_666_477_413_626_7, 0.222_381_034_453_374_48),
        (0.960_289_856_497_536_3, 0.101_228_536_290_376_26),
    ];
    let h = (b - a) / 16.0;
    (0..8)
        .map(|i| a + h * f64::from(2 * i + 1))
        .map(|m| {
            X.iter()
                .map(|&(x, w)| w * h * (f(m - h * x) + f(m + h * x)))
                .sum::<f64>()
        })
        .sum()
}

/// #31919 (`a_closed_hollow_with_a_short_sphere_or_torus_patch_builds`, #31382): a closed
/// hollow whose sphere or torus faces show a short arc: a 60 x 40 x 25 box's corners cut by a
/// ball about its centre, and a ring R 50, r 0.5 cut by a ball r 0.6 about its tube's centre,
/// shelled closed. The solid is the body less its inward offset, in closed form but for one
/// smooth Gauss sum.
#[test]
fn a_closed_hollow_with_a_short_sphere_or_torus_patch_builds() {
    let boxed = |a: f64, b: f64, c: f64, r: f64| {
        let beyond = |z: f64| {
            let q = r * r - z * z;
            let x0 = (q - b * b).sqrt();
            let under = |x: f64| 0.5 * (x * (q - x * x).sqrt() + q * fmath::asin(x / q.sqrt()));
            b * (a - x0) - (under(a) - under(x0))
        };
        8.0 * (a * b * c - gauss((r * r - a * a - b * b).max(0.0).sqrt(), c, &beyond))
    };
    let mut wrong = Vec::new();
    for (r, wall) in [
        (37.0, 0.8),
        (37.0, 1.4),
        (37.0, 1.6),
        (37.0, 1.7),
        (36.5, 2.2),
        (36.5, 2.4),
        (35.75, 3.5),
        (35.75, 3.8),
    ] {
        let b = op(
            &block([-30.0, -20.0, 0.0], [60.0, 40.0, 25.0]),
            &sphere([0.0, 0.0, 12.5], r),
            BooleanOp::Intersect,
        );
        let want =
            boxed(30.0, 20.0, 12.5, r) - boxed(30.0 - wall, 20.0 - wall, 12.5 - wall, r - wall);
        wrong.extend(shell_misses(
            &b,
            &[],
            wall,
            want,
            &format!("ball {r}"),
            1e-9,
        ));
    }
    let lens = |m: f64, r: f64| {
        let n = 48;
        gauss(0.0, m, &|rho| {
            let ring = (0..n).map(|j| {
                let s = 50.0 + rho * fmath::cos(2.0 * PI * f64::from(j) / f64::from(n));
                4.0 * s * fmath::asin(((r * r - rho * rho) / (200.0 * s)).sqrt())
            });
            rho * 2.0 * PI / f64::from(n) * ring.sum::<f64>()
        })
    };
    for wall in [0.02, 0.03, 0.04, 0.05] {
        let ring = torus([0.0; 3], 50.0, 0.5);
        let b = op(&ring, &sphere([50.0, 0.0, 0.0], 0.6), BooleanOp::Intersect);
        let want = lens(0.5, 0.6) - lens(0.5 - wall, 0.6 - wall);
        wrong.extend(shell_misses(&b, &[], wall, want, "ring", 1e-9));
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// #32864 (`issue_32854_thicken_lofted_cone_near_tip_far_from_origin`): the loft sheet of a
/// circle r0 to a tiny circle r1 a height h above it (a cone cut just short of its tip),
/// thickened `t` away from its axis, at the origin and far from it, at scales 1 and 1000: the
/// volume `pi t (slant (r0 + r1) + t h)`.
#[test]
#[ignore = "PF4590 follow-up (row to come): thicken refuses Unsupported(TopologyChanges) on every case"]
fn a_lofted_cone_with_a_tiny_tip_thickens_far_from_the_origin() {
    use scx_curve::{Circle, Curve};
    use scx_make::PatchSide;
    use scx_num::extent1d::Extent1d;
    use scx_num::frame::Sense;
    use scx_offset::{Thicken, thicken};
    let exact = |r0: f64, r1: f64, h: f64, t: f64| {
        let slant = fmath::hypot(h, r0 - r1);
        PI * t * (slant * (r0 + r1) + t * h)
    };
    assert!((exact(15.00002, 2e-5, 20.0, 2.0) - (415_001.0 / 500.0) * PI).abs() < 1e-9);
    let circle = |o: [f64; 3], r: f64| {
        let c = Circle::new(up(o), mm(r), Sense::Forward).unwrap();
        vec![PatchSide::new(
            Curve::Circle(c),
            Extent1d::new(0.0, 2.0 * PI).unwrap(),
        )]
    };
    let far = [100_000.0, -200_000.0, 50_000.0];
    let mut cases: Vec<(f64, f64, f64, f64, [f64; 3])> = [
        [0.0; 3],
        [100_000.0, 0.0, 0.0],
        [300_000.0, 0.0, 0.0],
        [0.0, 0.0, 50_000.0],
        [0.0, -100_000.0, 0.0],
        far,
        [0.0, -200_000.0, 0.0],
        [100_000.0, -200_000.0, 0.0],
        [0.0, -400_000.0, 0.0],
    ]
    .into_iter()
    .map(|o| (15.00002, 2e-5, 20.0, 2.0, o))
    .collect();
    cases.extend([0.5, 1.0, 4.0].map(|t| (15.00002, 2e-5, 20.0, t, far)));
    cases.extend([[0.0; 3], far].map(|o| (15_000.000_02, 2e-5, 20_000.0, 2000.0, o)));
    let mut wrong = Vec::new();
    for &(r0, r1, h, t, o) in &cases {
        let what = format!("r0 {r0} h {h} t {t} at {o:?}");
        let sheet = {
            let d = Document::default();
            scx_make::loft::loft_sheet(
                &[circle(o, r0), circle([o[0], o[1], o[2] + h], r1)],
                1,
                [scx_make::loft::Leave::default(); 2],
                &mut PlainCx::new().cx(&d),
            )
        };
        let sheet = match sheet {
            Ok(s) => s.body,
            Err(e) => {
                wrong.push(format!("{what}: loft: {e:?}"));
                continue;
            }
        };
        let how = Thicken::Toward {
            point: Point3::new(o[0] + 2.0 * r0, o[1], o[2] + h / 2.0),
            thickness: mm(t),
        };
        match with_cx(|cx| thicken(&sheet, how, Join::Extend, cx)) {
            Ok(got) => {
                let want = exact(r0, r1, h, t);
                let (v, k) = (vol(&got.body), class(&got.body));
                if k != Class::Solid || rel(v, want) > 1e-6 {
                    wrong.push(format!("{what}: {k:?} {v} vs {want}"));
                }
            }
            Err(e) => wrong.push(format!("{what}: {e:?}")),
        }
    }
    assert!(
        wrong.is_empty(),
        "{} of {}: {wrong:#?}",
        wrong.len(),
        cases.len()
    );
}
