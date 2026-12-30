// Written for solidcorex. Apache-2.0.
//! A shelled block's sides drafted in as far as, or past, its inner walls (the pin's #32349,
//! row `PF4578`): the tops of the walls go and the drafted sides cut the inner walls down.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_brep::op::{Cx, Done, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_local::Drafted;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_offset::{Join, OffsetError};
use scx_surface::{Plane, Surface};

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn class(b: &Brep) -> Class {
    with_cx(|cx| scx_check::check(b, cx, Scope::Import).unwrap().class)
}

/// The plane face of `b` on the plane square to axis `axis` at coordinate `at`.
fn plane_face(b: &Brep, axis: usize, at: f64) -> FaceId {
    let found: Vec<FaceId> = b
        .faces()
        .filter(|f| {
            let Surface::Plane(p) = f.surface() else {
                return false;
            };
            let (o, z) = (p.frame().origin(), p.frame().z().as_vec());
            let (oa, za) = ([o.x, o.y, o.z][axis], [z.x, z.y, z.z][axis]);
            (oa - at).abs() <= 1e-9 * at.abs().max(1.0) && (za.abs() - 1.0).abs() < 1e-9
        })
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(found.len(), 1, "axis {axis} at {at}");
    found[0]
}

/// Whether an edge of `b` records the pin's retry.
fn retried(b: &Brep) -> bool {
    b.edges()
        .any(|e| e.accuracy().and_then(|r| r.basis.owed()) == Some(Owed::PinRetry))
}

/// A 60 x 40 x 25 block (times `k`) with its corner at `at`, shelled to walls `t = 3` (times
/// `k`) thick with its top open, its four sides drafted about the bottom, leaning in by
/// `s = (t - w) / c` per unit of height, so that at the top they reach `w` short of the inner
/// walls; with the closed-form volume. The drafted sides cut the inner walls from
/// `z* = min(t / s, c)` up: with the section `A(z) = (a - 2 s z)(b - 2 s z)` and `F(p, q)` its
/// integral from `p` to `q`, `V = F(0, c) - (a - 2t)(b - 2t)(z* - t) - F(z*, c)`.
fn drafted(k: f64, w: f64, at: [f64; 3]) -> (Result<Done<Drafted>, OffsetError>, f64) {
    let (a, b, c, t) = (60.0 * k, 40.0 * k, 25.0 * k, 3.0 * k);
    let s = (t - w) / c;
    let section = |p: f64, q: f64| {
        a * b * (q - p) - (a + b) * s * (q * q - p * p)
            + 4.0 / 3.0 * s * s * (q * q * q - p * p * p)
    };
    let z = (t / s).min(c);
    let want = section(0.0, c) - (a - 2.0 * t) * (b - 2.0 * t) * (z - t) - section(z, c);
    let corner = Point3::new(at[0], at[1], at[2]);
    let frame = Frame::new(corner, Vec3::Z, Vec3::X).unwrap();
    let d = Document::default();
    let block = scx_make::block(
        &frame,
        [a, b, c].map(Length::from_mm),
        &mut PlainCx::new().cx(&d),
    )
    .unwrap()
    .body;
    let open = plane_face(&block, 2, at[2] + c);
    let shelled =
        with_cx(|cx| scx_offset::shell(&block, &[open], Length::from_mm(-t), Join::Extend, cx))
            .unwrap()
            .body;
    let sides = [
        plane_face(&shelled, 0, at[0]),
        plane_face(&shelled, 0, at[0] + a),
        plane_face(&shelled, 1, at[1]),
        plane_face(&shelled, 1, at[1] + b),
    ];
    let neutral = Plane::new(frame);
    let angle = fmath::atan(s);
    let done = with_cx(|cx| {
        scx_offset::draft_faces(
            &shelled,
            &sides,
            &neutral,
            UnitVec3::Z,
            scx_local::DraftAngle::FromPull(angle),
            cx,
        )
    });
    (done, want)
}

/// `PF4578`, the pin's `a_shelled_blocks_sides_drafted_past_its_walls_cut_them_down` (#32349),
/// on [`drafted`]'s block: `w` 0, knife edges at the top; -0.0001 and -0.01, just past the
/// inner walls; -3, from half way down; at scales 0.01, 1 and 1000, at the origin and moved
/// to (100000, -200000, 50000). The tops of the walls go and the drafted sides cut the inner
/// walls down. The draft as it was refuses each (main: a break-through at `w` 0, a face with
/// no uv box past it); the pocket filled, drafted and cut again builds each, owing the pin's
/// retry. The pin builds all twenty rows to within 1e-9 of the closed form (1e-8 moved far,
/// where a coordinate rounds by about 1e5 x 2^-52 = 2.2e-11), each with 10 faces: the four
/// drafted sides, the bottom, the four inner walls and the floor (probed at the pin
/// 8bab5bcad1: 10 faces, 20 edges, 12 vertices).
#[test]
fn a_shelled_blocks_sides_drafted_past_its_walls_cut_them_down() {
    let rows: [(f64, f64); 10] = [
        (0.01, 0.0),
        (0.01, -0.0001),
        (0.01, -0.01),
        (1.0, 0.0),
        (1.0, -0.0001),
        (1.0, -0.01),
        (1.0, -3.0),
        (1000.0, 0.0),
        (1000.0, -0.0001),
        (1000.0, -0.01),
    ];
    let mut failed = Vec::new();
    for (k, w) in rows {
        for at in [[0.0; 3], [100_000.0, -200_000.0, 50_000.0]] {
            let row = format!("scale {k}, w {w}, at {:?}", at[0]);
            let (done, want) = drafted(k, w, at);
            let done = match done {
                Ok(done) => done,
                Err(e) => {
                    failed.push(format!("{row}: {e:?}"));
                    continue;
                }
            };
            let got = vol(&done.body);
            let bound = if at[0] == 0.0 { 1e-9 } else { 1e-8 };
            let faces = done.body.faces().count();
            let class = class(&done.body);
            if class != Class::Solid
                || (got - want).abs() > bound * want
                || faces != 10
                || !retried(&done.body)
            {
                failed.push(format!(
                    "{row}: {class:?}, volume {got:.13e}, want {want:.13e}, {faces} faces, \
                     retried {}",
                    retried(&done.body)
                ));
            }
        }
    }
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}

/// The sides stopping 0.5 short of the inner walls at the top (scale 1, at the origin and
/// moved far): the draft as it always was builds it, the top of the walls a ring 0.5 wide,
/// with no retry: the closed form with `z* = c`, 11 faces (the pin's 13566.333333333, 11
/// faces, 24 edges, 16 vertices, probed at 8bab5bcad1).
#[test]
fn a_shelled_blocks_sides_drafted_short_of_its_walls_keep_their_tops() {
    for at in [[0.0; 3], [100_000.0, -200_000.0, 50_000.0]] {
        let (done, want) = drafted(1.0, 0.5, at);
        let done = done.unwrap();
        let got = vol(&done.body);
        let bound = if at[0] == 0.0 { 1e-9 } else { 1e-8 };
        assert!(
            (got - want).abs() <= bound * want,
            "{at:?}: {got} vs {want}"
        );
        assert!((want - 13_566.333_333_333).abs() < 1e-6, "{want}");
        assert_eq!(class(&done.body), Class::Solid, "{at:?}");
        assert_eq!(done.body.faces().count(), 11, "{at:?}");
        assert!(!retried(&done.body), "{at:?}");
    }
}
