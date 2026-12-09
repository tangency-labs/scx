// Written for solidcorex. Apache-2.0.
//! A loft continued flush by an extrusion, shelled open at its top (the pin's
//! `fork_2e1bb8c_four_face_vertex_split.rs`, #28040 and #28197): four plane faces meet at
//! the loft's end corner, three of their edges convex and one concave, and their planes
//! moved in by the wall no longer meet in one point. The corner parts into an edge, the
//! nearest cuts kept, and the shell reaches its closed form: the duct less the cavity, the
//! cavity's sides and bottom the duct's moved in by the wall, integrated apart from the
//! kernel. The corner is parted on the offset's own route (`planar`'s split of a corner of
//! one edge unlike three), with no retry: before it, only scx's fallback route built it.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_brep::op::PlainCx;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_offset::{Join, shell};

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// The duct of the pin's #10333, stood on its end: a loft over `z` in `[0, LOFT]` from the
/// rectangle `[0, 120] x [0, 40]` to `[0, END[0]] x [0, END[1]]` (its `x` side narrows, its
/// `y` side widens), and that end's rectangle extruded flush to `TOP`. Four faces meet at
/// `(END[0], END[1], LOFT)`: the loft's two slanted sides and the extrusion's two sides;
/// the edge between the two `x` sides is concave, the other three are convex.
const LOFT: f64 = 120.0;
const TOP: f64 = 135.0;
const START: [f64; 2] = [120.0, 40.0];
const END: [f64; 2] = [83.2551, 90.0];
const WALL: f64 = 2.0;

/// The duct from its corners; its faces in ring order: bottom, top, x = 0, y = 0, the
/// loft's `x` side, its `y` side, the extrusion's `x` side, its `y` side.
fn duct() -> (Brep, Vec<FaceId>) {
    let [a0, b0] = START;
    let [a1, b1] = END;
    let (l, h) = (LOFT, TOP);
    let corners = [
        [0.0, 0.0, 0.0],
        [a0, 0.0, 0.0],
        [a0, b0, 0.0],
        [0.0, b0, 0.0],
        [0.0, 0.0, h],
        [a1, 0.0, h],
        [a1, b1, h],
        [0.0, b1, h],
        [0.0, b1, l],
        [a1, 0.0, l],
        [a1, b1, l],
    ]
    .map(|p| Point3::new(p[0], p[1], p[2]));
    let rings: [&[usize]; 8] = [
        &[0, 3, 2, 1],
        &[4, 5, 6, 7],
        &[0, 4, 7, 8, 3],
        &[0, 1, 9, 5, 4],
        &[1, 2, 10, 9],
        &[3, 8, 10, 2],
        &[9, 10, 6, 5],
        &[8, 7, 6, 10],
    ];
    let made = scx_make::polyhedron(
        &corners,
        &rings,
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap();
    (made.body, made.faces.faces)
}

/// `f`'s integral over `[a, b]` by Simpson's rule, exact for a quadratic.
fn simpson(f: impl Fn(f64) -> f64, a: f64, b: f64) -> f64 {
    (b - a) / 6.0 * (f(a) + 4.0 * f((a + b) / 2.0) + f(b))
}

/// The duct's cross-section `[0, x(z)] x [0, y(z)]` moved in by `t` on its sides (`t = 0`:
/// the duct's own), each side the loft's while it lies outside (`x`) or inside (`y`) the
/// extrusion's: on the loft the moved side is the slanted plane moved along its normal.
fn section(z: f64, t: f64) -> (f64, f64) {
    let [a0, b0] = START;
    let [a1, b1] = END;
    let (sx, sy) = ((a0 - a1) / LOFT, (b1 - b0) / LOFT);
    let x = (a0 - sx * z - t * (1.0 + sx * sx).sqrt()).max(a1 - t);
    let y = (b0 + sy * z - t * (1.0 + sy * sy).sqrt()).min(b1 - t);
    (x - t, y - t)
}

/// The area under `section(.., t)` from `z0` to `TOP`, split where each side turns from
/// the loft's to the extrusion's (each piece a product of two lines).
fn duct_volume(z0: f64, t: f64) -> f64 {
    let [a0, b0] = START;
    let [a1, b1] = END;
    let (sx, sy) = ((a0 - a1) / LOFT, (b1 - b0) / LOFT);
    let zx = (a0 - t * (1.0 + sx * sx).sqrt() - (a1 - t)) / sx;
    let zy = (b1 - t - b0 + t * (1.0 + sy * sy).sqrt()) / sy;
    let mut cuts = [z0, zx.clamp(z0, TOP), zy.clamp(z0, TOP), TOP];
    cuts.sort_by(f64::total_cmp);
    let area = |z: f64| {
        let (x, y) = section(z, t);
        x * y
    };
    cuts.windows(2).map(|w| simpson(area, w[0], w[1])).sum()
}

/// Whether `b` owes a retry, the pin's or scx's own.
fn owes_retry(b: &Brep) -> bool {
    scx_brep::op::sampled_warnings(b).iter().any(|w| {
        matches!(
            w.kind,
            scx_brep::op::WarningKind::Sampled {
                owed: Owed::PinRetry | Owed::ScxRetry
            }
        )
    })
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

/// The duct has its closed-form volume.
#[test]
fn the_duct_has_its_closed_form_volume() {
    let (b, faces) = duct();
    assert_eq!(faces.len(), 8);
    let want = duct_volume(0.0, 0.0);
    let v = vol(&b);
    assert!((v - want).abs() <= 1e-9 * want, "{v} != {want}");
}

/// The duct (three convex edges and one concave at its four-face corner) shells to the
/// closed form open at its top: its 7 other faces, their 7 offsets and the rim. Near the
/// corner the cavity's `x` side is the extrusion's (moved) from where it passes the loft's,
/// its `y` side the loft's until that reaches the extrusion's: the offset corner is two
/// vertices joined by a new edge between the loft's `y` side and the extrusion's `x` side.
#[test]
fn a_duct_whose_loft_meets_its_extrusion_flush_shells_to_its_closed_form() {
    let (b, faces) = duct();
    let run = || {
        with_cx(|cx| shell(&b, &[faces[1]], Length::from_mm(-WALL), Join::Extend, cx))
            .unwrap()
            .body
    };
    let out = run();
    let want = duct_volume(0.0, 0.0) - duct_volume(WALL, WALL);
    let v = vol(&out);
    assert!((v - want).abs() <= 1e-9 * want, "{v} != {want}");
    assert_eq!(out.faces().count(), 15);
    assert!(!owes_retry(&out), "a retry built the shell");
    let class = with_cx(|cx| scx_check::check(&out, cx, Scope::Import).unwrap().class);
    assert_eq!(class, Class::Solid);
    assert_eq!(
        scx_record::encode(&out).unwrap(),
        scx_record::encode(&run()).unwrap()
    );
}
