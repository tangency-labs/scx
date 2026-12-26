// Written for solidcorex. Apache-2.0.
//! The shelled halves of two pin blend tests of SolidCraft's delta 3ca17ff6e4..22d4cd3e4c
//! (row PF5057, batch D4; their unshelled halves are scx-blend's `sc_d4_blend`): a block
//! with round uprights and a round top loop, hollowed from its bottom, near the origin and far
//! from it, each a sound solid of its closed-form volume.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::{FRAC_1_SQRT_2, PI};

use scx_blend::{BlendAsk, Size, blend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, shell};
use scx_surface::Surface;
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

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

fn sound(what: &str, b: &Brep) {
    let class = with_cx(|cx| scx_check::check(b, cx, Scope::Full).unwrap().class);
    assert_eq!(class, Class::Solid, "{what}");
}

fn block(o: [f64; 3], s: [f64; 3]) -> Brep {
    with_cx(|cx| {
        scx_make::block(
            &Frame::new(Point3::new(o[0], o[1], o[2]), Vec3::Z, Vec3::X).unwrap(),
            s.map(mm),
            cx,
        )
        .unwrap()
        .body
    })
}

/// The edge of `b` nearest `q` (within 1e-6 of it).
fn edge_at(b: &Brep, q: [f64; 3]) -> EdgeId {
    let q = Point3::new(q[0], q[1], q[2]);
    let (d, e) = b
        .edges()
        .map(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return (f64::INFINITY, e.id());
            };
            let d = (0..=2048)
                .map(|i| {
                    let t = interval.min() + interval.length() * f64::from(i) / 2048.0;
                    (curve.point(t) - q).length()
                })
                .fold(f64::INFINITY, f64::min);
            (d, e.id())
        })
        .min_by(|a, b| a.0.total_cmp(&b.0))
        .unwrap();
    assert!(d < 1e-3, "no edge at {q:?}: {d}");
    e
}

/// The plane face of `b` at height `z` facing down.
fn bottom(b: &Brep, z: f64) -> FaceId {
    let found: Vec<FaceId> = b
        .faces()
        .filter(|f| match f.surface() {
            Surface::Plane(p) => {
                p.frame().z().as_vec().cross(Vec3::Z).length() < 1e-12
                    && (p.frame().origin().z - z).abs() < 1e-9
            }
            _ => false,
        })
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(found.len(), 1, "{found:?}");
    found[0]
}

fn round(b: &Brep, edges: Vec<EdgeId>, r: f64) -> Brep {
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    with_cx(|cx| blend(b, &[ask], cx))
        .unwrap_or_else(|e| panic!("round {r}: {e:?}"))
        .done
        .body
}

/// The uprights of the `abc` box at `o` rounded `r`, then its top loop.
fn crown(b: &Brep, [x, y, z]: [f64; 3], [a, bb, c]: [f64; 3], r: f64) -> Brep {
    let ups = [
        [x, y, z + 0.5 * c],
        [x + a, y, z + 0.5 * c],
        [x, y + bb, z + 0.5 * c],
        [x + a, y + bb, z + 0.5 * c],
    ]
    .map(|p| edge_at(b, p));
    let b = round(b, ups.to_vec(), r);
    let k = r * (1.0 - FRAC_1_SQRT_2);
    let tops = [
        [x + 0.5 * a, y, z + c],
        [x + 0.5 * a, y + bb, z + c],
        [x, y + 0.5 * bb, z + c],
        [x + a, y + 0.5 * bb, z + c],
        [x + k, y + k, z + c],
        [x + a - k, y + k, z + c],
        [x + k, y + bb - k, z + c],
        [x + a - k, y + bb - k, z + c],
    ]
    .map(|p| edge_at(&b, p));
    round(&b, tops.to_vec(), r)
}

/// `b` hollowed from its bottom face at `z` to a wall `t`.
fn hollowed(b: &Brep, z: f64, t: f64) -> Brep {
    with_cx(|cx| shell(b, &[bottom(b, z)], mm(-t), Join::Extend, cx))
        .unwrap_or_else(|e| panic!("shell {t}: {e:?}"))
        .body
}

/// The volume of an `a` x `b` x `c` box whose uprights and top loop are rounded `r` (the pin's
/// `rounded_crown_vol`).
fn rounded_crown(a: f64, b: f64, c: f64, r: f64) -> f64 {
    let lower = (a * b - (4.0 - PI) * r * r) * (c - r);
    let upper = (a - 2.0 * r) * (b - 2.0 * r) * r
        + (a + b - 4.0 * r) * (0.5 * PI) * r * r
        + (2.0 * PI / 3.0) * r * r * r;
    lower + upper
}

/// The pin's `equal_radius_top_loop_crossing_corner_rounds_far_from_origin_builds` (#30042),
/// its hollow cases: a 60 x 40 x 25 block hollowed from its bottom to a wall of 5 (30000
/// left), then its uprights and its top loop rounded 4, at the origin and 229 m from it:
/// `30000 - 100 (1 - pi/4) r^2 - (1 - pi/4) r^2 (200 - 8 r) - pi r^3 / 3` within 1e-8.
#[test]
#[ignore = "PF5112: a top-loop round over round uprights stands still (Plan StandsStill)"]
fn a_hollow_blocks_top_loop_rounds_far_from_the_origin() {
    let r = 4.0;
    let want = 30000.0
        - 100.0 * (1.0 - PI / 4.0) * r * r
        - (1.0 - PI / 4.0) * r * r * (200.0 - 8.0 * r)
        - PI * r * r * r / 3.0;
    for o in [[0.0; 3], [100_000.0, -200_000.0, 50_000.0]] {
        let abc = [60.0, 40.0, 25.0];
        let hollow = hollowed(&block(o, abc), o[2], 5.0);
        assert!(((vol(&hollow) - 30000.0) / 30000.0).abs() < 1e-9, "{o:?}");
        let b = crown(&hollow, o, abc, r);
        sound(&format!("{o:?}"), &b);
        let v = vol(&b);
        assert!(((v - want) / want).abs() <= 1e-8, "{o:?}: {v} != {want}");
    }
}

/// The pin's `issue_32352_equal_radius_corner_rounds_far_from_origin`, its shelled cases: a
/// box's uprights and top loop rounded r, then hollowed from its bottom to a wall of r (a
/// sharp box inside), near the origin and 229 m from it at scales 1 and 0.01; and a box
/// hollowed first (scale 0.01, 229 m out) then rounded. Each is `rounded_crown(a, b, c, r) -
/// (a - 2 t) (b - 2 t) (c - t)` within 1e-6.
#[test]
#[ignore = "PF5113: a rounded crown's shell is refused GapDoesNotClose NotEnclosed"]
fn equal_radius_corner_rounds_shell_far_from_the_origin() {
    let mut failures = Vec::new();
    for (label, o, abc, r) in [
        ("crown s=1 origin", [0.0; 3], [60.0, 40.0, 25.0], 5.0),
        (
            "crown s=1 o=30k",
            [30_000.0, -60_000.0, 15_000.0],
            [60.0, 40.0, 25.0],
            5.0,
        ),
        (
            "crown s=1 far",
            [100_000.0, -200_000.0, 50_000.0],
            [60.0, 40.0, 25.0],
            5.0,
        ),
        ("crown s=0.01 origin", [0.0; 3], [0.6, 0.4, 0.25], 0.05),
        (
            "crown s=0.01 far",
            [100_000.0, -200_000.0, 50_000.0],
            [0.6, 0.4, 0.25],
            0.05,
        ),
    ] {
        let [a, b, c] = abc;
        let want = rounded_crown(a, b, c, r) - (a - 2.0 * r) * (b - 2.0 * r) * (c - r);
        let done = hollowed(&crown(&block(o, abc), o, abc, r), o[2], r);
        sound(label, &done);
        let got = vol(&done);
        if (got - want).abs() > 1e-6 * want {
            failures.push(format!("{label} shell: vol={got:.9} vs want={want:.9}"));
        }
    }
    let (o, abc, r) = ([100_000.0, -200_000.0, 50_000.0], [0.6, 0.4, 0.25], 0.05);
    let [a, b, c] = abc;
    let want = rounded_crown(a, b, c, r) - (a - 2.0 * r) * (b - 2.0 * r) * (c - r);
    let done = crown(&hollowed(&block(o, abc), o[2], r), o, abc, r);
    sound("shell then round", &done);
    let got = vol(&done);
    if (got - want).abs() > 1e-6 * want {
        failures.push(format!("shell then round: vol={got:.9} vs want={want:.9}"));
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}
