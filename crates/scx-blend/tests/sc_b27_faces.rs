// Written for solidcorex. Apache-2.0.
//! PF3018 B27: SolidCraft tests that read the faces and edges of a cut or rounded part
//! (`crates/engine/src/schema/inspect_tests.rs`, `crates/engine/tests/unit/display_mesh_tests.rs`,
//! `crates/kernel-solidcore/src/display_mesh_tests.rs`), restated on the scx bodies: the
//! surfaces' closed forms (a hole's cylinder, a countersink's cone, a rim round's torus and
//! its area), a small round's arcs at their exact length, and a body's box, made without
//! meshing, holding its display mesh.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic,
    clippy::disallowed_methods
)]

use core::f64::consts::{FRAC_PI_2, PI};

use crate::sc::{block, cut, cylinder, edge_at, face_area, frame, mm, round, sound, vol, with_cx};
use scx_brep::Brep;
use scx_mass::{RelAccuracy, edge_length};
use scx_num::budget::{Budget, Stop};
use scx_num::vector3d::Point3;
use scx_surface::Surface;
use scx_tess::{DISPLAY_ANGLE, MeshTolerance, extent, spec_for, tessellate};

fn kind(s: &Surface) -> &'static str {
    match s {
        Surface::Plane(_) => "plane",
        Surface::Cylinder(_) => "cylinder",
        Surface::Cone(_) => "cone",
        Surface::Sphere(_) => "sphere",
        Surface::Torus(_) => "torus",
        Surface::Nurbs(_) => "nurbs",
        Surface::Procedural(_) => "procedural",
        _ => "other",
    }
}

fn kinds(b: &Brep) -> Vec<&'static str> {
    let mut k: Vec<&'static str> = b.faces().map(|f| kind(f.surface())).collect();
    k.sort_unstable();
    k
}

fn close(a: f64, b: f64) -> bool {
    (a - b).abs() < 1e-9
}

fn close3(a: Point3, b: [f64; 3]) -> bool {
    (a - Point3::from(b)).length() < 1e-9
}

/// SolidCraft `model_faces_report_holes_countersinks_rim_rounds_and_mesh_faces`
/// (`crates/engine/src/schema/inspect_tests.rs`, #24340), its kernel half: a hole of radius
/// 3 on the line x = y = 10 and a countersink cut by a frustum of radii 10 and 2, 15 apart,
/// along -Z from z = 25 into a 40 x 40 x 20 plate are a cylinder and a cone: the cone's apex
/// 10 * 15 / 8 = 18.75 below z = 25 (z = 6.25), its half-angle atan(8 / 15); with 7 planes
/// (the pit's flat bottom at z = 10 among them). A round of radius 1 on the top rim of a post
/// of radius 4 is a torus of major radius 3 and minor radius 1 centred 1 below the top, of
/// area 3 pi^2 + 2 pi. (The mesh body listed as one face is SolidCraft's held mesh type.)
#[test]
fn model_faces_report_holes_countersinks_rim_rounds_and_mesh_faces() {
    let plate = block([0.0; 3], [40.0, 40.0, 20.0]);
    let hole = cylinder([10.0, 10.0, -1.0], [0.0, 0.0, 1.0], 3.0, 22.0);
    let sink_at = frame([30.0, 30.0, 25.0], [0.0, 0.0, -1.0], [1.0, 0.0, 0.0]);
    let sink = with_cx(|cx| {
        scx_make::cone(&sink_at, [mm(10.0), mm(2.0)], mm(15.0), cx)
            .unwrap()
            .body
    });
    let b = cut(&cut(&plate, &hole), &sink);
    sound("countersunk plate", &b);
    let mut want = vec!["cone", "cylinder"];
    want.extend(["plane"; 7]);
    assert_eq!(kinds(&b), want);
    // The volume: the plate less the hole and the frustum's part below z = 20 (radii 2 at
    // z = 10 to 2 + 8 * 10 / 15 at z = 20).
    let r_top = 2.0 + 8.0 * 10.0 / 15.0;
    let frustum = PI * 10.0 / 3.0 * (r_top * r_top + r_top * 2.0 + 4.0);
    let v = vol(&b);
    let truth = 40.0 * 40.0 * 20.0 - PI * 9.0 * 20.0 - frustum;
    assert!((v - truth).abs() < 1e-9 * truth, "{v} vs {truth}");
    for f in b.faces() {
        match f.surface() {
            Surface::Cylinder(c) => {
                let (o, z) = (c.frame().origin(), c.frame().z().as_vec());
                assert!(close(c.radius().mm(), 3.0));
                assert!(close(z.z.abs(), 1.0), "{z:?}");
                assert!(close(o.x, 10.0) && close(o.y, 10.0), "{o:?}");
            }
            Surface::Cone(c) => {
                let (o, z) = (c.frame().origin(), c.frame().z().as_vec());
                let apex = o - z * (c.radius().mm() / c.slope());
                assert!(close3(apex, [30.0, 30.0, 6.25]), "{apex:?}");
                assert!(close(z.z.abs(), 1.0), "{z:?}");
                let half = c.half_angle().abs().to_degrees();
                assert!((half - 28.072_486_935_852_954).abs() < 1e-9, "{half}");
            }
            _ => {}
        }
    }

    let post = cylinder([0.0, 200.0, 0.0], [0.0, 0.0, 1.0], 4.0, 20.0);
    let rim = edge_at(&post, [4.0, 200.0, 20.0]);
    let rounded = round(&post, &[rim], 1.0).unwrap();
    sound("rounded post", &rounded);
    assert_eq!(kinds(&rounded), ["cylinder", "plane", "plane", "torus"]);
    let torus = rounded
        .faces()
        .find(|f| matches!(f.surface(), Surface::Torus(_)))
        .unwrap();
    let Surface::Torus(t) = torus.surface() else {
        unreachable!()
    };
    assert!(close3(t.frame().origin(), [0.0, 200.0, 19.0]));
    assert!(close(t.frame().z().as_vec().z.abs(), 1.0));
    assert!(close(t.major().mm(), 3.0) && close(t.minor().mm(), 1.0));
    let a = face_area(torus);
    assert!((a - (3.0 * PI * PI + 2.0 * PI)).abs() < 1e-6, "{a}");
}

/// SolidCraft `a_small_round_on_a_large_part_is_not_reported_as_a_chord`
/// (`crates/engine/tests/unit/display_mesh_tests.rs`, #25524): the R1 round of an upright edge
/// of a 190 x 100 x 20 box ends in two quarter circles, each pi / 2 long, not one chord.
#[test]
fn a_small_round_on_a_large_part_is_not_reported_as_a_chord() {
    let b = block([0.0; 3], [190.0, 100.0, 20.0]);
    let e = edge_at(&b, [190.0, 100.0, 10.0]);
    let r = round(&b, &[e], 1.0).unwrap();
    sound("rounded box", &r);
    let acc = RelAccuracy::new(1e-12).unwrap();
    let arcs: Vec<f64> = r
        .edges()
        .map(|e| {
            edge_length(e, acc, &mut Budget::unlimited(), &Stop::new())
                .unwrap()
                .value
        })
        .filter(|l| *l < 2.0)
        .collect();
    assert_eq!(arcs.len(), 2, "{arcs:?}");
    for l in arcs {
        assert!((l - FRAC_PI_2).abs() < 1e-9, "{l}");
    }
}

/// SolidCraft `outline_bounds_hold_the_display_mesh`
/// (`crates/kernel-solidcore/src/display_mesh_tests.rs`): a body's box, made without meshing
/// ([`Brep::bounding_box`]), holds its display mesh (a thousandth of its size at the display
/// angle) and is not much larger: a block, the block with a top edge rounded R3, a rod.
#[test]
fn outline_bounds_hold_the_display_mesh() {
    let cube = block([0.0; 3], [40.0, 30.0, 10.0]);
    let rounded = round(&cube, &[edge_at(&cube, [20.0, 0.0, 10.0])], 3.0).unwrap();
    let rod = cylinder([5.0, 5.0, 0.0], [0.0, 0.0, 1.0], 4.0, 25.0);
    for (name, body) in [("cube", cube), ("rounded", rounded), ("rod", rod)] {
        let outline = body.bounding_box().unwrap();
        let size = extent(&body);
        let t = MeshTolerance {
            chord: size * 1e-3,
            angle: Some(DISPLAY_ANGLE),
        };
        let m = tessellate(
            &body,
            &spec_for(&t, &body).unwrap(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        let slack = size * 1e-6;
        let (lo, hi) = (outline.min(), outline.max());
        let (mut mlo, mut mhi) = (
            Point3::new(f64::MAX, f64::MAX, f64::MAX),
            Point3::new(f64::MIN, f64::MIN, f64::MIN),
        );
        for p in &m.positions {
            mlo = Point3::new(mlo.x.min(p.x), mlo.y.min(p.y), mlo.z.min(p.z));
            mhi = Point3::new(mhi.x.max(p.x), mhi.y.max(p.y), mhi.z.max(p.z));
        }
        for (l, h, ml, mh) in [
            (lo.x, hi.x, mlo.x, mhi.x),
            (lo.y, hi.y, mlo.y, mhi.y),
            (lo.z, hi.z, mlo.z, mhi.z),
        ] {
            assert!(
                l <= ml + slack && h >= mh - slack,
                "{name}: box {outline:?} holds the mesh {mlo:?} {mhi:?}"
            );
        }
        let (d_box, d_mesh) = ((hi - lo).length(), (mhi - mlo).length());
        assert!(d_box <= d_mesh * 1.5, "{name}: {d_box} vs {d_mesh}");
    }
}
