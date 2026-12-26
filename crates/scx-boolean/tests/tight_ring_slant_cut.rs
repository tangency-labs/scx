// Written for solidcorex. Apache-2.0.
//! A ring torus with a hole narrower than its tube, cut on a slant beside the hole: its cut edges
//! are splines, no parallel nor meridian of the torus. Its mesh, proved or the display's, is
//! closed and within the chord of the torus in closed form; no triangle on the torus faces away
//! from it, nor folds over another.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    missing_docs
)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath::sin_cos;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3, sqrt};
use scx_surface::Surface;
use scx_tess::{Mesh, TessSpec, display_plan, tessellate};
use scx_testkit::bodies::made::{block, torus};
use scx_testkit::mesh as oracle;

const TUBE: f64 = 1.3;
const CHORD: f64 = 0.05;

/// The ring less all of it past a plane `offset` from its middle, leaning 0.5 radians.
fn cut_ring(offset: f64, hole: f64) -> Brep {
    let (mm, doc) = (Length::from_mm, Document::default());
    let flat = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let ring = torus(&flat, mm(TUBE + hole), mm(TUBE), &doc).unwrap().body;
    let (s, c) = sin_cos(0.5);
    let (out, along) = (Vec3::X * c + Vec3::Z * s, Vec3::Y);
    let half = 5.0 * TUBE;
    let corner = Point3::ORIGIN + out * offset - (along + out.cross(along)) * half;
    let at = Frame::new(corner, out, along).unwrap();
    let tool = block(&at, [mm(2.0 * half); 3], &doc).unwrap().body;
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(&ring, &tool, BooleanOp::Subtract, &mut cx)
        .unwrap()
        .body
}

/// The proved mesh, or the display's in the mode given.
fn mesh_of(body: &Brep, spec: &TessSpec, display: Option<Proofs>) -> Result<Mesh, String> {
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let Some(mode) = display else {
        return tessellate(body, spec, &mut budget, &stop).map_err(|e| format!("{e:?}"));
    };
    match display_plan(body, spec, mode, &mut budget, &stop) {
        Ok((plan, _)) if plan.is_whole() => Ok(plan.mesh().clone()),
        Ok((plan, _)) => Err(format!("{:?}", plan.unmeshed)),
        Err(e) => Err(format!("{e:?}")),
    }
}

/// What is wrong with the mesh of the cut ring, `None` for nothing.
fn wrong(offset: f64, hole: f64, angle: Option<f64>, display: Option<Proofs>) -> Option<String> {
    let body = cut_ring(offset, hole);
    let spec = TessSpec::new(Length::from_mm(CHORD), body.resolution()).unwrap();
    let spec = match angle {
        Some(a) => spec.with_angle(a).unwrap(),
        None => spec,
    };
    let m = match mesh_of(&body, &spec, display) {
        Ok(m) => m,
        Err(e) => return Some(e),
    };
    let on_torus: Vec<bool> = m
        .face_of
        .iter()
        .map(|&f| {
            let face = body.face(scx_tess::face_id(f)).unwrap();
            matches!(face.surface(), Surface::Torus(_))
        })
        .collect();
    let closed = oracle::Mesh {
        vertices: m.positions.iter().map(|p| [p.x, p.y, p.z]).collect(),
        triangles: m.triangles.clone(),
    };
    // Across the cut the solid's own edge may be as sharp as a fold.
    let mut bad = oracle::violations(&closed, oracle::Limits::default());
    bad.retain(
        |v| !matches!(v, oracle::Violation::Fold { a, b } if !(on_torus[*a] && on_torus[*b])),
    );
    let (mut away, mut far) = (0, 0.0_f64);
    let torus = on_torus.iter().zip(m.triangles.iter().zip(&m.normals));
    for (_, (t, normals)) in torus.filter(|(on, _)| **on) {
        let [a, b, c] = t.map(|i| m.positions[i as usize]);
        for i in 0..=8 {
            for j in 0..=(8 - i) {
                let q = a + (b - a) * (f64::from(i) / 8.0) + (c - a) * (f64::from(j) / 8.0);
                let w = sqrt(q.x * q.x + q.y * q.y) - TUBE - hole;
                far = far.max((sqrt(w * w + q.z * q.z) - TUBE).abs());
            }
        }
        let n = (b - a).cross(c - a);
        away += usize::from(normals.iter().any(|k| n.dot(*k) <= 0.0));
    }
    (!bad.is_empty() || away > 0 || far > CHORD * (1.0 + 1e-9)).then(|| {
        let some = &bad[..bad.len().min(4)];
        format!(
            "{} faults {some:?}, {away} facing away, {far} off",
            bad.len()
        )
    })
}

/// Every cut, with and without a turning bound, from a hole as wide as the tube to one far under
/// the chord.
fn all_wrong(display: Option<Proofs>) -> Vec<String> {
    let mut bad = Vec::new();
    for offset in [0.0, 0.3, 1.0, 2.0] {
        for angle in [None, Some(0.35)] {
            for hole in [TUBE, 0.21, 0.07, 0.023] {
                if let Some(w) = wrong(offset, hole, angle, display) {
                    bad.push(format!("cut {offset}, angle {angle:?}, hole {hole}: {w}"));
                }
            }
        }
    }
    bad
}

#[test]
fn a_ring_cut_on_a_slant_has_a_sound_proved_mesh() {
    let bad = all_wrong(None);
    assert!(bad.is_empty(), "{bad:#?}");
}

/// Laid out at one scale, taken at the narrow hole, the display's first triangulation joined
/// points far apart round the outside: folds, or no mesh. Its triangles read by their sag at a
/// few points alone, some faced away from the ring at a corner (PF8585).
#[test]
fn a_ring_cut_on_a_slant_has_a_sound_display_mesh() {
    for mode in [Proofs::Sample, Proofs::Defer] {
        let bad = all_wrong(Some(mode));
        assert!(bad.is_empty(), "{mode:?}: {bad:#?}");
    }
}

/// Round a hole a few thousandths of the chord the inner equator is nearly a pole: a triangle
/// from it to two points of one meridian stands edge on to the ring, and points put into it made
/// others, past the rounds (PF8585).
#[test]
fn a_ring_of_a_hole_far_under_the_chord_has_a_sound_display_mesh() {
    let mut bad = Vec::new();
    for mode in [None, Some(Proofs::Sample), Some(Proofs::Defer)] {
        for hole in [0.0004, 0.00013] {
            if let Some(w) = wrong(0.3, hole, Some(0.35), mode) {
                bad.push(format!("{mode:?}, hole {hole}: {w}"));
            }
        }
    }
    assert!(bad.is_empty(), "{bad:#?}");
}
