// Written for solidcorex. Apache-2.0.
//! The proved mesh of a cube of side 100 with one edge rounded by circles square to it whose
//! radius eases between a very small and a large one (row `PF9976`, issue #701): the same solid
//! whichever end is the small one, so both mesh.

#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::FRAC_PI_4;

use scx_blend::{BlendAsk, EdgeLaw, Size, blend};
use scx_brep::op::PlainCx;
use scx_brep::{Document, EdgeShape};
use scx_make::block;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_surface::blend::{LawRound, Measure, Section};
use scx_tess::{TessSpec, tessellate};
use scx_testkit::mesh as oracle;

/// The cube's edge along x rounded from radius `p` at x = 0 to `q` at x = 100, the radius level
/// at both ends (`p + (q - p)(3 u^2 - 2 u^3)`), meshes closed at a chord of 0.02 and a turn of 0.05,
/// facing out, and its volume is the closed form's within the chord.
fn meshes(p: f64, q: f64) {
    let mm = Length::from_mm;
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let cx = &mut plain.cx(&doc);
    let cube = block(&Frame::WORLD, [mm(100.0); 3], cx).unwrap().body;
    let edge = cube
        .edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let m = curve.point(interval.mid());
                m.y.abs() + m.z.abs() < 1e-9
            }
            EdgeShape::Collapsed => false,
        })
        .unwrap();
    let from = [edge.start(), edge.end()]
        .into_iter()
        .find(|v| v.point().x.abs() < 1e-9)
        .unwrap()
        .id();
    let radii = [p, p, q, q].map(mm);
    let law = EdgeLaw::new(Measure::Radius, LawRound::CrossSection, &radii, from).unwrap();
    let ask = BlendAsk {
        edges: vec![edge.id()],
        size: Size::law(law),
        section: Section::Circle,
    };
    let body = blend(&cube, &[ask], cx).unwrap().done.body;
    let spec = TessSpec::new(mm(0.02), body.resolution())
        .unwrap()
        .with_angle(0.05)
        .unwrap();
    let m = tessellate(&body, &spec, &mut Budget::new(1 << 32), &Stop::new())
        .unwrap_or_else(|e| panic!("{p} to {q}: {e}"));
    // A few needles stand edge on to the surface at the small end, none higher than the
    // resolution's few-fold: what does not face out has no area to speak of.
    let at = |i: u32| m.positions.get(i as usize).copied().unwrap();
    let mut back = 0.0;
    for (&[a, b, c], normals) in m.triangles.iter().zip(&m.normals) {
        let n = (at(b) - at(a)).cross(at(c) - at(a));
        if normals.iter().any(|k| n.dot(*k) <= 0.0) {
            back += 0.5 * n.length();
        }
    }
    assert!(back < 1e-5, "{p} to {q}: {back} mm2 facing in");
    let mesh = oracle::Mesh {
        vertices: m.positions.iter().map(|p| [p.x, p.y, p.z]).collect(),
        triangles: m.triangles.clone(),
    };
    let bad = oracle::violations(&mesh, oracle::Limits::default());
    assert!(bad.is_empty(), "{p} to {q}: {:?}", bad.first());
    let cut = 100.0 * (1.0 - FRAC_PI_4) * (p * q + 13.0 * (p - q) * (p - q) / 35.0);
    let gap = oracle::volume_gap(&mesh, 1e6 - cut, oracle::chord_bound(0.02, mesh.area()));
    assert!(gap.holds(), "{p} to {q}: {gap:?}");
}

/// Folds at the small end moved along the rim a cell a round until the rounds ran out.
#[test]
fn a_round_from_a_thousandth_meshes_from_either_end() {
    meshes(0.001, 20.0);
    meshes(20.0, 0.001);
}

/// The small end's samples lie within the resolution of its corners and turn more than asked.
#[test]
fn a_round_to_ten_times_the_resolution_meshes_from_either_end() {
    meshes(0.0001, 20.0);
    meshes(20.0, 0.0001);
}
