// Written for solidcorex. Apache-2.0.
//! A two-section loft of closed 120-span cubic profiles (two sections of an aircraft fuselage), meshed at chord 0.0625 (row `PF2864`).
//! Its two planar caps are bounded by the sections' 120 joined spans each; before the sliver cut
//! of `edge::stepped` (`PF2856`) the cap boundary held two samples at one point and
//! `tessellate` refused `Defect(Duplicate)`. The mesh must come out, and enclose the body's
//! volume to within its chord times the body's area.

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use scx_brep::Document;
use scx_brep::op::{PlainCx, Scratch};
use scx_make::loft::{Loft, LoftRules, Section, loft};
use scx_mass::{RelAccuracy, area, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;
use scx_tess::{TessSpec, tessellate};
use scx_testkit::mesh as oracle;

const CHORD: f64 = 0.0625;

/// The sections, each `x spans` then one cubic a line (`x0 y0 .. x3 y3`) per span.
fn sections() -> Vec<Section> {
    let mut lines = include_str!("data/loft_periodic_pair.txt").lines();
    let mut out = Vec::new();
    while let Some(h) = lines.next() {
        let mut h = h.split(' ');
        let x: f64 = h.next().unwrap().parse().unwrap();
        let m: usize = h.next().unwrap().parse().unwrap();
        let segs: Vec<Segment> = lines
            .by_ref()
            .take(m)
            .map(|l| {
                let v: Vec<f64> = l.split(' ').map(|s| s.parse().unwrap()).collect();
                let p = |i: usize| Point2::new(v[2 * i], v[2 * i + 1]);
                Segment::cubic(p(0), p(1), p(2), p(3))
            })
            .collect();
        let f = Frame::new(
            Point3::new(x, 0.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
        )
        .unwrap();
        out.push(Section::new(f, segs).with_joins(vec![true; m]));
    }
    out
}

#[test]
fn a_loft_of_periodic_sections_meshes_with_its_caps() {
    let doc = Document::default();
    let secs = sections();
    let body = loft(
        &secs,
        &Loft::new(LoftRules::as_saved()),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let (mut s, mut budget, stop) = (Scratch::new(), Budget::unlimited(), Stop::new());
    let acc = RelAccuracy::new(1e-9).unwrap();
    let v = volume(&body, acc, &mut s, &mut budget, &stop)
        .unwrap()
        .value;
    let a = area(&body, acc, &mut s, &mut budget, &stop).unwrap().value;
    let spec = TessSpec::new(Length::from_mm(CHORD), body.resolution()).unwrap();
    let m = tessellate(&body, &spec, &mut budget, &stop).unwrap();
    let o = oracle::Mesh {
        vertices: m.positions.iter().map(|q| [q.x, q.y, q.z]).collect(),
        triangles: m.triangles.clone(),
    };
    let gap = oracle::volume_gap(&o, v, oracle::chord_bound(CHORD, a));
    assert!(gap.holds(), "{gap:?}");
}
