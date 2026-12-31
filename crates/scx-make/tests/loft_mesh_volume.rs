// Written for solidcorex. Apache-2.0.
//! The mesh of a loft of a quadratic profile (issue 704): its volume is short of the body's by what the
//! chords cut off the parabola, to the last digit.
//!
//! The profile is the parabola `y = 4 - x²` over its chord from `x = -2` to `2`, area `32/3`, lofted over
//! a length of 3: `32` mm³. A chord over a width `h` cuts `h³ / 6` off the parabola wherever it lies, so `n`
//! chords of the width `4 / n` leave `32 - 32 / n²`: `31.5`, `31.875` and `31.96875` for 8, 16 and 32.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_make::loft::{Loft, LoftRules, Section, loft};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;
use scx_tess::{Mesh, TessSpec, tessellate};

const PROOFS: [Proofs; 2] = [Proofs::Sample, Proofs::Prove];

fn with<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The parabola over its chord at the height `z`, written as the cubic of the quadratic with the poles
/// `(2, 0)`, `(0, 8)`, `(-2, 0)`.
fn section(z: f64) -> Section {
    let p = Point2::new;
    let (a, b) = (p(2.0, 0.0), p(-2.0, 0.0));
    let over = Segment::cubic(a, p(2.0 / 3.0, 16.0 / 3.0), p(-2.0 / 3.0, 16.0 / 3.0), b);
    let frame = Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
    Section::new(frame, vec![over, Segment::line(b, a)])
}

/// The volume inside the triangles of `m`: the tetrahedra on the origin, summed.
fn inside(m: &Mesh) -> f64 {
    let at = |i: u32| m.positions[i as usize] - Point3::ORIGIN;
    let one = |t: &[u32; 3]| at(t[0]).dot(at(t[1]).cross(at(t[2]))) / 6.0;
    m.triangles.iter().map(one).sum()
}

fn exact(b: &Brep) -> f64 {
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let accuracy = RelAccuracy::new(1e-12).unwrap();
    let budget = &mut Budget::unlimited();
    let v = volume(b, accuracy, &mut scratch, budget, &stop);
    v.unwrap().value
}

/// The loft through two and through three of the sections is 32. A quarter of the distance asked doubles the
/// chords, and the mesh between two sections then lacks a quarter of what it lacked.
#[test]
fn a_mesh_of_a_lofted_parabola_lacks_what_its_chords_cut_off() {
    for proofs in PROOFS {
        for levels in [vec![0.0, 3.0], vec![0.0, 1.0, 3.0]] {
            let what = format!("{levels:?}, {proofs:?}");
            let sections: Vec<Section> = levels.iter().map(|&z| section(z)).collect();
            let body = with(proofs, |cx| {
                loft(&sections, &Loft::new(LoftRules::as_saved()), cx)
            })
            .unwrap()
            .body;
            let found = with(proofs, |cx| {
                scx_check::check(&body, cx, scx_check::Scope::Full)
            });
            let found = found.unwrap();
            assert!(found.is_clean(), "{what}: {found:?}");
            let v = exact(&body);
            assert!((v - 32.0).abs() <= 1e-9, "{what}: {v}");
            // The sag of a chord of the width h is h² / 4 where it is the most: 0.0625, 0.015625 and
            // 0.00390625 for these, within the distance asked.
            for (asked, n, want) in [(0.1, 8, 31.5), (0.025, 16, 31.875), (0.00625, 32, 31.96875)] {
                let what = format!("{what}, within {asked}");
                let spec = TessSpec::new(Length::from_mm(asked), body.resolution()).unwrap();
                let budget = &mut Budget::unlimited();
                let mesh = tessellate(&body, &spec, budget, &Stop::new()).unwrap();
                let chords = mesh.edges.iter().map(|e| e.points.len() - 1).max();
                assert_eq!(chords, Some(n), "{what}");
                let got = inside(&mesh);
                if levels.len() == 2 {
                    assert!((got - want).abs() <= 1e-9, "{what}: {got}");
                } else {
                    // The wall has more points at the section between, so it lacks less.
                    assert!(got > want && got < 32.0, "{what}: {got}");
                }
            }
        }
    }
}
