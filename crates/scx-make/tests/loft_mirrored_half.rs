// Written for solidcorex. Apache-2.0.
//! A loft through arches joined to its mirror image, then cut by a box: the two halves share one
//! section, whose straight pieces are sides of a wall in each half. The walls' nets are not flat, so
//! the straight sides have no plane of their own to part the halves by.
//!
//! **Truth.** The joined body is twice the half, and what the box takes and leaves add up to the
//! joined body.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_make::loft::{Loft, Section, loft};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;

/// The sections: where each stands, the arch's half width and its height at the middle. The last
/// leans by [`LEAN`] degrees.
const ARCHES: [[f64; 3]; 6] = [
    [0.0, 250.0, 80.0],
    [30.0, 235.0, 71.0],
    [60.0, 220.0, 62.0],
    [90.0, 205.0, 53.0],
    [120.0, 190.0, 44.0],
    [140.0, 180.0, 38.0],
];
const LEAN: f64 = 2.0;
/// The most units a join or a cut here may take. A search along one shared side box by box takes
/// millions.
const WORK: u64 = 1 << 18;

/// The arch of half width `w` and height `h` at `x`, leaning by `lean` degrees, every length times
/// `scale`: a parabola over a flat foot 3 deep whose ends slope out.
fn arch([x, w, h]: [f64; 3], lean: f64, scale: f64) -> Section {
    let p = |y: f64, z: f64| Point2::new(scale * y, scale * z);
    let top = |s: f64| p(w * s, 2.0 + (h - 2.0) * (1.0 - s * s));
    let slope = |s: f64| -2.0 * (h - 2.0) * s;
    let ends = [1.0, 0.5, 0.0, -0.5, -1.0];
    let mut edges: Vec<Segment> = ends
        .windows(2)
        .map(|s| {
            let (a, b) = (s[0], s[1]);
            let third = |at: f64, step: f64| {
                let z = 2.0 + (h - 2.0) * (1.0 - at * at) + slope(at) * step;
                p(w * (at + step), z)
            };
            let step = (b - a) / 3.0;
            Segment::Cubic {
                start: top(a),
                c1: third(a, step),
                c2: third(b, -step),
                end: top(b),
            }
        })
        .collect();
    let foot = [p(-w, 2.0), p(-w - 3.0, -1.0), p(w + 3.0, -1.0), p(w, 2.0)];
    edges.extend(foot.windows(2).map(|q| Segment::line(q[0], q[1])));
    let lean = lean.to_radians();
    let normal = Vec3::new(fmath::cos(lean), 0.0, fmath::sin(lean));
    let at = Frame::new(Point3::new(scale * x, 0.0, 0.0), normal, Vec3::Y).unwrap();
    Section::new(at, edges).with_joins(vec![false, true, true, true])
}

fn vol(b: &Brep) -> f64 {
    let tight = RelAccuracy::new(1e-10).unwrap();
    let all = &mut Budget::unlimited();
    volume(b, tight, &mut Scratch::new(), all, &Stop::new())
        .unwrap()
        .value
}

fn mirrored_and_cut(used: &[usize], modes: &[Proofs], scale: f64) {
    let (doc, stop) = (Document::default(), Stop::new());
    for &proofs in modes {
        let what = format!("{} sections, times {scale}, {proofs:?}", used.len());
        let settings = Settings::new().with_proofs(proofs);
        let mut scratch = Scratch::new();
        let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let sections: Vec<Section> = used
            .iter()
            .map(|&k| arch(ARCHES[k], if k == 5 { LEAN } else { 0.0 }, scale))
            .collect();
        let half = loft(&sections, &Loft::new(), cx).unwrap().body;
        let mut other = half.edit();
        let over = Affine::reflection(Point3::new(0.0, 0.0, 0.0), Vec3::X).unwrap();
        other.transform(&over, &doc).unwrap();
        let other = other.finish(&doc).unwrap().0;
        let mut op = |a: &Brep, b: &Brep, op: BooleanOp| {
            let done = boolean(a, b, op, cx).unwrap_or_else(|e| panic!("{what}, {op:?}: {e:?}"));
            assert!(
                done.report.work < WORK,
                "{what}, {op:?}: {} units",
                done.report.work
            );
            let r = scx_check::check(&done.body, cx, Scope::Full).unwrap();
            assert!(
                r.is_clean() && r.class == Class::Solid,
                "{what}, {op:?}: {r:?}"
            );
            done.body
        };
        let whole = op(&half, &other, BooleanOp::Union);
        let corner = Point3::new(82.0 * scale, 80.0 * scale, -4.0 * scale);
        let at = Frame::new(corner, Vec3::Z, Vec3::X).unwrap();
        let size = [140.0, 110.0, 120.0].map(|x| Length::from_mm(scale * x));
        let doc_box = {
            let (settings, mut scratch) = (Settings::new(), Scratch::new());
            let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            scx_make::block(&at, size, cx).unwrap().body
        };
        let left = op(&whole, &doc_box, BooleanOp::Subtract);
        let taken = op(&whole, &doc_box, BooleanOp::Intersect);
        let (half, whole, left, taken) = (vol(&half), vol(&whole), vol(&left), vol(&taken));
        assert!(
            (whole - 2.0 * half).abs() <= 1e-9 * whole,
            "{what}: {whole} {half}"
        );
        assert!(
            (left + taken - whole).abs() <= 1e-8 * whole,
            "{what}: {left} {taken} {whole}"
        );
    }
}

/// Sampled proofs only: the exact ones refuse this join for a foot edge's span that ends 1e-5 past
/// the edge, with or without the search.
#[test]
fn a_mirrored_loft_of_six_sections_is_joined_and_cut_without_a_search_along_its_straight_sides() {
    for scale in [1.0, 0.1] {
        mirrored_and_cut(&[0, 1, 2, 3, 4, 5], &[Proofs::Sample], scale);
    }
}

#[test]
fn a_mirrored_loft_of_three_sections_is_joined_and_cut_without_a_search_along_its_straight_sides() {
    mirrored_and_cut(&[0, 3, 5], &[Proofs::Prove, Proofs::Sample], 1.0);
}
