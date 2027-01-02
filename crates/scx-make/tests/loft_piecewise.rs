// Written for solidcorex. Apache-2.0.
//! [`loft_piecewise`], solidcore's piece-by-piece skin (the pin's `smlib_sweeps::loft`), against
//! the ordinary [`loft`] (PF5353, D63 (b)): its admissible input, and the weld's drifting-region
//! fill (SolidCraft's `feature-weld` `weld_groove`, which lofts the two ends' fills with
//! `loft_regions`, the pin's piecewise skin) with blended toes, where the two constructions
//! differ.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope, check};
use scx_make::MakeError;
use scx_make::loft::{Loft, LoftError, LoftRefusal, LoftRules, Section, loft, loft_piecewise};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Resolution;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Seg2;
use scx_planar::fill::{Channel, Contour, FillOptions, fill};

fn plane(z: f64) -> Frame {
    Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap()
}

fn volume_of(b: &Brep) -> f64 {
    let acc = RelAccuracy::new(1e-11).unwrap();
    let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
    volume(b, acc, &mut Scratch::new(), budget, stop)
        .unwrap()
        .value
}

/// A valid closed solid with no Full-check finding.
fn clean(b: &Brep) {
    let d = Document::default();
    let report = check(b, &mut PlainCx::new().cx(&d), Scope::Full).unwrap();
    assert!(report.list.is_empty(), "{:?}", report.list);
    assert_eq!(report.class, Class::Solid);
}

/// The weld groove's fill at height `z` (the pin's Q215 drafted Y-groove, as the D63 review
/// probed it): the left wall `x = -u`, the right `x = u / cos a + z / 30` with
/// `a = atan(4 / 120)` (the right wall drifts 4 over the 120 long weld), through
/// `(u, y) = (0.5 + 7 / sqrt 3, 0), (0.5, -7), (0.5, -8)` from the face down; the depth along
/// +Y, filled whole with a flat far side, the face as `face`.
fn fill_section(z: f64, face: Contour) -> Section {
    let a = fmath::atan(4.0 / 120.0);
    let us = [(0.5 + 7.0 / 3.0_f64.sqrt(), 0.0), (0.5, -7.0), (0.5, -8.0)];
    let wall = |x: &dyn Fn(f64) -> f64| -> Vec<Seg2> {
        us.windows(2)
            .map(|w| Seg2::Line {
                a: Point2::new(x(w[0].0), w[0].1),
                b: Point2::new(x(w[1].0), w[1].1),
            })
            .collect()
    };
    let channel = Channel {
        left: wall(&|u| -u),
        right: wall(&|u| u / fmath::cos(a) + z / 30.0),
        depth_normal: Some(Vec2::new(0.0, 1.0)),
    };
    let options = FillOptions {
        face,
        second_face: None,
        depth: None,
        run_out: None,
    };
    let filled = fill(&channel, &options, Resolution::default()).unwrap();
    Section::new(plane(z), filled.region.outer().segments().to_vec())
}

/// The fill at both ends of the 120 long weld lofted piece by piece (`piecewise`) or by the
/// ordinary loft: its volume and face count.
fn weld_fill(face: Contour, piecewise: bool) -> (f64, usize) {
    let sections = [fill_section(0.0, face), fill_section(120.0, face)];
    let d = Document::default();
    let mut plain = PlainCx::new();
    let cx = &mut plain.cx(&d);
    let m = if piecewise {
        loft_piecewise(&sections, LoftRules::as_saved(), cx)
    } else {
        loft(&sections, &Loft::new(LoftRules::as_saved()), cx)
    }
    .unwrap();
    clean(&m.body);
    (volume_of(&m.body), m.body.faces().count())
}

fn near(got: f64, want: f64, tol: f64, what: &str) {
    assert!((got - want).abs() <= tol * want, "{what}: {got} vs {want}");
}

/// Blended toes (crest 1, run out 1 past each toe): the fill's arcs meet tangent, so the
/// ordinary loft joins them tangent across the ends and the piecewise skin does not. The pin
/// (8bab5bcad1, `fill_channel` then `loft_regions` / `loft_regions_joined` with joins all
/// `false`, the D63 review's probe): piecewise 7247.431746, ordinary 7248.947852, 12 faces each.
/// The weld keeps the piecewise skin (parity).
#[test]
fn a_drifting_weld_fill_with_blended_toes_lofts_piece_by_piece_as_the_pin() {
    let face = Contour::ConvexBlended {
        height: 1.0,
        overlap: 1.0,
    };
    let (piecewise, faces) = weld_fill(face, true);
    near(piecewise, 7247.431746, 1e-9, "piecewise");
    assert_eq!(faces, 12);
    let (ordinary, faces) = weld_fill(face, false);
    near(ordinary, 7248.947852, 1e-9, "ordinary");
    assert_eq!(faces, 12);
}

/// As [`a_drifting_weld_fill_with_blended_toes_lofts_piece_by_piece_as_the_pin`] with crest 2,
/// run out 1.5: the pin's piecewise 8312.914319, ordinary 8315.735365, 12 faces each.
#[test]
fn a_drifting_weld_fill_with_a_higher_blended_crest_lofts_piece_by_piece_as_the_pin() {
    let face = Contour::ConvexBlended {
        height: 2.0,
        overlap: 1.5,
    };
    let (piecewise, faces) = weld_fill(face, true);
    near(piecewise, 8312.914319, 1e-9, "piecewise");
    assert_eq!(faces, 12);
    let (ordinary, faces) = weld_fill(face, false);
    near(ordinary, 8315.735365, 1e-9, "ordinary");
    assert_eq!(faces, 12);
}

/// Flat and plain convex faces have a corner at every joint, so the two constructions are one
/// body: the pin's 6276.028919 and 7168.536304, 8 faces.
#[test]
fn a_drifting_weld_fill_with_sharp_toes_is_one_loft_either_way() {
    for (face, want) in [
        (Contour::Flat, 6276.028919),
        (Contour::Convex { height: 1.0 }, 7168.536304),
    ] {
        for piecewise in [true, false] {
            let (got, faces) = weld_fill(face, piecewise);
            near(got, want, 1e-9, &format!("{face:?} piecewise {piecewise}"));
            assert_eq!(faces, 8);
        }
    }
}

/// A section that says which of its segments are one curve is refused by the piecewise skin,
/// which cannot join runs, not ignored.
#[test]
fn a_piecewise_loft_refuses_sections_with_joins() {
    let square = |z: f64, h: f64| {
        let q = [[h, -h], [h, h], [-h, h], [-h, -h]];
        let segments = (0..4)
            .map(|i| {
                let (a, b) = (q[i], q[(i + 1) % 4]);
                scx_planar::Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
            })
            .collect();
        Section::new(plane(z), segments)
    };
    let sections = [
        square(0.0, 10.0),
        square(10.0, 5.0).with_joins(vec![false; 4]),
    ];
    let d = Document::default();
    match loft_piecewise(&sections, LoftRules::as_saved(), &mut PlainCx::new().cx(&d)) {
        Err(MakeError::Loft(LoftError::Refused(LoftRefusal::JoinsOnPiecewise { section }))) => {
            assert_eq!(section, 1);
        }
        other => panic!("{other:?}"),
    }
    // without the joins it is the frustum, h (A1 + A2 + sqrt(A1 A2)) / 3
    let plain = [square(0.0, 10.0), square(10.0, 5.0)];
    let m = loft_piecewise(&plain, LoftRules::as_saved(), &mut PlainCx::new().cx(&d)).unwrap();
    clean(&m.body);
    near(
        volume_of(&m.body),
        10.0 * (400.0 + 100.0 + 200.0) / 3.0,
        1e-12,
        "frustum",
    );
}
