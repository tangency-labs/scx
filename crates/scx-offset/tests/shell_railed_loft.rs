// Written for solidcorex. Apache-2.0.
//! A railed loft shelled with an end open (the pin's #28197, T-5172, a CC0 test case): a
//! loft between two circles of radius 25, one on `z = 0` about the origin and one on
//! `x = 75` about `(75, 0, 75)`, the end of a quarter arc of radius 75 in `y = 0`, guided
//! by two arc rails in `y = 0`, shelled 2 inward with its far end open, or both ends open.
//! The pin built the shell but its check refused it (a floor rim vertex 3e-8 beside the
//! offset loft's seam). Each shell is one valid closed body lighter than the loft, with the
//! pin's faces and volume.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_brep::op::PlainCx;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_make::RailFit;
use scx_make::loft::{Loft, LoftRules, Section, loft_rails};
use scx_mass::{RelAccuracy, area, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_offset::{Join, shell};
use scx_planar::Segment;

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// The arc in `y = 0` from `a` to `b` about `c` (sketch points `(x, z)`, as the case's
/// sketch on its flipped XZ plane draws them), as a rational quadratic: the middle control
/// point where the end tangents meet, weighted by the cosine of half the turn.
fn arc(a: [f64; 2], b: [f64; 2], c: [f64; 2]) -> NurbsCurve<3> {
    let (ra, rb) = ([a[0] - c[0], a[1] - c[1]], [b[0] - c[0], b[1] - c[1]]);
    // Tangent lines a + s (-ra.y, ra.x) and b + t (-rb.y, rb.x) meet at m.
    let (da, db) = ([-ra[1], ra[0]], [-rb[1], rb[0]]);
    let cross = da[0] * db[1] - da[1] * db[0];
    let s = ((b[0] - a[0]) * db[1] - (b[1] - a[1]) * db[0]) / cross;
    let m = [a[0] + s * da[0], a[1] + s * da[1]];
    let cos =
        (ra[0] * rb[0] + ra[1] * rb[1]) / (fmath::hypot(ra[0], ra[1]) * fmath::hypot(rb[0], rb[1]));
    let w = ((1.0 + cos) / 2.0).sqrt();
    NurbsCurve::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        vec![[a[0], 0.0, a[1]], [m[0], 0.0, m[1]], [b[0], 0.0, b[1]]],
        Some(vec![1.0, w, 1.0]),
    )
    .unwrap()
}

/// The loft's tolerance, the case's.
const TOLERANCE: f64 = 1e-3;

/// The railed loft and its two caps (on `z = 0`, then on `x = 75`).
fn lofted() -> (Brep, [FaceId; 2]) {
    let circle = |frame: Frame| {
        Section::new(
            frame,
            vec![Segment::circle(Point2::new(0.0, 0.0), 25.0, Sense::Forward)],
        )
    };
    let start = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let end = Frame::new(
        Point3::new(75.0, 0.0, 75.0),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, -1.0),
    )
    .unwrap();
    let rails = [
        arc(
            [-25.000_000_000_100_005, 0.0],
            [75.0, 100.000_000_000_1],
            [43.891_304_347_925_924, 31.108_695_652_074_065],
        ),
        arc(
            [25.000_000_000_100_002, 0.0],
            [75.0, 49.999_999_999_9],
            [94.999_999_999_416_66, -19.999_999_999_416_65],
        ),
    ];
    let m = loft_rails(
        &[circle(start), circle(end)],
        &Loft::new(LoftRules::as_saved()),
        &rails,
        RailFit::Scale,
        Accuracy::new(Length::from_mm(TOLERANCE)).unwrap(),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap();
    (m.body, [m.faces.start.unwrap(), m.faces.end.unwrap()])
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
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

/// The loft shelled 2 inward with `open` (caps: 0 the start, 1 the far end) open: a valid
/// solid of `faces` faces whose volume is the pin's `pin` (recorded at ba1011fe0d with the
/// same sections and rails, its `loft_rails` and `shell`). The two kernels' lofts each hold
/// their rails within the loft's tolerance, not to one surface, so the volumes may differ by
/// that tolerance over the wall's area; they differ by under 1/500 of it.
fn shelled(open: &[usize], faces: usize, pin: f64) {
    let (b, caps) = lofted();
    let open: Vec<FaceId> = open.iter().map(|&i| caps[i]).collect();
    let out = with_cx(|cx| shell(&b, &open, Length::from_mm(-2.0), Join::Extend, cx))
        .unwrap()
        .body;
    let class = with_cx(|cx| scx_check::check(&out, cx, Scope::Import).unwrap().class);
    assert_eq!(class, Class::Solid);
    assert_eq!(out.faces().count(), faces);
    assert!(!owes_retry(&out), "a retry built the shell");
    let area = area(
        &out,
        RelAccuracy::new(1e-6).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    let v = vol(&out);
    assert!(
        (v - pin).abs() <= TOLERANCE * area,
        "{v} vs the pin's {pin} (area {area})"
    );
    assert!(v < vol(&b));
}

/// Open at its far end: the wall, the start cap, their offsets and the rim.
// perf: SD261, the shell is 8.1x the pin's op here (553G vs 68.6G instructions; about 25 s).
#[test]
fn a_railed_loft_shelled_open_at_its_far_end_builds() {
    shelled(&[1], 5, 65_224.203_599_530_33);
}

/// Open at both ends: the wall, its offset and the two rims.
// perf: SD261, the shell is 13.7x the pin's op here (849G vs 62.0G instructions; about 40 s).
#[test]
fn a_railed_loft_shelled_open_at_both_ends_builds() {
    shelled(&[0, 1], 4, 61_825.585_909_341_986);
}
