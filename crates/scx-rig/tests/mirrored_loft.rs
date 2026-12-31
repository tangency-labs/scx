// Written for solidcorex. Apache-2.0.
//! Issue 1498: a half body lofted along rails, mirrored in the plane of its flat side and joined with
//! its image. The flat side is one plane, the two are one body of twice the volume, and nothing of
//! the mirror plane is left between them. It takes the loft, the Boolean and the full check together,
//! which no lower crate has.
#![allow(clippy::unwrap_used, clippy::panic)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::Scope;
use scx_make::RailFit;
use scx_make::loft::{Loft, LoftRules, Section, loft_rails};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_planar::Segment;
use scx_surface::Surface;

fn with_cx<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn vol(b: &Brep) -> f64 {
    let within = RelAccuracy::new(1e-10).unwrap();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    volume(b, within, &mut scratch, &mut Budget::unlimited(), &stop)
        .unwrap()
        .value
}

/// The section plane z = `z`.
fn level(z: f64) -> Frame {
    Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap()
}

/// The rail from `a` to `b` that bows out by `out` half way.
fn bowed(a: Point3, b: Point3, out: Vec3) -> NurbsCurve<3> {
    let apex = a.midpoint(b) + out * 2.0;
    let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let points = [a, apex, b].map(Point3::to_array).to_vec();
    NurbsCurve::new(knots, points, None).unwrap()
}

/// The faces of `b` in the plane through the origin of normal `n`.
fn faces_in(b: &Brep, n: Vec3) -> usize {
    b.faces()
        .filter(|f| match f.surface() {
            Surface::Plane(p) => {
                let (normal, at): (Vec3, _) = (*p.frame().z(), p.frame().origin());
                normal.cross(n).length() <= 1e-12 && (at - Point3::ORIGIN).dot(n).abs() <= 1e-12
            }
            _ => false,
        })
        .count()
}

/// The half lofted through `sections` along `rails` by `fit`, its flat side in the plane through the
/// origin of normal `n`, joined with its image there: the half's volume, and the whole's, one body of
/// `faces` faces in both proof modes.
fn joined(
    sections: &[Section],
    rails: &[NurbsCurve<3>],
    fit: RailFit,
    n: Vec3,
    faces: usize,
) -> [f64; 2] {
    let [sampled, proved] = [Proofs::Sample, Proofs::Prove].map(|proofs| {
        let within = Accuracy::new(Length::from_mm(1e-5)).unwrap();
        let half = with_cx(proofs, |cx| {
            loft_rails(
                sections,
                &Loft::new(LoftRules::as_saved()),
                rails,
                fit,
                within,
                cx,
            )
            .unwrap()
        })
        .body;
        assert_eq!(faces_in(&half, n), 1, "{fit:?}: the flat side is one plane");
        let mut image = half.edit();
        let mirror = Affine::reflection(Point3::ORIGIN, n).unwrap();
        image.transform(&mirror, &Document::default()).unwrap();
        let image = image.finish(&Document::default()).unwrap().0;
        let whole = with_cx(proofs, |cx| {
            boolean(&half, &image, BooleanOp::Union, cx).unwrap()
        })
        .body;
        let found = with_cx(proofs, |cx| {
            scx_check::check(&whole, cx, Scope::Full).unwrap()
        });
        assert!(
            found.list.is_empty() && found.undecided.is_empty(),
            "{found:?}"
        );
        // the outside and the one solid
        assert_eq!(whole.shells().count(), half.shells().count(), "{fit:?}");
        assert_eq!(whole.faces().count(), faces, "{fit:?}");
        assert_eq!(
            faces_in(&whole, n),
            0,
            "{fit:?}: the mirror plane is inside"
        );
        [vol(&half), vol(&whole)]
    });
    for (a, b) in sampled.into_iter().zip(proved) {
        assert!((a - b).abs() <= 1e-6, "{fit:?}: {a} and {b}");
    }
    let [half, whole] = proved;
    assert!((whole - 2.0 * half).abs() <= 1e-6, "{fit:?}: {whole}");
    proved
}

/// `f` over 0 to 1, by the midpoint rule.
fn integral(f: impl Fn(f64) -> f64) -> f64 {
    let n = 20_000;
    let at = |i: i32| (f64::from(i) + 0.5) / f64::from(n);
    (0..n).map(|i| f(at(i))).sum::<f64>() / f64::from(n)
}

/// The issue's shape: half discs of radius 10 at z = 0 and 6 at z = 40, their flat sides on y = 0, and
/// one rail in that plane from (10, 0, 0) to (6, 0, 40) that bows out by 2.
///
/// Truth: a station is its half disc of radius `R` sized about its outline's middle, `c R` over the
/// flat side with `c = 2 / (pi + 2)`, by how far the rail is from there over how far the flat side's
/// end is, both seen along the line of the middles, which leans by `0.1 c` from z. Sized both ways by
/// that `k`, or stretched by it toward the end alone, its area is known in closed form.
#[test]
fn a_half_disc_loft_along_a_bowed_rail_joins_its_image() {
    let p = Point2::new;
    let half = |z: f64, r: f64| {
        let round = Segment::arc(p(0.0, 0.0), p(r, 0.0), p(-r, 0.0), Sense::Forward);
        let flat = Segment::line(p(-r, 0.0), p(r, 0.0));
        [vec![round, flat], vec![flat, round]].map(|s| Section::new(level(z), s))
    };
    let rail = bowed(
        Point3::new(10.0, 0.0, 0.0),
        Point3::new(6.0, 0.0, 40.0),
        Vec3::X * 2.0,
    );
    let c = 2.0 / (core::f64::consts::PI + 2.0);
    // the squared cosine of the lean
    let level = 1.0 / (1.0 + 0.01 * c * c);
    let area = |fit: RailFit, t: f64| {
        let (r, out) = (10.0 - 4.0 * t, 8.0 * t * (1.0 - t));
        let up = c * r;
        let from = r * r + up * up * level;
        let to = (r + out) * (r + out) + up * up * level;
        let k = (to / from).sqrt();
        let sized = match fit {
            RailFit::Scale => k * k,
            RailFit::Stretch => {
                let (x, y) = (r * r / from, up * up * level * level / from);
                (1.0 + (k - 1.0) * x) * (1.0 + (k - 1.0) * y)
            }
        };
        0.5 * core::f64::consts::PI * r * r * sized
    };
    // the profile started at the round, and at the flat side
    let ([a0, a1], [b0, b1]) = (half(0.0, 10.0), half(40.0, 6.0));
    for sections in [[a0, b0], [a1, b1]] {
        for fit in [RailFit::Scale, RailFit::Stretch] {
            let [v, _] = joined(&sections, core::slice::from_ref(&rail), fit, Vec3::Y, 4);
            let truth = 40.0 * integral(|t| area(fit, t));
            assert!((v - truth).abs() <= 2e-3, "{fit:?}: {v} vs {truth}");
        }
    }
}

/// Half a plate 40 long and 10 thick, its flat side on x = 0, its bottom on y = 0 and its top falling
/// by 0.1, 1 and 10 degrees along the loft. One rail runs up the bottom's edge on x = 0, one up the
/// top's outer edge and bows out by 1. All three flat sides were lost, and the halves came out as two
/// solids.
///
/// Truth: the plate's width times its thickness over the length.
#[test]
fn half_a_plate_that_thins_along_the_loft_joins_its_image() {
    let p = Point2::new;
    for deg in [0.1f64, 1.0, 10.0] {
        let (sin, cos) = fmath::sin_cos(deg.to_radians());
        let high = |z: f64| 10.0 - z * sin / cos;
        let section = |z: f64| {
            let q = [p(0.0, 0.0), p(10.0, 0.0), p(10.0, high(z)), p(0.0, high(z))];
            let next = q.iter().cycle().skip(1);
            Section::new(
                level(z),
                q.iter()
                    .zip(next)
                    .map(|(&a, &b)| Segment::line(a, b))
                    .collect(),
            )
        };
        let rails = [
            bowed(Point3::ORIGIN, Point3::new(0.0, 0.0, 40.0), Vec3::ZERO),
            bowed(
                Point3::new(10.0, 10.0, 0.0),
                Point3::new(10.0, high(40.0), 40.0),
                Vec3::X,
            ),
        ];
        let sections = [section(0.0), section(40.0)];
        let truth =
            40.0 * integral(|t| (10.0 + 4.0 * t * (1.0 - t)) * (10.0 - 40.0 * t * sin / cos));
        for fit in [RailFit::Scale, RailFit::Stretch] {
            let [v, _] = joined(&sections, &rails, fit, Vec3::X, 6);
            assert!((v - truth).abs() <= 1e-5, "{deg} {fit:?}: {v} vs {truth}");
        }
    }
}
