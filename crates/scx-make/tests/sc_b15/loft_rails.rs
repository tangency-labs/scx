// Written for solidcorex. Apache-2.0.
//! SolidCraft's `crates/kernel-solidcore/src/loft_rails_tests.rs` (3ca17ff6e4, #201): guide
//! rails on lofts, restated on [`loft_rails`] and [`loft_rails_to_point`].

use core::f64::consts::PI;

use scx_brep::op::PlainCx;
use scx_make::RailFit;
use scx_make::loft::{Loft, LoftRules, Section, loft_rails, loft_rails_to_point};
use scx_num::fmath;
use scx_num::units::{Accuracy, Length};
use scx_nurbs::{KnotVector, NurbsCurve};

use super::{close, doc, p3, polygon, solid, volume, xy};

fn square(h: f64) -> Vec<scx_planar::Segment> {
    polygon(&[[-h, -h], [h, -h], [h, h], [-h, h]])
}

/// The polyline through `points` as a degree-1 curve, its knots the points' places.
fn polyline(points: &[[f64; 3]]) -> NurbsCurve<3> {
    let n = points.len();
    let mut knots = vec![0.0];
    knots.extend((0..n).map(|i| i as f64 / (n - 1) as f64));
    knots.push(1.0);
    NurbsCurve::new(KnotVector::new(1, knots).unwrap(), points.to_vec(), None).unwrap()
}

/// SolidCraft's `bulge`: 0 at both ends of the 40 loft, 1 half way up.
fn bulge(z: f64) -> f64 {
    fmath::sin(PI * z / 40.0)
}

/// SolidCraft's `rail(x)`: the rail in the xz plane at `x(z)`, 81 points from z = 0 to 40.
fn rail(x: impl Fn(f64) -> f64) -> (Vec<[f64; 3]>, NurbsCurve<3>) {
    let pts: Vec<[f64; 3]> = (0..=80)
        .map(|i| f64::from(i) * 0.5)
        .map(|z| [x(z), 0.0, z])
        .collect();
    let c = polyline(&pts);
    (pts, c)
}

fn tol(mm: f64) -> Accuracy {
    Accuracy::new(Length::from_mm(mm)).unwrap()
}

/// `two_rails_carry_the_sections_between_them`: squares of half-side 5 at z 0 and 40, one rail
/// straight up at x = -5 and one out to `5 + 5 bulge(z)` (81 points, so the polyline through
/// them: its width `w(z)` is linear between them). Stretched, the sections widen across only,
/// `int 10 w dz`; scaled, both ways, `int w^2 dz`: for the sine the closed forms are
/// `4000 + 4000 / pi` and `4500 + 8000 / pi` (SolidCraft's), and on the polyline the integrals
/// are exact (trapezoid for `w`, Simpson for `w^2`, each exact on lines). Across, the rails
/// bound it: x from -5 to 10.
#[test]
fn two_rails_carry_the_sections_between_them() {
    let sections = [
        Section::new(xy(0.0), square(5.0)),
        Section::new(xy(40.0), square(5.0)),
    ];
    let (_, left) = rail(|_| -5.0);
    let (pts, right) = rail(|z| 5.0 + 5.0 * bulge(z));
    // the width at each rail point, and its integrals on the polyline
    let w: Vec<f64> = pts.iter().map(|p| p[0] + 5.0).collect();
    let (mut iw, mut iw2) = (0.0, 0.0);
    for k in 0..80 {
        let (a, b) = (w[k], w[k + 1]);
        iw += 0.25 * (a + b);
        iw2 += 0.5 / 6.0 * (a * a + 4.0 * (0.5 * (a + b)) * (0.5 * (a + b)) + b * b);
    }
    close(
        10.0 * iw,
        4000.0 + 4000.0 / PI,
        1e-4,
        "the polyline's stretch against the sine's",
    );
    close(
        iw2,
        4500.0 + 8000.0 / PI,
        1e-4,
        "the polyline's scale against the sine's",
    );
    for (fit, want) in [(RailFit::Stretch, 10.0 * iw), (RailFit::Scale, iw2)] {
        let m = loft_rails(
            &sections,
            &Loft::new(LoftRules::as_saved()),
            &[left.clone(), right.clone()],
            fit,
            tol(1e-3),
            &mut PlainCx::new().cx(&doc()),
        )
        .unwrap();
        solid(&m.body);
        close(volume(&m.body), want, 1e-4, &format!("{fit:?}"));
        // the rails bound it across: x from -5 to the bulge's 10 at z = 20
        let (lo, hi) = super::bounds(&m.body);
        assert!(
            (lo.x + 5.0).abs() < 1e-6 && (hi.x - 10.0).abs() < 1e-6,
            "{fit:?}: {lo:?} {hi:?}"
        );
    }
}

/// `two_rails_to_the_apex_of_a_pyramid`: a square of half-side 10 at z = 0 to the point 30
/// above its centre, on the straight rails up two opposite corners: the pyramid,
/// `20^2 x 30 / 3 = 4000`.
#[test]
fn two_rails_to_the_apex_of_a_pyramid() {
    let apex = p3(0.0, 0.0, 30.0);
    let edge = |s: f64| polyline(&[[10.0 * s, 10.0 * s, 0.0], [0.0, 0.0, 30.0]]);
    let m = loft_rails_to_point(
        &[Section::new(xy(0.0), square(10.0))],
        apex,
        &[edge(1.0), edge(-1.0)],
        RailFit::Scale,
        tol(1e-3),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    solid(&m.body);
    close(volume(&m.body), 4000.0, 1e-9, "pyramid");
}

/// SolidCraft's `four_rails_to_the_apex_of_a_pyramid` (#20985, `MAX_LOFT_RAILS`): the same
/// square to the same apex on straight rails up all four corners, so each station is warped
/// onto four points: the pyramid, `4000`.
#[test]
fn four_rails_to_the_apex_of_a_pyramid() {
    let apex = p3(0.0, 0.0, 30.0);
    let corner = |x: f64, y: f64| polyline(&[[10.0 * x, 10.0 * y, 0.0], [0.0, 0.0, 30.0]]);
    let m = loft_rails_to_point(
        &[Section::new(xy(0.0), square(10.0))],
        apex,
        &[
            corner(1.0, 1.0),
            corner(-1.0, 1.0),
            corner(-1.0, -1.0),
            corner(1.0, -1.0),
        ],
        RailFit::Scale,
        tol(1e-3),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    solid(&m.body);
    close(volume(&m.body), 4000.0, 1e-6, "pyramid");
}
